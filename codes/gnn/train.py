"""
codes/gnn/train.py
==================
Training script for TCR–Epitope GNN baseline.

Data layout expected
--------------------
  outputs/outputs_v2/shap_data.pkl
      X_test_tcr   : np.ndarray  (N, 320)   ESM2 CDR3b embeddings
      X_test_epi   : np.ndarray  (N, 320)   ESM2 epitope embeddings
      df_test_meta : pd.DataFrame  columns: [cdr3b, epitope, label,
                                             antigen_species, source, MHC_class]
      y_test       : np.ndarray  (N,)  int64  0=negative  1=positive

Usage
-----
  # smoke test — one forward/backward pass, no MLflow:
  python -m codes.gnn.train --mode one_batch

  # full training:
  python -m codes.gnn.train

  # override config values:
  python -m codes.gnn.train --config codes/gnn/configs/sage_bilinear.yaml training.epochs=20
"""

from __future__ import annotations

import argparse
import pickle
import random
from pathlib import Path
from typing import Dict, Tuple

import numpy as np
import torch
import torch.nn.functional as F
import yaml
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    f1_score,
    roc_auc_score,
)
from torch_geometric.data import HeteroData

from codes.gnn.models import TCREpitopeGNN, build_model

# ── optional MLflow ────────────────────────────────────────────────────────
try:
    import mlflow
    MLFLOW_AVAILABLE = True
except ImportError:
    MLFLOW_AVAILABLE = False

# ─────────────────────────────────────────────────────────────────────────────
# DEFAULT CONFIG  (used when no --config yaml is given)
# ─────────────────────────────────────────────────────────────────────────────

DEFAULT_CFG: dict = {
    "seed": 42,
    "experiment_name": "tcr_epitope_gnn",
    "data": {
        "path":       "outputs/outputs_v2/shap_data.pkl",
        "val_ratio":  0.10,
        "test_ratio": 0.10,
    },
    "model": {
        "esm_dim":      320,
        "hidden_dim":   256,
        "out_dim":      128,
        "n_rounds":     2,
        "encoder_type": "sage",
        "decoder_type": "bilinear",
        "n_heads":      4,
        "dropout":      0.1,
    },
    "training": {
        "epochs":       50,
        "lr":           1e-3,
        "weight_decay": 1e-4,
        "patience":     10,
    },
}


# ─────────────────────────────────────────────────────────────────────────────
# REPRODUCIBILITY
# ─────────────────────────────────────────────────────────────────────────────

def set_seed(seed: int = 42):
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


# ─────────────────────────────────────────────────────────────────────────────
# DATA LOADING
# ─────────────────────────────────────────────────────────────────────────────

def load_data(data_path: str) -> Tuple[np.ndarray, np.ndarray, "pd.DataFrame", np.ndarray]:
    """
    Load shap_data.pkl.

    Returns
    -------
    X_tcr : (N, 320)   ESM2 embeddings for CDR3b sequences
    X_epi : (N, 320)   ESM2 embeddings for epitope sequences
    meta  : DataFrame  columns include 'cdr3b' and 'epitope'
    y     : (N,)       int64  0=negative  1=positive
    """
    path = Path(data_path)
    if not path.exists():
        raise FileNotFoundError(
            f"shap_data.pkl not found at '{path}'. "
            "Expected location: outputs/outputs_v2/shap_data.pkl"
        )
    with open(path, "rb") as f:
        bundle = pickle.load(f)

    X_tcr = bundle["X_test_tcr"]    # (N, 320)
    X_epi = bundle["X_test_epi"]    # (N, 320)
    meta  = bundle["df_test_meta"]  # cdr3b | epitope | label | ...
    y     = bundle["y_test"]        # (N,)  int64

    print(f"  Loaded {len(y):,} pairs  |  positives: {y.sum():,}  |  negatives: {(y==0).sum():,}")
    return X_tcr, X_epi, meta, y


# ─────────────────────────────────────────────────────────────────────────────
# GRAPH CONSTRUCTION
# ─────────────────────────────────────────────────────────────────────────────

def build_hetero_graph(
    X_tcr: np.ndarray,
    X_epi: np.ndarray,
    meta : "pd.DataFrame",
    y    : np.ndarray,
) -> HeteroData:
    """
    Build a bipartite HeteroData graph from POSITIVE pairs only.

    Node deduplication
    ------------------
    The same CDR3b or epitope string can appear in many rows.
    We deduplicate so each unique sequence becomes one node;
    its feature vector is the mean of all its row embeddings.

    Edge construction
    -----------------
    One directed edge per unique positive (CDR3b, epitope) pair.
    Reverse edges are added for bidirectional message passing.
    Negative edges are added later during the train/val/test split.
    """
    pos_mask = y == 1
    tcr_feats_pos = X_tcr[pos_mask]   # (P, 320)
    epi_feats_pos = X_epi[pos_mask]   # (P, 320)
    meta_pos      = meta[pos_mask].reset_index(drop=True)

    # ── unique TCR (CDR3b) nodes ──────────────────────────────────────────
    tcr_seqs              = meta_pos["cdr3b"].values
    unique_tcr, tcr_inv   = np.unique(tcr_seqs, return_inverse=True)
    tcr_x                 = np.zeros((len(unique_tcr), X_tcr.shape[1]), dtype=np.float32)
    tcr_counts            = np.zeros(len(unique_tcr), dtype=np.int64)
    for i, idx in enumerate(tcr_inv):
        tcr_x[idx]      += tcr_feats_pos[i]
        tcr_counts[idx] += 1
    tcr_x /= tcr_counts[:, None]

    # ── unique Epitope nodes ──────────────────────────────────────────────
    epi_seqs              = meta_pos["epitope"].values
    unique_epi, epi_inv   = np.unique(epi_seqs, return_inverse=True)
    epi_x                 = np.zeros((len(unique_epi), X_epi.shape[1]), dtype=np.float32)
    epi_counts            = np.zeros(len(unique_epi), dtype=np.int64)
    for i, idx in enumerate(epi_inv):
        epi_x[idx]      += epi_feats_pos[i]
        epi_counts[idx] += 1
    epi_x /= epi_counts[:, None]

    # ── edges ─────────────────────────────────────────────────────────────
    src        = torch.tensor(tcr_inv, dtype=torch.long)
    dst        = torch.tensor(epi_inv, dtype=torch.long)
    edge_index = torch.stack([src, dst], dim=0)   # (2, P)

    data                   = HeteroData()
    data["tcr"].x          = torch.from_numpy(tcr_x)
    data["epitope"].x      = torch.from_numpy(epi_x)
    data["epitope"].name   = unique_epi   # used by split_by_epitope

    data["tcr",     "binds",     "epitope"].edge_index = edge_index
    data["epitope", "rev_binds", "tcr"    ].edge_index = edge_index.flip(0)

    print(
        f"  Graph  →  TCR nodes: {len(unique_tcr):,} | "
        f"Epitope nodes: {len(unique_epi):,} | "
        f"Positive edges: {edge_index.size(1):,}"
    )
    return data


# ─────────────────────────────────────────────────────────────────────────────
# EDGE SPLIT  (by epitope — prevents leakage)
# ─────────────────────────────────────────────────────────────────────────────

def split_by_epitope(
    data      : HeteroData,
    val_ratio : float = 0.10,
    test_ratio: float = 0.10,
    seed      : int   = 42,
) -> Tuple[HeteroData, HeteroData, HeteroData]:
    """
    Split edges so epitopes in val/test never appear in train.
    Each returned HeteroData has:
        .edge_label_index  (2, E_pos + E_neg)
        .edge_label        (E_pos + E_neg,)   float32
    Message-passing edges always use only the train positives.
    """
    rng       = np.random.default_rng(seed)
    n_epi     = len(data["epitope"].name)
    idx       = rng.permutation(n_epi)
    n_test    = max(1, int(n_epi * test_ratio))
    n_val     = max(1, int(n_epi * val_ratio))

    test_set  = set(idx[:n_test].tolist())
    val_set   = set(idx[n_test: n_test + n_val].tolist())

    edge_index = data["tcr", "binds", "epitope"].edge_index   # (2, E)
    epi_idx    = edge_index[1].numpy()

    train_mask = np.array([e not in test_set and e not in val_set for e in epi_idx])
    val_mask   = np.array([e in val_set  for e in epi_idx])
    test_mask  = np.array([e in test_set for e in epi_idx])

    N_tcr = data["tcr"].x.size(0)
    N_epi = data["epitope"].x.size(0)

    def _make(mask: np.ndarray) -> HeteroData:
        d = HeteroData()
        d["tcr"].x     = data["tcr"].x
        d["epitope"].x = data["epitope"].x
        # message-passing: train positives only (always)
        d["tcr",     "binds",     "epitope"].edge_index = edge_index[:, train_mask]
        d["epitope", "rev_binds", "tcr"    ].edge_index = edge_index[:, train_mask].flip(0)
        # supervision edges for this split
        pos_ei     = edge_index[:, mask]
        n_pos      = pos_ei.size(1)
        neg_src    = torch.randint(0, N_tcr, (n_pos,))
        neg_dst    = torch.randint(0, N_epi, (n_pos,))
        neg_ei     = torch.stack([neg_src, neg_dst], dim=0)
        d.edge_label_index = torch.cat([pos_ei, neg_ei],              dim=1)
        d.edge_label       = torch.cat([torch.ones(n_pos), torch.zeros(n_pos)]).float()
        return d

    train_d = _make(train_mask)
    val_d   = _make(val_mask)
    test_d  = _make(test_mask)

    print(
        f"  Split  →  train edges: {train_d.edge_label_index.size(1):,} | "
        f"val: {val_d.edge_label_index.size(1):,} | "
        f"test: {test_d.edge_label_index.size(1):,}"
    )
    return train_d, val_d, test_d


# ─────────────────────────────────────────────────────────────────────────────
# METRICS
# ─────────────────────────────────────────────────────────────────────────────

def compute_metrics(logits: torch.Tensor, labels: torch.Tensor) -> Dict[str, float]:
    probs  = torch.sigmoid(logits).detach().cpu().numpy()
    y_true = labels.detach().cpu().numpy().astype(int)
    y_pred = (probs >= 0.5).astype(int)
    has_both = len(np.unique(y_true)) > 1
    return {
        "auc":      roc_auc_score(y_true, probs)           if has_both else 0.0,
        "aupr":     average_precision_score(y_true, probs) if has_both else 0.0,
        "f1":       f1_score(y_true, y_pred, zero_division=0),
        "accuracy": accuracy_score(y_true, y_pred),
    }


# ─────────────────────────────────────────────────────────────────────────────
# TRAIN / EVAL STEPS
# ─────────────────────────────────────────────────────────────────────────────

def train_step(
    model    : TCREpitopeGNN,
    data     : HeteroData,
    optimizer: torch.optim.Optimizer,
    device   : torch.device,
) -> float:
    model.train()
    optimizer.zero_grad()
    data   = data.to(device)
    logits = model(data, data.edge_label_index)
    loss   = F.binary_cross_entropy_with_logits(logits, data.edge_label)
    loss.backward()
    torch.nn.utils.clip_grad_norm_(model.parameters(), max_norm=1.0)
    optimizer.step()
    return loss.item()


@torch.no_grad()
def eval_step(
    model : TCREpitopeGNN,
    data  : HeteroData,
    device: torch.device,
) -> Tuple[float, Dict[str, float]]:
    model.eval()
    data    = data.to(device)
    logits  = model(data, data.edge_label_index)
    loss    = F.binary_cross_entropy_with_logits(logits, data.edge_label).item()
    metrics = compute_metrics(logits, data.edge_label)
    return loss, metrics


# ─────────────────────────────────────────────────────────────────────────────
# MAIN TRAINING LOOP
# ─────────────────────────────────────────────────────────────────────────────

def train(cfg: dict, mode: str = "train", no_mlflow: bool = False):
    set_seed(cfg.get("seed", 42))
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"\nDevice: {device}")

    # ── data ──────────────────────────────────────────────────────────────
    print("\n[1/3] Loading data ...")
    X_tcr, X_epi, meta, y = load_data(cfg["data"]["path"])

    print("\n[2/3] Building graph ...")
    graph = build_hetero_graph(X_tcr, X_epi, meta, y)
    train_data, val_data, test_data = split_by_epitope(
        graph,
        val_ratio  = cfg["data"].get("val_ratio",  0.10),
        test_ratio = cfg["data"].get("test_ratio",  0.10),
        seed       = cfg.get("seed", 42),
    )

    # ── model ─────────────────────────────────────────────────────────────
    print("\n[3/3] Building model ...")
    model = build_model(cfg).to(device)
    print(f"  Parameters: {model.count_parameters():,}")

    t_cfg     = cfg["training"]
    optimizer = torch.optim.Adam(
        model.parameters(),
        lr           = t_cfg.get("lr", 1e-3),
        weight_decay = t_cfg.get("weight_decay", 1e-4),
    )
    scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(
        optimizer,
        T_max   = t_cfg.get("epochs", 50),
        eta_min = t_cfg.get("lr", 1e-3) * 0.01,
    )

    # ── one_batch smoke test ───────────────────────────────────────────────
    if mode == "one_batch":
        loss = train_step(model, train_data, optimizer, device)
        print(f"\nOne-batch loss: {loss:.4f}  ✅")
        return

    # ── MLflow ────────────────────────────────────────────────────────────
    use_mlflow = MLFLOW_AVAILABLE and not no_mlflow
    if use_mlflow:
        mlflow.set_tracking_uri(f"sqlite:///outputs/mlflow.db")
        mlflow.set_experiment(cfg.get("experiment_name", "tcr_epitope_gnn"))
        mlflow.start_run()
        mlflow.log_params({
            "encoder_type": cfg["model"]["encoder_type"],
            "decoder_type": cfg["model"].get("decoder_type", "bilinear"),
            "hidden_dim":   cfg["model"]["hidden_dim"],
            "out_dim":      cfg["model"]["out_dim"],
            "n_rounds":     cfg["model"].get("n_rounds", 2),
            "lr":           t_cfg.get("lr", 1e-3),
            "epochs":       t_cfg.get("epochs", 50),
        })

    # ── training loop ─────────────────────────────────────────────────────
    patience      = t_cfg.get("patience", 10)
    best_val_auc  = 0.0
    epochs_no_imp = 0
    best_state    = None

    print("\n── Training ──")
    for epoch in range(1, t_cfg.get("epochs", 50) + 1):
        train_loss           = train_step(model, train_data, optimizer, device)
        val_loss, val_metrics = eval_step(model, val_data, device)
        scheduler.step()

        print(
            f"Epoch {epoch:03d} | "
            f"train_loss={train_loss:.4f} | "
            f"val_loss={val_loss:.4f} | "
            f"val_auc={val_metrics['auc']:.4f} | "
            f"val_aupr={val_metrics['aupr']:.4f} | "
            f"val_f1={val_metrics['f1']:.4f}"
        )

        if use_mlflow:
            mlflow.log_metrics(
                {"train_loss": train_loss, "val_loss": val_loss,
                 **{f"val_{k}": v for k, v in val_metrics.items()}},
                step=epoch,
            )

        if val_metrics["auc"] > best_val_auc:
            best_val_auc  = val_metrics["auc"]
            best_state    = {k: v.cpu().clone() for k, v in model.state_dict().items()}
            epochs_no_imp = 0
        else:
            epochs_no_imp += 1
            if epochs_no_imp >= patience:
                print(f"Early stopping at epoch {epoch}  (best val AUC={best_val_auc:.4f})")
                break

    # ── test ──────────────────────────────────────────────────────────────
    if best_state is not None:
        model.load_state_dict(best_state)

    _, test_metrics = eval_step(model, test_data, device)
    print("\n── Test results ──")
    for k, v in test_metrics.items():
        print(f"  {k:10s}: {v:.4f}")

    # save best model
    out_dir = Path("outputs/gnn_models")
    out_dir.mkdir(parents=True, exist_ok=True)
    enc = cfg["model"]["encoder_type"]
    dec = cfg["model"].get("decoder_type", "bilinear")
    save_path = out_dir / f"best_{enc}_{dec}.pt"
    torch.save(best_state or model.state_dict(), save_path)
    print(f"\n  Model saved → {save_path}")

    if use_mlflow:
        mlflow.log_metrics({f"test_{k}": v for k, v in test_metrics.items()})
        mlflow.log_artifact(str(save_path))
        mlflow.end_run()


# ─────────────────────────────────────────────────────────────────────────────
# CLI
# ─────────────────────────────────────────────────────────────────────────────

def _apply_overrides(cfg: dict, overrides: list[str]) -> dict:
    for ov in overrides:
        key, _, val_str = ov.partition("=")
        keys = key.split(".")
        d = cfg
        for k in keys[:-1]:
            d = d.setdefault(k, {})
        for cast in (int, float):
            try:
                val_str = cast(val_str); break  # noqa: E701
            except (ValueError, TypeError):
                pass
        if val_str == "true":  val_str = True   # noqa: E701
        if val_str == "false": val_str = False  # noqa: E701
        d[keys[-1]] = val_str
    return cfg


def _parse_args():
    p = argparse.ArgumentParser(description="Train TCR–Epitope GNN")
    p.add_argument("--config",    default=None,    help="Path to YAML config (optional)")
    p.add_argument("--mode",      default="train", choices=["train", "one_batch"])
    p.add_argument("--no-mlflow", action="store_true")
    p.add_argument("overrides",   nargs="*",       help="key=value overrides, e.g. training.epochs=5")
    return p.parse_args()


if __name__ == "__main__":
    args = _parse_args()

    if args.config:
        with open(args.config) as f:
            cfg = yaml.safe_load(f)
    else:
        cfg = DEFAULT_CFG

    cfg = _apply_overrides(cfg, args.overrides)
    train(cfg, mode=args.mode, no_mlflow=args.no_mlflow)
