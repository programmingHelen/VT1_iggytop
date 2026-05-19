"""
scripts/gnn_smoke_test_synthetic.py
====================================
Smoke test for the GNN pipeline using synthetic data.
No real embeddings or shap_data.pkl required.

Usage (from project root):
  source .venv/bin/activate
  pip install -e .                          # only needed once after pip install -e .
  python scripts/gnn_smoke_test_synthetic.py
"""

import torch
import torch.nn.functional as F
import numpy as np
from torch_geometric.data import HeteroData
from sklearn.metrics import roc_auc_score

from codes.gnn.models import build_model   # codes/gnn/models.py


# ─────────────────────────────────────────────────────────────────────────────
# SYNTHETIC GRAPH
# ─────────────────────────────────────────────────────────────────────────────

def make_synthetic_graph(
    num_tcr  : int = 120,
    num_epi  : int = 40,
    num_edges: int = 300,
    esm_dim  : int = 320,
) -> HeteroData:
    """
    Random bipartite HeteroData that mirrors what the real pipeline produces:
      - node types  : 'tcr', 'epitope'
      - edge types  : ('tcr','binds','epitope') and ('epitope','rev_binds','tcr')
      - features    : float32 tensors of shape (N, esm_dim)
    """
    data = HeteroData()
    data["tcr"].x     = torch.randn(num_tcr, esm_dim)
    data["epitope"].x = torch.randn(num_epi, esm_dim)

    src = torch.randint(0, num_tcr, (num_edges,))
    dst = torch.randint(0, num_epi, (num_edges,))
    ei  = torch.stack([src, dst], dim=0)

    data["tcr",     "binds",     "epitope"].edge_index = ei
    data["epitope", "rev_binds", "tcr"    ].edge_index = ei.flip(0)
    return data


def make_supervision_edges(
    num_tcr : int,
    num_epi : int,
    ei_pos  : torch.Tensor,
    n       : int = 200,
) -> tuple[torch.Tensor, torch.Tensor]:
    """Balanced pos + random-neg supervision edges for BCE."""
    idx     = torch.randint(0, ei_pos.size(1), (n,))
    pos_ei  = ei_pos[:, idx]
    neg_ei  = torch.stack([
        torch.randint(0, num_tcr, (n,)),
        torch.randint(0, num_epi, (n,)),
    ], dim=0)
    eli    = torch.cat([pos_ei, neg_ei], dim=1)
    labels = torch.cat([torch.ones(n), torch.zeros(n)])
    return eli, labels


# ─────────────────────────────────────────────────────────────────────────────
# TESTS
# ─────────────────────────────────────────────────────────────────────────────

def test_sage_bilinear():
    print("── SAGE + bilinear decoder ──")
    NUM_TCR, NUM_EPI, ESM_DIM = 120, 40, 320
    data = make_synthetic_graph(NUM_TCR, NUM_EPI, esm_dim=ESM_DIM)
    eli, labels = make_supervision_edges(
        NUM_TCR, NUM_EPI, data["tcr", "binds", "epitope"].edge_index
    )

    cfg = {"model": {
        "esm_dim": ESM_DIM, "hidden_dim": 64, "out_dim": 32,
        "n_rounds": 2, "encoder_type": "sage", "decoder_type": "bilinear",
        "dropout": 0.1,
    }}
    model     = build_model(cfg)
    optimizer = torch.optim.Adam(model.parameters(), lr=1e-3)

    # training step
    model.train()
    logits = model(data, eli)
    loss   = F.binary_cross_entropy_with_logits(logits, labels)
    loss.backward()
    optimizer.step()
    print(f"  train loss : {loss.item():.4f}")

    # eval step
    model.eval()
    with torch.no_grad():
        logits = model(data, eli)
    probs = torch.sigmoid(logits).numpy()
    auc   = roc_auc_score(labels.numpy(), probs)
    print(f"  AUC (random data ≈ 0.5): {auc:.4f}")
    print(f"  Parameters : {model.count_parameters():,}")
    print("  ✅ passed\n")


def test_gat_dot():
    print("── GAT + dot-product decoder ──")
    NUM_TCR, NUM_EPI, ESM_DIM = 80, 30, 320
    data = make_synthetic_graph(NUM_TCR, NUM_EPI, esm_dim=ESM_DIM)
    eli, labels = make_supervision_edges(
        NUM_TCR, NUM_EPI, data["tcr", "binds", "epitope"].edge_index
    )

    cfg = {"model": {
        "esm_dim": ESM_DIM, "hidden_dim": 32, "out_dim": 16,
        "n_rounds": 2, "encoder_type": "gat", "decoder_type": "dot",
        "n_heads": 2, "dropout": 0.1,
    }}
    model = build_model(cfg)
    model.train()
    logits = model(data, eli)
    loss   = F.binary_cross_entropy_with_logits(logits, labels)
    loss.backward()
    print(f"  train loss : {loss.item():.4f}")
    print(f"  Parameters : {model.count_parameters():,}")
    print("  ✅ passed\n")


# ─────────────────────────────────────────────────────────────────────────────
# MAIN
# ─────────────────────────────────────────────────────────────────────────────

if __name__ == "__main__":
    print("=" * 50)
    print("  GNN smoke test — synthetic HeteroData")
    print("=" * 50 + "\n")
    test_sage_bilinear()
    test_gat_dot()
    print("All tests passed ✅")
