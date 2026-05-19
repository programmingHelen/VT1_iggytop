"""
codes/gnn/models.py
===================
GNN models for TCR–Epitope binding prediction.
Importable as:  from iggytop.gnn.models import build_model

Architecture
------------
1. Separate InputProjection per node type  (TCR ≠ Epitope feature space)
2. AlternatingBipartiteEncoder  — n_rounds of TCR→Epitope then Epitope→TCR
3. Residual connections from projected inputs (prevents representation collapse)
4. DotProductDecoder  or  BilinearMLPDecoder  (asymmetric, learned interaction)
"""

import torch
import torch.nn as nn
import torch.nn.functional as F
from torch_geometric.nn import SAGEConv, GATConv
from torch_geometric.data import HeteroData


# ─────────────────────────────────────────────────────────────────────────────
# INPUT PROJECTION
# ─────────────────────────────────────────────────────────────────────────────

class InputProjection(nn.Module):
    """
    Two-layer MLP: Linear → LayerNorm → GELU → Dropout → Linear → LayerNorm.
    Each node type gets its own independent instance.
    """
    def __init__(self, in_dim: int, out_dim: int, dropout: float = 0.1):
        super().__init__()
        mid = max(out_dim, in_dim // 2)
        self.proj = nn.Sequential(
            nn.Linear(in_dim, mid),
            nn.LayerNorm(mid),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(mid, out_dim),
            nn.LayerNorm(out_dim),
        )

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        return self.proj(x)


# ─────────────────────────────────────────────────────────────────────────────
# CONV BLOCKS
# ─────────────────────────────────────────────────────────────────────────────

class SAGEBlock(nn.Module):
    """One SAGEConv step for bipartite message passing."""
    def __init__(self, in_dim: int, out_dim: int, dropout: float = 0.1):
        super().__init__()
        self.conv    = SAGEConv(in_dim, out_dim)
        self.norm    = nn.LayerNorm(out_dim)
        self.dropout = dropout

    def forward(
        self,
        x_src      : torch.Tensor,
        x_dst      : torch.Tensor,
        edge_index : torch.Tensor,
    ) -> torch.Tensor:
        size = (x_src.size(0), x_dst.size(0))
        out  = self.conv((x_src, x_dst), edge_index, size=size)
        out  = self.norm(out)
        out  = F.gelu(out)
        out  = F.dropout(out, p=self.dropout, training=self.training)
        return out


class GATBlock(nn.Module):
    """One GATConv step for bipartite message passing."""
    def __init__(
        self,
        in_dim : int,
        out_dim: int,
        n_heads: int   = 4,
        concat : bool  = True,
        dropout: float = 0.1,
    ):
        super().__init__()
        self.conv = GATConv(
            in_dim, out_dim,
            heads          = n_heads,
            concat         = concat,
            dropout        = dropout,
            add_self_loops = False,
        )
        out_size     = out_dim * n_heads if concat else out_dim
        self.norm    = nn.LayerNorm(out_size)
        self.dropout = dropout

    def forward(
        self,
        x_src      : torch.Tensor,
        x_dst      : torch.Tensor,
        edge_index : torch.Tensor,
    ) -> torch.Tensor:
        size = (x_src.size(0), x_dst.size(0))
        out  = self.conv((x_src, x_dst), edge_index, size=size)
        out  = self.norm(out)
        out  = F.gelu(out)
        out  = F.dropout(out, p=self.dropout, training=self.training)
        return out


# ─────────────────────────────────────────────────────────────────────────────
# ALTERNATING BIPARTITE ENCODER
# ─────────────────────────────────────────────────────────────────────────────

class AlternatingBipartiteEncoder(nn.Module):
    """
    n_rounds of alternating message passing:
      Round r:  epi_h = Conv(tcr_h, epi_h, edge_fwd)
                tcr_h = Conv(epi_h, tcr_h, edge_rev)
    Residual connections from pre-message-passing projections are added at the end.
    """
    def __init__(
        self,
        hidden_dim  : int,
        out_dim     : int,
        encoder_type: str   = "sage",
        n_rounds    : int   = 2,
        n_heads     : int   = 4,
        dropout     : float = 0.1,
    ):
        super().__init__()
        self.n_rounds     = n_rounds
        self.encoder_type = encoder_type
        mid_dim           = out_dim * n_heads if encoder_type == "gat" else hidden_dim

        self.tcr2epi = nn.ModuleList()
        self.epi2tcr = nn.ModuleList()

        for r in range(n_rounds):
            is_last = (r == n_rounds - 1)
            t_in    = hidden_dim if r == 0 else mid_dim
            e_in    = hidden_dim if r == 0 else mid_dim

            if encoder_type == "sage":
                t_out = out_dim if is_last else hidden_dim
                e_out = out_dim if is_last else hidden_dim
                self.tcr2epi.append(SAGEBlock(t_in, e_out, dropout))
                self.epi2tcr.append(SAGEBlock(e_in, t_out, dropout))

            elif encoder_type == "gat":
                concat = not is_last
                self.tcr2epi.append(GATBlock(t_in, out_dim, n_heads, concat, dropout))
                self.epi2tcr.append(GATBlock(e_in, out_dim, n_heads, concat, dropout))

            else:
                raise ValueError(f"encoder_type must be 'sage' or 'gat', got '{encoder_type}'")

        self.tcr_res = (
            nn.Linear(hidden_dim, out_dim, bias=False)
            if hidden_dim != out_dim else nn.Identity()
        )
        self.epi_res = (
            nn.Linear(hidden_dim, out_dim, bias=False)
            if hidden_dim != out_dim else nn.Identity()
        )

    def forward(
        self,
        tcr_h   : torch.Tensor,
        epi_h   : torch.Tensor,
        edge_fwd: torch.Tensor,
        edge_rev: torch.Tensor,
    ):
        tcr_res = self.tcr_res(tcr_h)
        epi_res = self.epi_res(epi_h)
        tcr_cur, epi_cur = tcr_h, epi_h

        for r in range(self.n_rounds):
            epi_new = self.tcr2epi[r](tcr_cur, epi_cur, edge_fwd)
            tcr_new = self.epi2tcr[r](epi_cur, tcr_cur, edge_rev)
            tcr_cur, epi_cur = tcr_new, epi_new

        return tcr_cur + tcr_res, epi_cur + epi_res


# ─────────────────────────────────────────────────────────────────────────────
# DECODERS
# ─────────────────────────────────────────────────────────────────────────────

class DotProductDecoder(nn.Module):
    def forward(self, tcr_emb: torch.Tensor, epi_emb: torch.Tensor) -> torch.Tensor:
        return (tcr_emb * epi_emb).sum(dim=-1)


class BilinearMLPDecoder(nn.Module):
    """
    score = MLP([tcr ; epi ; tcr⊙epi ; Bilinear(tcr,epi)])
    """
    def __init__(self, emb_dim: int, hidden_dim: int = 128, dropout: float = 0.1):
        super().__init__()
        self.bilinear = nn.Bilinear(emb_dim, emb_dim, emb_dim)
        self.mlp = nn.Sequential(
            nn.Linear(emb_dim * 4, hidden_dim),
            nn.LayerNorm(hidden_dim),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim // 2, 1),
        )

    def forward(self, tcr_emb: torch.Tensor, epi_emb: torch.Tensor) -> torch.Tensor:
        bil  = self.bilinear(tcr_emb, epi_emb)
        prod = tcr_emb * epi_emb
        x    = torch.cat([tcr_emb, epi_emb, prod, bil], dim=-1)
        return self.mlp(x).squeeze(-1)


# ─────────────────────────────────────────────────────────────────────────────
# FULL MODEL
# ─────────────────────────────────────────────────────────────────────────────

class TCREpitopeGNN(nn.Module):
    """
    Bipartite GNN for TCR–Epitope binding link prediction.

    Forward:
      1. Project TCR and epitope ESM2 features independently
      2. Alternating bipartite message passing (n_rounds)
      3. Residual connections
      4. Score candidate pairs → raw logits (apply BCE in the training loop)
    """
    def __init__(
        self,
        esm_dim     : int   = 320,
        hidden_dim  : int   = 256,
        out_dim     : int   = 128,
        n_rounds    : int   = 2,
        encoder_type: str   = "sage",
        decoder_type: str   = "bilinear",
        n_heads     : int   = 4,
        dropout     : float = 0.1,
    ):
        super().__init__()
        self.tcr_proj = InputProjection(esm_dim, hidden_dim, dropout)
        self.epi_proj = InputProjection(esm_dim, hidden_dim, dropout)
        self.encoder  = AlternatingBipartiteEncoder(
            hidden_dim, out_dim, encoder_type, n_rounds, n_heads, dropout
        )
        if decoder_type == "dot":
            self.decoder = DotProductDecoder()
        elif decoder_type in ("bilinear", "mlp"):
            self.decoder = BilinearMLPDecoder(out_dim, hidden_dim, dropout)
        else:
            raise ValueError(f"decoder_type must be 'dot' or 'bilinear', got '{decoder_type}'")

    def encode(self, data: HeteroData):
        tcr_h    = self.tcr_proj(data["tcr"].x)
        epi_h    = self.epi_proj(data["epitope"].x)
        edge_fwd = data["tcr",     "binds",     "epitope"].edge_index
        edge_rev = data["epitope", "rev_binds", "tcr"    ].edge_index
        return self.encoder(tcr_h, epi_h, edge_fwd, edge_rev)

    def decode(
        self,
        tcr_emb         : torch.Tensor,
        epi_emb         : torch.Tensor,
        edge_label_index: torch.Tensor,
    ) -> torch.Tensor:
        src = edge_label_index[0]
        dst = edge_label_index[1]
        return self.decoder(tcr_emb[src], epi_emb[dst])

    def forward(self, data: HeteroData, edge_label_index: torch.Tensor) -> torch.Tensor:
        tcr_emb, epi_emb = self.encode(data)
        return self.decode(tcr_emb, epi_emb, edge_label_index)

    def count_parameters(self) -> int:
        return sum(p.numel() for p in self.parameters() if p.requires_grad)


# ─────────────────────────────────────────────────────────────────────────────
# FACTORY
# ─────────────────────────────────────────────────────────────────────────────

def build_model(cfg: dict) -> TCREpitopeGNN:
    """
    Build TCREpitopeGNN from a config dict loaded from YAML.

    Expected YAML structure:
        model:
          esm_dim:      320
          hidden_dim:   256
          out_dim:      128
          n_rounds:     2
          encoder_type: sage    # or gat
          decoder_type: bilinear  # or dot
          n_heads:      4       # GAT only
          dropout:      0.1
    """
    m = cfg["model"]
    return TCREpitopeGNN(
        esm_dim      = m.get("esm_dim",      320),
        hidden_dim   = m.get("hidden_dim",   256),
        out_dim      = m.get("out_dim",      128),
        n_rounds     = m.get("n_rounds",       2),
        encoder_type = m.get("encoder_type", "sage"),
        decoder_type = m.get("decoder_type", "bilinear"),
        n_heads      = m.get("n_heads",        4),
        dropout      = m.get("dropout",       0.1),
    )
