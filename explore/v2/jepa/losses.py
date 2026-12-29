"""Loss functions and collapse telemetry for Multimodal Spatial JEPA (SIGReg + SADL).

Implements:
- SIGRegLoss: Sketched Isotropic Gaussian Regularization via the Epps-Pulley
  characteristic-function test on random 1D projections (LeJEPA, Balestriero &
  LeCun 2025).
- SADLLoss: Supply And Demand Loss (Sun et al., arXiv:2611.21596, Nov 2026) — a
  zero-parameter, one-sided constraint on pre-projector encoder representations H
  relative to detached projector outputs Z.
- CompositionMassLoss: Phase 3-compatible multinomial composition + positive
  correlation auxiliary loss + separate total RNA mass loss (decoupling gene
  composition from cell density).
- collapse_telemetry: Effective rank (singular-value entropy) and per-dimension
  standard deviation diagnostics on both H and Z.
"""

from __future__ import annotations

import math
from typing import Dict, Tuple

import torch
from torch import nn
from torch.nn import functional as F


class SIGRegLoss(nn.Module):
    """Sketched Isotropic Gaussian Regularization (Epps-Pulley on random 1D slices).

    For a batch of embeddings Z of shape (B, D), draws `num_slices` random unit
    vectors u_m in R^D, projects s = Z @ U of shape (B, M), and evaluates the
    weighted L2 distance between the empirical characteristic function of each 1D
    slice and the standard normal characteristic function exp(-t^2 / 2).
    """

    def __init__(
        self,
        num_slices: int = 1024,
        num_points: int = 17,
        t_max: float = 3.0,
    ) -> None:
        super().__init__()
        if num_slices < 1:
            raise ValueError("num_slices must be >= 1")
        if num_points < 2:
            raise ValueError("num_points must be >= 2")
        self.num_slices = int(num_slices)
        self.num_points = int(num_points)
        self.t_max = float(t_max)

        # Uniform integration grid on [0, t_max]; exploit symmetry around t = 0.
        t = torch.linspace(0.0, self.t_max, self.num_points, dtype=torch.float32)
        dt = self.t_max / (self.num_points - 1)
        trap = torch.full_like(t, dt)
        trap[0] *= 0.5
        trap[-1] *= 0.5
        # Double non-zero points to integrate symmetrically over [-t_max, t_max].
        sym = torch.ones_like(t)
        sym[1:] = 2.0
        gauss = torch.exp(-0.5 * t.square())
        weights = trap * sym * gauss
        weights = weights / weights.sum()

        self.register_buffer("t_grid", t)
        self.register_buffer("phi_target", gauss)
        self.register_buffer("quad_weights", weights)

    def forward(
        self,
        z: torch.Tensor,
        generator: torch.Generator | None = None,
    ) -> torch.Tensor:
        if z.ndim != 2 or z.shape[0] < 2:
            raise ValueError(f"Expected 2D embeddings with B >= 2, got {tuple(z.shape)}")
        z_f = z.float()
        n, d = z_f.shape

        # Draw M random unit directions on S^{d-1}.
        if generator is not None and z_f.device.type == "cpu":
            dirs = torch.randn((d, self.num_slices), generator=generator, dtype=torch.float32)
        else:
            dirs = torch.randn((d, self.num_slices), device=z_f.device, dtype=torch.float32)
        dirs = F.normalize(dirs, dim=0)

        # 1D projections: (N, M)
        proj = z_f @ dirs

        # Phase matrix: (N, M, K)
        # Keep memory bounded for large slides by subsampling if N is very large.
        angles = proj.unsqueeze(-1) * self.t_grid  # (N, M, K)
        ecf_real = torch.cos(angles).mean(dim=0)  # (M, K)
        ecf_imag = torch.sin(angles).mean(dim=0)  # (M, K)

        diff_sq = (ecf_real - self.phi_target).square() + ecf_imag.square()
        # Weighted characteristic-function L2 discrepancy per 1D slice (0 for exact N(0, 1)).
        ep_per_slice = (diff_sq * self.quad_weights).sum(dim=-1) * math.sqrt(float(n))
        return ep_per_slice.mean()


def _cca_transmission(
    cov_hh: torch.Tensor,
    cov_zz: torch.Tensor,
    cov_hz: torch.Tensor,
    ridge: float,
    max_rank: float,
) -> torch.Tensor:
    """Exact ridge-regularized canonical correlation transmission via Cholesky solve.

    Uses the identity ||C_HH^{-1/2} C_HZ C_ZZ^{-1/2}||_F^2 = tr(C_HH^{-1} C_HZ C_ZZ^{-1} C_HZ^T).
    Unlike `linalg.eigh`, Cholesky solve in float64 is unconditionally stable with
    repeated eigenvalues (e.g. N < D) and has smooth gradients without 1/(λ_i - λ_j) poles.
    """
    hh = cov_hh.double()
    zz = cov_zz.double()
    hz = cov_hz.double()
    dh, dz = hh.shape[0], zz.shape[0]

    # Adaptive floor guarantees strict positive definiteness even on extreme scales.
    r_h = max(float(ridge), 1e-5 * float(torch.trace(hh).detach().clamp_min(0.0)) / dh)
    r_z = max(float(ridge), 1e-5 * float(torch.trace(zz).detach().clamp_min(0.0)) / dz)

    eye_h = torch.eye(dh, device=hh.device, dtype=torch.float64)
    eye_z = torch.eye(dz, device=zz.device, dtype=torch.float64)
    lh = torch.linalg.cholesky(0.5 * (hh + hh.T) + r_h * eye_h)
    lz = torch.linalg.cholesky(0.5 * (zz + zz.T) + r_z * eye_z)

    # A = (C_HH + r_h I)^{-1} C_HZ,  B = (C_ZZ + r_z I)^{-1} C_HZ^T
    a = torch.cholesky_solve(hz, lh)
    b = torch.cholesky_solve(hz.T, lz)
    trace_val = (a * b.T).sum()
    return (trace_val / max_rank).clamp(0.0, 1.0).to(cov_hh.dtype)


class SADLLoss(nn.Module):
    """Supply And Demand Loss (arXiv:2611.21596) for preventing silent encoder collapse.

    Compares endpoint demand capacity q = sqrt(q_reg * q_exc) on detached Z
    against encoder supply capacity k = min(k_exc, k_tr) on H, applying a
    one-sided log-gap penalty:
        S(H, sg(Z)) = [log(q + eps) - log(k + eps)]_+^2
    Zero extra trainable parameters; returns 0 whenever k >= q.
    """

    def __init__(
        self,
        reg_scale: float = 1.0,
        cca_ridge: float = 1e-2,
        eps: float = 1e-6,
    ) -> None:
        super().__init__()
        self.reg_scale = float(reg_scale)
        self.cca_ridge = float(cca_ridge)
        self.eps = float(eps)

    def forward(
        self,
        h: torch.Tensor,
        z: torch.Tensor,
        demand_reg_loss: torch.Tensor,
    ) -> Tuple[torch.Tensor, Dict[str, float]]:
        if h.ndim != 2 or z.ndim != 2 or h.shape[0] != z.shape[0]:
            raise ValueError(f"Mismatched shapes: H={tuple(h.shape)}, Z={tuple(z.shape)}")
        if h.shape[0] < 3:
            raise ValueError("SADLLoss requires at least 3 samples")

        h_f = h.float()
        z_sg = z.detach().float()
        n, dh = h_f.shape
        dz = z_sg.shape[1]

        # Centered representations (removing the shared mean component).
        h_c = h_f - h_f.mean(dim=0, keepdim=True)
        z_c = z_sg - z_sg.mean(dim=0, keepdim=True)

        # 1. Demand capacity q = sqrt(q_reg * q_exc) on detached Z.
        # q_reg rises toward 1 as the endpoint demand regularizer D(Z) -> 0.
        d_val = demand_reg_loss.detach().float().clamp_min(0.0)
        q_reg = torch.exp(-d_val / self.reg_scale)
        q_exc = z_c.square().sum() / (z_sg.square().sum() + self.eps)
        q = torch.sqrt((q_reg * q_exc).clamp_min(0.0))

        # 2. Supply capacity k = min(k_exc, k_tr) on H.
        # k_exc: fraction of H energy carrying sample-dependent differences (drops -> 0
        # if H collapses to a shared mean vector hidden by projector normalization).
        k_exc = h_c.square().sum() / (h_f.square().sum() + self.eps)

        # k_tr: ridge-regularized canonical correlation transmission H -> sg(Z).
        denom = float(n - 1)
        cov_hh = (h_c.T @ h_c) / denom
        cov_zz = (z_c.T @ z_c) / denom
        cov_hz = (h_c.T @ z_c) / denom

        max_rank = float(min(n - 1, dh, dz))
        k_tr = _cca_transmission(cov_hh, cov_zz, cov_hz, self.cca_ridge, max_rank)

        k = torch.minimum(k_exc, k_tr)

        # 3. One-sided log-gap penalty: activates strictly when k < q.
        gap = F.relu(torch.log(q + self.eps) - torch.log(k + self.eps))
        penalty = gap.square()

        stats = {
            "sadl_q": float(q.detach().cpu()),
            "sadl_q_reg": float(q_reg.detach().cpu()),
            "sadl_q_exc": float(q_exc.detach().cpu()),
            "sadl_k": float(k.detach().cpu()),
            "sadl_k_exc": float(k_exc.detach().cpu()),
            "sadl_k_tr": float(k_tr.detach().cpu()),
            "sadl_S": float(penalty.detach().cpu()),
        }
        return penalty, stats


def normalize_composition_rna(
    counts: torch.Tensor,
    totals: torch.Tensor | None = None,
    scale: float = 1e4,
) -> torch.Tensor:
    """Convert raw counts to purely spot-local composition log-expression (CP10K).

    Removes total RNA density (cell count / library size) while preserving each
    slide's true per-gene baseline offsets so 1-4 anchor windows remain strictly
    identical at train and test time and can calibrate cross-study gene shifts.
    """
    c = counts.float().clamp_min(0.0)
    if totals is None:
        t = c.sum(dim=1, keepdim=True)
    else:
        t = totals.float().reshape(-1, 1)
    return torch.log1p(scale * c / t.clamp_min(1.0))


class CompositionMassLoss(nn.Module):
    """Phase 3-aligned two-branch readout loss (gene composition + separate mass).

    Mirrors `explore/v2/phase3_shootout/models.py` (`count_loss(..., 'mult')` +
    positive gene-correlation auxiliary loss + separate log-mass MSE).
    """

    def __init__(self, corr_weight: float = 0.25, mass_weight: float = 0.5) -> None:
        super().__init__()
        self.corr_weight = float(corr_weight)
        self.mass_weight = float(mass_weight)

    def forward(
        self,
        comp_logits: torch.Tensor,
        pred_mass: torch.Tensor,
        counts: torch.Tensor,
        totals: torch.Tensor | None = None,
    ) -> Tuple[torch.Tensor, Dict[str, float]]:
        c = counts.float().clamp_min(0.0)
        t_panel = c.sum(dim=1)
        valid = t_panel > 0

        # 1. Multinomial composition negative log-likelihood (per-spot normalized).
        log_q = F.log_softmax(comp_logits.float(), dim=1)
        nll = -(c * log_q).sum(dim=1)
        if valid.any():
            mult_loss = (nll[valid] / t_panel[valid].clamp_min(1.0)).mean()
        else:
            mult_loss = comp_logits.new_zeros(())

        # 2. Positive per-gene correlation loss on composition (matches Phase 3 auxiliary).
        q = log_q.exp()
        u = torch.log1p(1e4 * q)
        v = torch.log1p(1e4 * c / t_panel.unsqueeze(1).clamp_min(1.0))
        u_c = u - u.mean(dim=0, keepdim=True)
        v_c = v - v.mean(dim=0, keepdim=True)
        u_n = u_c.norm(dim=0)
        v_n = v_c.norm(dim=0)
        active = (u_n > 1e-6) & (v_n > 1e-6)
        if active.any():
            cos = (u_c[:, active] * v_c[:, active]).sum(dim=0) / (u_n[active] * v_n[active])
            corr_loss = 1.0 - cos.mean()
        else:
            corr_loss = comp_logits.new_zeros(())

        # 3. Separate total RNA mass loss (log1p scale).
        t_true = t_panel if totals is None else totals.float().reshape(-1)
        mass_loss = F.mse_loss(
            torch.log1p(pred_mass.float().reshape(-1).clamp_min(1e-4)),
            torch.log1p(t_true.clamp_min(0.0)),
        )

        total = mult_loss + self.corr_weight * corr_loss + self.mass_weight * mass_loss
        stats = {
            "loss_mult": float(mult_loss.detach().cpu()),
            "loss_corr": float(corr_loss.detach().cpu()),
            "loss_mass": float(mass_loss.detach().cpu()),
        }
        return total, stats


@torch.no_grad()
def collapse_telemetry(x: torch.Tensor, prefix: str = "H") -> Dict[str, float]:
    """Compute effective rank (singular-value entropy) and dim std to detect collapse."""
    xf = x.detach().float()
    if xf.ndim != 2 or xf.shape[0] < 2:
        return {
            f"{prefix}_dim_std_mean": 0.0,
            f"{prefix}_dim_std_min": 0.0,
            f"{prefix}_eff_rank": 0.0,
            f"{prefix}_eff_rank_ratio": 0.0,
        }
    std = xf.std(dim=0, unbiased=False)
    xc = xf - xf.mean(dim=0, keepdim=True)
    try:
        svals = torch.linalg.svdvals(xc.double()).float()
    except RuntimeError:
        svals = torch.linalg.svdvals(xc.cpu().double()).float()
    energy = svals.square()
    total_e = energy.sum()
    if float(total_e) <= 1e-12:
        eff_rank = 0.0
    else:
        p = (energy / total_e).clamp_min(1e-12)
        entropy = -(p * p.log()).sum()
        eff_rank = float(entropy.exp().cpu())
    max_rank = float(min(xf.shape[0] - 1, xf.shape[1]))
    return {
        f"{prefix}_dim_std_mean": float(std.mean().cpu()),
        f"{prefix}_dim_std_min": float(std.min().cpu()),
        f"{prefix}_eff_rank": eff_rank,
        f"{prefix}_eff_rank_ratio": eff_rank / max(max_rank, 1.0),
    }
