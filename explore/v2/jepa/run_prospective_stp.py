"""Locked One-Shot Prospective Multi-Organ STP-Bench Runner (`PROSPECTIVE_STP_PROTOCOL.md`).

Enforces strict prospective integrity:
- Asserts `explore/v2/jepa/unified_model.py` SHA-256 == LOCKED_UNIFIED_MODEL_SHA256 at startup
  (zero post-lock model edits permitted!).
- Refuses any sealed cohort token (`gse250346`).
- Extracts frozen `UNI2-h` multi-scale features (`global`, `3x3 target`, and 25-NN spatial
  `neighbor` + `mask_tb`) offline from GCS `patches/*.h5` + `models/encoders_v1/uni2h/`.
- Evaluates equal-playing-field baselines (`LinearProb`, `Path2Space`, `DeepSpot`, `TRIPLEX-UNI2h`)
  head-to-head against locked `MorphoJEPA (no_skip)` (3 seeds: `0, 1, 2`) and
  `MorphoJEPA (no_skip, supervised_only)` (seed `0`) on the exact same official 5-fold splits,
  `hmhvg_1000` gene panel, `UNI2-h` features, and `score.py` Pearson + `shuf_r` / `id_lift` / `panel_r`
  audits.
"""

from __future__ import annotations

import argparse
import copy
import csv
import hashlib
import json
import math
import subprocess
import sys
import time
from dataclasses import asdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import torch
from scipy.spatial import cKDTree
from torch import nn
from torch.nn import functional as F

try:
    from .run_unified_stp import (
        UnifiedSTPTrainConfig,
        predict_unified_stp_slide,
        train_and_select_unified_stp_fold,
    )
    from .stp_bench_jepa import (
        STPSlideSample,
        _atomic_write_json,
        _coords_to_um,
        _set_seed,
        evaluate_stp_slide,
        make_synthetic_stp_cohort,
    )
    from .stp_bench_jepa_v4 import (
        SlidePrecompV4,
        _compute_fold_stats_v4,
        _gather_cross_slide_batch,
        _precompute_slide_context,
    )
    from .unified_model import MorphoJEPAConfig, MorphoJEPAModel
except ImportError:
    from run_unified_stp import (
        UnifiedSTPTrainConfig,
        predict_unified_stp_slide,
        train_and_select_unified_stp_fold,
    )
    from stp_bench_jepa import (
        STPSlideSample,
        _atomic_write_json,
        _coords_to_um,
        _set_seed,
        evaluate_stp_slide,
        make_synthetic_stp_cohort,
    )
    from stp_bench_jepa_v4 import (
        SlidePrecompV4,
        _compute_fold_stats_v4,
        _gather_cross_slide_batch,
        _precompute_slide_context,
    )
    from unified_model import MorphoJEPAConfig, MorphoJEPAModel


LOCKED_UNIFIED_MODEL_SHA256 = "c1696ac8a15aa0ef33593f82e29c9b6927139d51835a9a105965dd9cc5312bce"
ALLOWED_PROSPECTIVE_COHORTS = (
    "snu/GBM",
    "ncche/visium",
    "wustl/BRCA",
    "wustl/PDAC",
    "lausanne/breast_xenium",
)
SEALED_TOKENS = ("gse250346",)


def assert_prospective_guards(cohort: str, verify_model_lock: bool = True) -> None:
    low = str(cohort).lower()
    for tok in SEALED_TOKENS:
        if tok in low:
            raise PermissionError(f"Strictly sealed token '{tok}' blocked in {cohort!r}")
    if cohort not in ("pilot", *ALLOWED_PROSPECTIVE_COHORTS):
        raise PermissionError(f"Cohort {cohort!r} not in authorized prospective list {ALLOWED_PROSPECTIVE_COHORTS}")
    if verify_model_lock:
        model_path = Path(__file__).resolve().parent / "unified_model.py"
        got = hashlib.sha256(model_path.read_bytes()).hexdigest()
        if got != LOCKED_UNIFIED_MODEL_SHA256:
            raise RuntimeError(
                f"LOCKED MODEL SHA-256 MISMATCH! Expected {LOCKED_UNIFIED_MODEL_SHA256}, got {got}. "
                "Zero post-lock edits to unified_model.py are permitted under PROSPECTIVE_STP_PROTOCOL.md."
            )


def _load_uni2h_offline(uni2h_dir: Path, device: torch.device) -> nn.Module:
    """Load MahmoodLab/UNI2-h strictly offline from cached GCS weights."""
    import timm

    timm_kwargs = {
        "model_name": "vit_giant_patch14_224",
        "img_size": 224,
        "patch_size": 14,
        "depth": 24,
        "num_heads": 24,
        "init_values": 1e-5,
        "embed_dim": 1536,
        "mlp_ratio": 2.66667 * 2,
        "num_classes": 0,
        "no_embed_class": True,
        "mlp_layer": timm.layers.SwiGLUPacked,
        "act_layer": torch.nn.SiLU,
        "reg_tokens": 8,
        "dynamic_img_size": True,
        "pretrained": False,
    }
    model = timm.create_model(**timm_kwargs)
    ckpt = torch.load(Path(uni2h_dir) / "pytorch_model.bin", map_location="cpu", weights_only=True)
    missing, unexpected = model.load_state_dict(ckpt, strict=True)
    if missing or unexpected:
        raise RuntimeError(f"UNI2-h state_dict mismatch: missing={missing}, unexpected={unexpected}")
    model.to(device)
    model.eval()
    return model


@torch.no_grad()
def extract_uni2h_features_for_cohort(
    sample_ids: Sequence[str],
    patches_dir: Path,
    emb_dir: Path,
    uni2h_dir: Path,
    device: str = "cuda",
    batch_size: int = 256,
    patches_gcs: Optional[str] = None,
    st_dir: Optional[Path] = None,
) -> None:
    """Extract & cache `global (N,1536)`, `target (N,9,1536)`, & `neighbor (N,25,1536)` offline."""
    import anndata as ad
    import h5py

    g_dir = Path(emb_dir) / "global" / "features_uni_v2"
    t_dir = Path(emb_dir) / "target" / "features_uni_v2"
    n_dir = Path(emb_dir) / "neighbor" / "features_uni_v2"
    for d in (g_dir, t_dir, n_dir):
        d.mkdir(parents=True, exist_ok=True)
    Path(patches_dir).mkdir(parents=True, exist_ok=True)

    todo = [
        sid
        for sid in sample_ids
        if not ((g_dir / f"{sid}.h5").is_file() and (t_dir / f"{sid}.h5").is_file() and (n_dir / f"{sid}.h5").is_file())
    ]
    if not todo:
        print(f"[uni2h] All {len(sample_ids)} slides already extracted; skipping.", flush=True)
        return

    dev = torch.device(device)
    model = _load_uni2h_offline(uni2h_dir, dev)
    amp_enabled = dev.type == "cuda"
    amp_dtype = torch.bfloat16 if (amp_enabled and torch.cuda.is_bf16_supported()) else torch.float16
    mean = torch.tensor([0.485, 0.456, 0.406], device=dev, dtype=torch.float32).view(1, 3, 1, 1)
    std = torch.tensor([0.229, 0.224, 0.225], device=dev, dtype=torch.float32).view(1, 3, 1, 1)

    def _encode_uint8_nhwc(imgs_np: np.ndarray) -> np.ndarray:
        n_tot = len(imgs_np)
        out_arr = np.empty((n_tot, 1536), dtype=np.float16)
        for s in range(0, n_tot, batch_size):
            e = min(n_tot, s + batch_size)
            x = torch.from_numpy(imgs_np[s:e]).to(dev, non_blocking=True)
            x = x.permute(0, 3, 1, 2).float() / 255.0
            if x.shape[-1] != 224 or x.shape[-2] != 224:
                x = F.interpolate(x, size=(224, 224), mode="bilinear", align_corners=False)
            x = (x - mean) / std
            with torch.amp.autocast("cuda", dtype=amp_dtype, enabled=amp_enabled):
                feats = model(x)
            out_arr[s:e] = feats.detach().cpu().to(torch.float16).numpy()
        return out_arr

    for idx_s, sid in enumerate(todo, 1):
        t0 = time.time()
        p_path = Path(patches_dir) / f"{sid}.h5"
        downloaded_here = False
        if not p_path.is_file() and patches_gcs:
            url = f"{patches_gcs.rstrip('/')}/{sid}.h5"
            subprocess.run(["gcloud", "storage", "cp", url, str(p_path)], check=True)
            downloaded_here = True

        with h5py.File(p_path, "r") as f:
            imgs = np.asarray(f["img"][:])  # (N, H, W, 3) uint8
            b_key = "barcodes" if "barcodes" in f else "barcode"
            raw_b = np.asarray(f[b_key][:])
            if raw_b.ndim == 2:
                raw_b = raw_b[:, 0]
            raw_b = raw_b.reshape(-1)
            bcs = np.array([(v.decode("utf-8") if isinstance(v, (bytes, np.bytes_)) else str(v)).strip() for v in raw_b])
            if "coords" in f:
                coords = np.asarray(f["coords"][:], dtype=np.float32)
            elif st_dir is not None and (Path(st_dir) / f"{sid}.h5ad").is_file():
                adata = ad.read_h5ad(Path(st_dir) / f"{sid}.h5ad")
                obs_idx = {str(b).strip(): i for i, b in enumerate(adata.obs_names)}
                sp = np.asarray(adata.obsm["spatial"], dtype=np.float32)
                coords = np.zeros((len(bcs), 2), dtype=np.float32)
                for i_b, b_str in enumerate(bcs):
                    if b_str in obs_idx:
                        coords[i_b] = sp[obs_idx[b_str], :2]
            else:
                raise KeyError(f"{sid}: neither patches.h5['coords'] nor st.h5ad obsm['spatial'] found")
        raw_b_bytes = np.array([b.encode("utf-8") for b in bcs], dtype="S")

        n_spots, h_px, w_px, _ = imgs.shape
        # 1. Global (N, 1536)
        if not (g_dir / f"{sid}.h5").is_file():
            xg = _encode_uint8_nhwc(imgs)
            tmp = g_dir / f"{sid}.h5.tmp"
            with h5py.File(tmp, "w") as out_f:
                out_f.create_dataset("features", data=xg)
                out_f.create_dataset("barcodes", data=raw_b_bytes)
                out_f.create_dataset("coords", data=coords)
            tmp.replace(g_dir / f"{sid}.h5")
        else:
            with h5py.File(g_dir / f"{sid}.h5", "r") as gf:
                xg = np.asarray(gf["features"][:], dtype=np.float16)

        # 2. Target 3x3 sub-crops (N, 9, 1536) — GPU bilinear resize for 3-4x faster extraction
        if not (t_dir / f"{sid}.h5").is_file():
            ch, cw = h_px // 3, w_px // 3
            xt = np.empty((n_spots, 9, 1536), dtype=np.float16)
            chunk_spots = max(1, batch_size // 9)
            for s in range(0, n_spots, chunk_spots):
                e = min(n_spots, s + chunk_spots)
                c = e - s
                full_gpu = torch.from_numpy(imgs[s:e]).to(dev, non_blocking=True).permute(0, 3, 1, 2).float() / 255.0
                sub_list = []
                for r_i in range(3):
                    for c_i in range(3):
                        r0, c0 = r_i * ch, c_i * cw
                        r1 = h_px if r_i == 2 else (r_i + 1) * ch
                        c1 = w_px if c_i == 2 else (c_i + 1) * cw
                        crop = F.interpolate(full_gpu[:, :, r0:r1, c0:c1], size=(224, 224), mode="bilinear", align_corners=False)
                        sub_list.append(crop)
                # Stack (c, 9, 3, 224, 224) -> (c*9, 3, 224, 224)
                batch_t = torch.stack(sub_list, dim=1).reshape(c * 9, 3, 224, 224)
                batch_t = (batch_t - mean) / std
                with torch.amp.autocast("cuda", dtype=amp_dtype, enabled=amp_enabled):
                    f_sub = model(batch_t)
                xt[s:e] = f_sub.detach().cpu().to(torch.float16).reshape(c, 9, 1536).numpy()
            tmp = t_dir / f"{sid}.h5.tmp"
            with h5py.File(tmp, "w") as out_f:
                out_f.create_dataset("features", data=xt)
                out_f.create_dataset("barcodes", data=raw_b_bytes)
                out_f.create_dataset("coords", data=coords)
            tmp.replace(t_dir / f"{sid}.h5")

        # 3. Spatial 25-neighbor grid (N, 25, 1536) + mask_tb (N, 25) from physical 2D spot coordinates
        if not (n_dir / f"{sid}.h5").is_file():
            pts = coords.astype(np.float64)
            tree = cKDTree(pts)
            k_nn = min(25, n_spots)
            dists, nbr_idx = tree.query(pts, k=k_nn)
            if k_nn == 1:
                dists = dists[:, None]
                nbr_idx = nbr_idx[:, None]
            nn1 = dists[:, 1] if k_nn > 1 else np.ones(n_spots)
            med_pitch = float(np.median(nn1[nn1 > 0])) if np.any(nn1 > 0) else 1.0
            max_rad = 3.5 * med_pitch
            xn = np.zeros((n_spots, 25, 1536), dtype=np.float16)
            mask_tb = np.zeros((n_spots, 25), dtype=np.float32)
            # Sort each spot's 25 neighbors deterministically by quantized 2D offset (dy, dx)
            for i in range(n_spots):
                rel = pts[nbr_idx[i]] - pts[i : i + 1]
                keys = np.lexsort((np.round(rel[:, 0] / max(med_pitch, 1e-6)), np.round(rel[:, 1] / max(med_pitch, 1e-6)), dists[i] > 1e-6))
                ord_idx = nbr_idx[i][keys]
                ord_d = dists[i][keys]
                valid = (ord_d <= max_rad).astype(np.float32)
                valid[0] = 1.0
                xn[i, :k_nn] = xg[ord_idx]
                mask_tb[i, :k_nn] = valid
            tmp = n_dir / f"{sid}.h5.tmp"
            with h5py.File(tmp, "w") as out_f:
                out_f.create_dataset("features", data=xn)
                out_f.create_dataset("mask_tb", data=mask_tb)
                out_f.create_dataset("barcodes", data=raw_b_bytes)
                out_f.create_dataset("coords", data=coords)
            tmp.replace(n_dir / f"{sid}.h5")

        if downloaded_here and p_path.is_file():
            p_path.unlink(missing_ok=True)
        print(f"[uni2h] ({idx_s}/{len(todo)}) {sid}: {n_spots} spots extracted in {time.time() - t0:.1f}s", flush=True)


def load_prospective_stp_cohort(
    cohort: str,
    data_dir: Path,
    meta_dir: Path,
    gene_set: str = "hmhvg_1000",
) -> Tuple[Dict[str, STPSlideSample], List[Dict[str, str]], List[str], np.ndarray, np.ndarray]:
    """Load any authorized STP-Bench cohort with exact official splits and gene sets."""
    import anndata as ad
    import h5py
    from scipy import sparse

    assert_prospective_guards(cohort, verify_model_lock=False)
    ids_path = Path(meta_dir) / "ids.csv"
    genes_path = Path(meta_dir) / "genes.json"
    with ids_path.open("r", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    sets = json.loads(genes_path.read_text(encoding="utf-8"))["sets"]
    target_genes = list(sets[gene_set]["genes"])
    hmhvg_200_genes = list(sets["hmhvg_200"]["genes"])
    fixed_200_genes = list(sets.get("eval_fixed200", sets["hmhvg_200"])["genes"])
    hmhvg_idx = np.array([target_genes.index(g) for g in hmhvg_200_genes if g in target_genes], dtype=np.int64)
    fixed_idx = np.array([target_genes.index(g) for g in fixed_200_genes if g in target_genes], dtype=np.int64)

    def _read_h5(p: Path):
        with h5py.File(p, "r") as f:
            key = "features" if "features" in f else "embeddings"
            feats = np.asarray(f[key][:])
            bk = "barcodes" if "barcodes" in f else "barcode"
            raw_b = np.asarray(f[bk][:]).reshape(-1)
            bcs = np.array([v.decode() if isinstance(v, bytes) else str(v) for v in raw_b])
            coords = np.asarray(f["coords"][:], dtype=np.float32) if "coords" in f else None
            mask_tb = np.asarray(f["mask_tb"][:], dtype=np.float32) if "mask_tb" in f else None
        return feats, bcs, coords, mask_tb

    slides: Dict[str, STPSlideSample] = {}
    for row in rows:
        sid = row["sample_id"]
        assert_prospective_guards(cohort, verify_model_lock=False)
        for tok in SEALED_TOKENS:
            if tok in sid.lower():
                raise PermissionError(f"Blocked sealed sample_id {sid!r}")

        xg, bg, coords, _ = _read_h5(Path(data_dir) / "emb" / "global" / "features_uni_v2" / f"{sid}.h5")
        xt, bt, _, _ = _read_h5(Path(data_dir) / "emb" / "target" / "features_uni_v2" / f"{sid}.h5")
        xn, bn, _, mask_tb = _read_h5(Path(data_dir) / "emb" / "neighbor" / "features_uni_v2" / f"{sid}.h5")
        if not (np.array_equal(bg, bt) and np.array_equal(bg, bn)):
            raise ValueError(f"{sid}: barcode order mismatch across global/target/neighbor")
        if coords is None:
            raise ValueError(f"{sid}: missing coords")
        if mask_tb is None:
            mask_tb = np.ones(xn.shape[:2], dtype=np.float32)

        adata = ad.read_h5ad(Path(data_dir) / "st" / f"{sid}.h5ad")
        var_idx = {}
        for i, v in enumerate(adata.var_names):
            var_idx.setdefault(str(v), i)
        cols = np.array([var_idx[g] for g in target_genes], dtype=np.int64)
        obs_idx = {str(b).strip(): i for i, b in enumerate(adata.obs_names)}
        keep_p = [i_b for i_b, b in enumerate(bg) if str(b).strip() in obs_idx]
        if len(keep_p) == 0:
            raise ValueError(f"{sid}: 0 aligned barcodes between emb and st.h5ad")
        keep_p_arr = np.asarray(keep_p, dtype=np.int64)
        row_sel = np.array([obs_idx[str(bg[i_b]).strip()] for i_b in keep_p], dtype=np.int64)
        xg, xt, xn = xg[keep_p_arr], xt[keep_p_arr], xn[keep_p_arr]
        mask_tb, coords, bg = mask_tb[keep_p_arr], coords[keep_p_arr], bg[keep_p_arr]
        mat = adata.X[row_sel][:, cols]
        counts = (mat.toarray() if sparse.issparse(mat) else np.asarray(mat)).astype(np.float32)
        counts = np.maximum(counts, 0.0)
        px_sz = float(row["pixel_size"]) if row.get("pixel_size") else 0.0
        coords_um = (coords.astype(np.float32) * px_sz) if px_sz > 0 else _coords_to_um(coords)

        slides[sid] = STPSlideSample(
            sample_id=sid,
            x_global=torch.from_numpy(xg.astype(np.float16)),
            x_target=torch.from_numpy(xt.astype(np.float16)),
            x_neighbor=torch.from_numpy(xn.astype(np.float16)),
            mask_tb=torch.from_numpy(mask_tb.astype(np.float32)),
            coords=torch.from_numpy(coords_um.astype(np.float32)),
            counts=torch.from_numpy(counts),
            y_log1p=torch.from_numpy(np.log1p(counts).astype(np.float32)),
            barcodes=tuple(str(b) for b in bg),
        )
    return slides, rows, target_genes, hmhvg_idx, fixed_idx


# ==============================================================================
# Equal-Playing-Field Published STP-Bench Baseline Architectures (In-Memory GPU)
# ==============================================================================

class OfficialLinearProb(nn.Module):
    """STP-Bench `LinearProb`: linear head + Softplus on frozen UNI2-h `global`."""

    def __init__(self, img_dim: int, n_genes: int) -> None:
        super().__init__()
        self.fc = nn.Linear(img_dim, n_genes)
        self.act = nn.Softplus()

    def forward(self, batch: Dict[str, torch.Tensor]) -> torch.Tensor:
        return self.act(self.fc(batch["x_global"].float()))


class OfficialPath2Space(nn.Module):
    """STP-Bench `Path2Space`: LayerNorm MLP + Softplus on frozen UNI2-h `global` + spatial context."""

    def __init__(self, img_dim: int, n_genes: int, hidden: int = 512, dropout: float = 0.25) -> None:
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(2 * img_dim, hidden),
            nn.LayerNorm(hidden),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, hidden),
            nn.LayerNorm(hidden),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, n_genes),
            nn.Softplus(),
        )

    def forward(self, batch: Dict[str, torch.Tensor]) -> torch.Tensor:
        x = torch.cat([batch["x_global"].float(), batch["x_knn8"].float()], dim=-1)
        return self.net(x)


class OfficialDeepSpot(nn.Module):
    """STP-Bench `DeepSpot`: `phi2rho_size=512`, `n_ensemble=10`, `p=0.3`, `spot_subspot_neighbors`."""

    def __init__(
        self,
        img_dim: int,
        n_genes: int,
        phi2rho_size: int = 512,
        n_ensemble: int = 10,
        dropout: float = 0.30,
    ) -> None:
        super().__init__()
        self.phi_spot = nn.Sequential(
            nn.Dropout(dropout),
            nn.Linear(img_dim, phi2rho_size),
            nn.ReLU(),
        )
        self.phi_sub = nn.Sequential(
            nn.Dropout(dropout),
            nn.Linear(img_dim, phi2rho_size),
            nn.ReLU(),
        )
        self.phi_nbr = nn.Sequential(
            nn.Dropout(dropout),
            nn.Linear(img_dim, phi2rho_size),
            nn.ReLU(),
        )
        self.rhos = nn.ModuleList(
            [
                nn.Sequential(
                    nn.Dropout(dropout),
                    nn.Linear(3 * phi2rho_size, phi2rho_size),
                    nn.ReLU(),
                    nn.Dropout(dropout),
                    nn.Linear(phi2rho_size, n_genes),
                    nn.Softplus(),
                )
                for _ in range(n_ensemble)
            ]
        )

    def forward(self, batch: Dict[str, torch.Tensor]) -> torch.Tensor:
        h_s = self.phi_spot(batch["x_global"].float())
        h_t = self.phi_sub(batch["x_target"].float()).mean(dim=1)
        m = batch["mask_tb"].float()
        m_sum = m.sum(dim=1, keepdim=True).clamp_min(1.0)
        h_n = (self.phi_nbr(batch["x_neighbor"].float()) * m.unsqueeze(-1)).sum(dim=1) / m_sum
        z = torch.cat([h_s, h_t, h_n], dim=-1)
        return torch.stack([rho(z) for rho in self.rhos], dim=0).mean(dim=0)


class OfficialTriplexUNI2h(nn.Module):
    """STP-Bench `TRIPLEX` multi-scale Transformer on frozen `UNI2-h` (`global + target + neighbor`)."""

    def __init__(
        self,
        img_dim: int,
        n_genes: int,
        d_model: int = 512,
        n_heads: int = 8,
        dropout: float = 0.15,
    ) -> None:
        super().__init__()
        self.proj_t = nn.Sequential(nn.Linear(img_dim, d_model), nn.LayerNorm(d_model), nn.GELU())
        self.proj_n = nn.Sequential(nn.Linear(img_dim, d_model), nn.LayerNorm(d_model), nn.GELU())
        self.proj_g = nn.Sequential(nn.Linear(2 * img_dim, d_model), nn.LayerNorm(d_model), nn.GELU())
        self.pos_n = nn.Parameter(torch.randn(1, 25, d_model) * 0.02)
        enc_layer = nn.TransformerEncoderLayer(
            d_model=d_model, nhead=n_heads, dim_feedforward=d_model * 2,
            dropout=dropout, activation="gelu", batch_first=True, norm_first=True,
        )
        self.nbr_enc = nn.TransformerEncoder(enc_layer, num_layers=2)
        self.fusion_attn = nn.MultiheadAttention(d_model, n_heads, dropout=dropout, batch_first=True)
        self.fusion_norm = nn.LayerNorm(d_model)
        self.head_t = nn.Sequential(nn.Linear(d_model, n_genes), nn.Softplus())
        self.head_n = nn.Sequential(nn.Linear(d_model, n_genes), nn.Softplus())
        self.head_g = nn.Sequential(nn.Linear(d_model, n_genes), nn.Softplus())
        self.head_f = nn.Sequential(nn.Linear(3 * d_model, d_model), nn.GELU(), nn.Dropout(dropout), nn.Linear(d_model, n_genes), nn.Softplus())

    def forward(self, batch: Dict[str, torch.Tensor]) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
        ht = self.proj_t(batch["x_global"].float() + batch["x_target"].float().mean(dim=1)) * 0.5
        xn = self.proj_n(batch["x_neighbor"].float()) + self.pos_n[:, : batch["x_neighbor"].shape[1], :]
        pad_mask = batch["mask_tb"].float() <= 0.5
        all_pad = pad_mask.all(dim=1)
        if all_pad.any():
            pad_mask = pad_mask.clone()
            pad_mask[all_pad, 0] = False
        hn_seq = self.nbr_enc(xn, src_key_padding_mask=pad_mask)
        valid = (~pad_mask).float().unsqueeze(-1)
        hn = (hn_seq * valid).sum(dim=1) / valid.sum(dim=1).clamp_min(1.0)
        hg = self.proj_g(torch.cat([batch["x_knn32"].float(), batch["x_slide_mean"].float()], dim=-1))

        tokens = torch.stack([ht, hn, hg], dim=1)  # (B, 3, D)
        f_tok, _ = self.fusion_attn(tokens, tokens, tokens, need_weights=False)
        f_tok = self.fusion_norm(tokens + f_tok)
        pf = self.head_f(f_tok.reshape(f_tok.shape[0], -1))
        return pf, self.head_t(ht), self.head_n(hn), self.head_g(hg)


def _train_baseline_fold(
    name: str,
    train_slides: List[SlidePrecompV4],
    val_slides: List[SlidePrecompV4],
    hmhvg_idx: np.ndarray,
    img_dim: int,
    n_genes: int,
    epochs: int = 30,
    batch_size: int = 128,
    lr: float = 1e-4,
    seed: int = 0,
    device: str = "cuda",
    use_amp: bool = True,
) -> Tuple[nn.Module, Dict]:
    _set_seed(seed)
    rng = np.random.default_rng(seed)
    dev = torch.device(device)

    if name == "LinearProb":
        model: nn.Module = OfficialLinearProb(img_dim, n_genes)
    elif name == "Path2Space":
        model = OfficialPath2Space(img_dim, n_genes, hidden=min(512, max(64, img_dim)))
    elif name == "DeepSpot":
        model = OfficialDeepSpot(img_dim, n_genes, phi2rho_size=min(512, max(64, img_dim)), n_ensemble=10)
    elif name == "TRIPLEX-UNI2h":
        model = OfficialTriplexUNI2h(img_dim, n_genes, d_model=min(512, max(64, img_dim)), n_heads=(8 if img_dim >= 64 else 4))
    else:
        raise ValueError(f"Unknown baseline: {name}")
    model.to(dev)

    all_s = np.concatenate([np.full(s.x_global.shape[0], i, dtype=np.int32) for i, s in enumerate(train_slides)])
    all_i = np.concatenate([np.arange(s.x_global.shape[0], dtype=np.int64) for s in train_slides])
    n_tot = len(all_s)
    bs = min(batch_size, n_tot)

    opt = torch.optim.Adam(model.parameters(), lr=lr, weight_decay=1e-4)
    sched = torch.optim.lr_scheduler.ReduceLROnPlateau(opt, mode="max", factor=0.2, patience=4)
    amp_enabled = bool(use_amp and dev.type == "cuda")
    amp_dtype = torch.bfloat16 if (amp_enabled and torch.cuda.is_bf16_supported()) else torch.float16
    scaler = torch.amp.GradScaler("cuda", enabled=(amp_enabled and amp_dtype == torch.float16))

    best_val = -np.inf
    best_ep = 1
    best_state: Dict[str, torch.Tensor] = {}
    no_imp = 0

    @torch.no_grad()
    def _pred_slide(sl: SlidePrecompV4) -> np.ndarray:
        model.eval()
        n = sl.x_global.shape[0]
        parts = []
        sm = sl.x_slide_mean.to(dev)
        ss = sl.x_slide_std.to(dev)
        for st in range(0, n, 512):
            en = min(n, st + 512)
            c = en - st
            b = {
                "x_global": sl.x_global[st:en].to(dev),
                "x_target": sl.x_target[st:en].to(dev),
                "x_neighbor": sl.x_neighbor[st:en].to(dev),
                "mask_tb": sl.mask_tb[st:en].to(dev),
                "x_knn8": sl.x_knn8[st:en].to(dev),
                "x_knn32": sl.x_knn32[st:en].to(dev),
                "x_slide_mean": sm.expand(c, -1),
                "x_slide_std": ss.expand(c, -1),
            }
            out = model(b)
            p = out[0] if isinstance(out, tuple) else out
            parts.append(p.detach().cpu().numpy().astype(np.float64))
        return np.concatenate(parts, axis=0)

    for epoch in range(epochs):
        model.train()
        perm = rng.permutation(n_tot)
        for st in range(0, n_tot, bs):
            en = min(n_tot, st + bs)
            if en - st < 8 and n_tot >= 16:
                continue
            sel = perm[st:en]
            batch = _gather_cross_slide_batch(train_slides, all_s[sel], all_i[sel], dev, include_targets=True)
            y = batch["y_log1p"].float()
            with torch.amp.autocast("cuda", dtype=amp_dtype, enabled=amp_enabled):
                out = model(batch)
                if isinstance(out, tuple):
                    pf, pt, pn, pg = out
                    loss = F.mse_loss(pf.float(), y) + 0.3 * (
                        F.mse_loss(pt.float(), y) + F.mse_loss(pn.float(), y) + F.mse_loss(pg.float(), y)
                    ) / 3.0
                else:
                    loss = F.mse_loss(out.float(), y)
            opt.zero_grad(set_to_none=True)
            if scaler.is_enabled():
                scaler.scale(loss).backward()
                scaler.unscale_(opt)
                torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
                scaler.step(opt)
                scaler.update()
            else:
                loss.backward()
                torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
                opt.step()

        vr_list = []
        for vs in val_slides:
            pv = _pred_slide(vs)
            _, mv = evaluate_stp_slide(pv, vs.counts.numpy(), hmhvg_idx)
            vr_list.append(mv["all_302"])
        vr = float(np.mean(vr_list))
        sched.step(vr)
        if vr > best_val + 1e-5:
            best_val = vr
            best_ep = epoch + 1
            best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
            no_imp = 0
        else:
            no_imp += 1
            if no_imp >= 10:
                break

    model.load_state_dict(best_state)
    model.eval()
    return model, {"selected_epoch": best_ep, "best_val_all": best_val}


def run_prospective_cohort(
    cohort: str,
    slides: Dict[str, STPSlideSample],
    rows: List[Dict[str, str]],
    target_genes: List[str],
    hmhvg_idx: np.ndarray,
    fixed_idx: np.ndarray,
    out_dir: Path,
    baselines: Sequence[str] = ("LinearProb", "Path2Space", "DeepSpot", "TRIPLEX-UNI2h"),
    jepa_seeds: Sequence[int] = (0, 1, 2),
    include_sup_ablation: bool = True,
    epochs: int = 30,
    d_model: int = 512,
    n_ensemble: int = 8,
    device: str = "auto",
    use_amp: bool = True,
    verify_model_lock: bool = True,
) -> Dict:
    assert_prospective_guards(cohort, verify_model_lock=verify_model_lock)
    if device == "auto":
        device = "cuda" if torch.cuda.is_available() else "cpu"

    out_dir = Path(out_dir)
    done_dir = out_dir / "done"
    pred_dir = out_dir / "preds"
    done_dir.mkdir(parents=True, exist_ok=True)
    pred_dir.mkdir(parents=True, exist_ok=True)

    print(f"[prospective:{cohort}] Precomputing self-excluded spatial contexts ({len(slides)} slides)...", flush=True)
    t_pre = time.time()
    pre_slides = {sid: _precompute_slide_context(s) for sid, s in slides.items()}
    print(f"[prospective:{cohort}] Precomputed in {time.time() - t_pre:.1f}s", flush=True)

    fold_cols = sorted(k for k in rows[0].keys() if k.startswith("fold_"))
    folds = [int(c.split("_")[1]) for c in fold_cols]
    s0 = next(iter(pre_slides.values()))
    img_dim = int(s0.x_global.shape[1])
    n_genes = len(target_genes)

    # Arms list: baselines (1 seed) + locked MorphoJEPA (no_skip, 3 seeds) + optional supervised ablation (1 seed)
    arms: List[Tuple[str, Sequence[int]]] = [(b, (0,)) for b in baselines]
    arms.append(("MorphoJEPA_locked", tuple(jepa_seeds)))
    if include_sup_ablation:
        arms.append(("MorphoJEPA_sup_only", (0,)))

    agg_out: Dict[str, Dict] = {}
    per_seed_out: Dict[str, Dict] = {}

    for arm, seeds in arms:
        seed_blks = []
        for seed in seeds:
            fold_recs = []
            test_r_rows: List[np.ndarray] = []

            for fold in folds:
                ckpt_path = done_dir / f"{arm}_fold{fold}_seed{seed}.json"
                r_path = pred_dir / f"{arm}_fold{fold}_seed{seed}_test_r.npy"
                if ckpt_path.is_file() and r_path.is_file():
                    rec = json.loads(ckpt_path.read_text(encoding="utf-8"))
                    r_arr = np.load(r_path)
                    fold_recs.append(rec)
                    for rr in r_arr:
                        test_r_rows.append(rr)
                    print(f"[resume] {ckpt_path.name} hm200={rec['test']['hmhvg_200']:.4f} all={rec['test']['all_genes']:.4f}", flush=True)
                    continue

                tr_ids = [r["sample_id"] for r in rows if r[f"fold_{fold}"] == "train"]
                va_ids = [r["sample_id"] for r in rows if r[f"fold_{fold}"] == "val"]
                te_ids = [r["sample_id"] for r in rows if r[f"fold_{fold}"] == "test"]
                tr_slides = [pre_slides[sid] for sid in tr_ids]
                va_slides = [pre_slides[sid] for sid in va_ids]
                te_slides = [pre_slides[sid] for sid in te_ids]

                t0 = time.time()
                if arm in ("MorphoJEPA_locked", "MorphoJEPA_sup_only"):
                    # LOCKED hyperparameters per PROSPECTIVE_STP_PROTOCOL.md
                    mcfg = MorphoJEPAConfig(
                        img_dim=img_dim,
                        n_genes=n_genes,
                        d_model=d_model,
                        d_proj=d_model,
                        n_heads=(8 if d_model >= 64 else 4),
                        has_tiles=True,
                        n_ensemble=n_ensemble,
                        ens_hidden=d_model,
                        readout_type="log1p",
                        use_spatial_context=True,
                        use_linear_skip=False,
                    )
                    model = MorphoJEPAModel(mcfg)
                    tcfg = UnifiedSTPTrainConfig(
                        arm=arm,
                        use_jepa=(arm == "MorphoJEPA_locked"),
                        epochs=epochs,
                        batch_size=(256 if img_dim >= 256 else 64),
                        lr=3e-4,
                        sigreg_slices=(256 if img_dim >= 256 else 64),
                        use_amp=(use_amp and device == "cuda"),
                        seed=int(seed),
                        device=device,
                    )
                    _, tr_meta = train_and_select_unified_stp_fold(model, tr_slides, va_slides, hmhvg_idx, tcfg)
                    pred_fn = lambda sl: predict_unified_stp_slide(model, sl, device=device)
                else:
                    b_model, tr_meta = _train_baseline_fold(
                        name=arm,
                        train_slides=tr_slides,
                        val_slides=va_slides,
                        hmhvg_idx=hmhvg_idx,
                        img_dim=img_dim,
                        n_genes=n_genes,
                        epochs=epochs,
                        batch_size=(128 if img_dim >= 256 else 64),
                        lr=1e-4,
                        seed=int(seed),
                        device=device,
                        use_amp=(use_amp and device == "cuda"),
                    )
                    dev = torch.device(device)
                    @torch.no_grad()
                    def _b_pred(sl: SlidePrecompV4) -> np.ndarray:
                        b_model.eval()
                        n = sl.x_global.shape[0]
                        sm = sl.x_slide_mean.to(dev)
                        ss = sl.x_slide_std.to(dev)
                        pts = []
                        for st in range(0, n, 512):
                            en = min(n, st + 512)
                            c = en - st
                            bb = {
                                "x_global": sl.x_global[st:en].to(dev),
                                "x_target": sl.x_target[st:en].to(dev),
                                "x_neighbor": sl.x_neighbor[st:en].to(dev),
                                "mask_tb": sl.mask_tb[st:en].to(dev),
                                "x_knn8": sl.x_knn8[st:en].to(dev),
                                "x_knn32": sl.x_knn32[st:en].to(dev),
                                "x_slide_mean": sm.expand(c, -1),
                                "x_slide_std": ss.expand(c, -1),
                            }
                            out = b_model(bb)
                            p = out[0] if isinstance(out, tuple) else out
                            pts.append(p.detach().cpu().numpy().astype(np.float64))
                        return np.concatenate(pts, axis=0)
                    pred_fn = _b_pred

                te_out: Dict[str, Dict[str, float]] = {}
                fold_r = []
                for ts in te_slides:
                    pt = pred_fn(ts)
                    r_g, mt = evaluate_stp_slide(pt, ts.counts.numpy(), hmhvg_idx)
                    mt["all_genes"] = mt.pop("all_302")
                    mt["eval_fixed200"] = float(np.nanmean(r_g[fixed_idx])) if len(fixed_idx) > 0 else mt["hmhvg_200"]
                    te_out[ts.sample_id] = mt
                    fold_r.append(r_g)
                    test_r_rows.append(r_g)

                np.save(r_path, np.stack(fold_r, axis=0))
                ks = list(next(iter(te_out.values())).keys())
                te_avg = {k: float(np.mean([v[k] for v in te_out.values()])) for k in ks}
                rec = {
                    "cohort": cohort,
                    "arm": arm,
                    "fold": int(fold),
                    "seed": int(seed),
                    "elapsed_sec": round(time.time() - t0, 2),
                    **tr_meta,
                    "test": {**te_avg, "slides": te_out},
                }
                _atomic_write_json(ckpt_path, rec)
                fold_recs.append(rec)
                print(
                    f"[done] {cohort} {arm} F{fold} s{seed} ({rec['elapsed_sec']}s, ep={rec['selected_epoch']}) "
                    f"hm200={te_avg['hmhvg_200']:.4f} fix200={te_avg['eval_fixed200']:.4f} "
                    f"all={te_avg['all_genes']:.4f} panel={te_avg['panel_r']:.4f} "
                    f"shuf={te_avg['shuf_r']:.4f} id={te_avg['id_lift_raw']:.4f}",
                    flush=True,
                )

            pg = np.nanmean(np.stack(test_r_rows, axis=0), axis=0)
            blk = {
                "arm": arm,
                "seed": int(seed),
                "genewise_median": float(np.nanmedian(pg)),
                "genes_ge_07": int((pg >= 0.7).sum()),
                "hmhvg_200": float(np.mean([r["test"]["hmhvg_200"] for r in fold_recs])),
                "eval_fixed200": float(np.mean([r["test"]["eval_fixed200"] for r in fold_recs])),
                "all_genes": float(np.mean([r["test"]["all_genes"] for r in fold_recs])),
                "panel_r": float(np.mean([r["test"]["panel_r"] for r in fold_recs])),
                "shuf_r": float(np.mean([r["test"]["shuf_r"] for r in fold_recs])),
                "id_lift": float(np.mean([r["test"]["id_lift_raw"] for r in fold_recs])),
                "folds": fold_recs,
            }
            per_seed_out[f"{arm}_seed{seed}"] = blk
            seed_blks.append(blk)

        a_blk: Dict[str, object] = {"n_seeds": len(seed_blks), "seeds": list(seeds)}
        for mk in ("genewise_median", "genes_ge_07", "hmhvg_200", "eval_fixed200", "all_genes", "panel_r", "shuf_r", "id_lift"):
            vals = [float(b[mk]) for b in seed_blks]
            a_blk[mk] = float(np.mean(vals))
            a_blk[mk + "_sd"] = float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0
        agg_out[arm] = a_blk

    lines = [
        f"# Locked Prospective STP-Bench Evaluation — `{cohort}` ({len(slides)} slides, {n_genes} genes, {len(folds)} folds)",
        "",
        f"- **Locked `unified_model.py` SHA-256:** `{LOCKED_UNIFIED_MODEL_SHA256}`",
        "",
        "| Model | Seeds | `median` ↑ | `genes ≥ 0.7` ↑ | `hmhvg_200` ↑ | `eval_fixed200` ↑ | `all_genes` ↑ | `panel_r` ↑ | `shuf_r` | `id_lift` ↑ |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for arm, blk in agg_out.items():
        n_s = int(blk["n_seeds"])
        def _f(k: str, d: int = 4) -> str:
            m, sd = float(blk[k]), float(blk[k + "_sd"])
            return f"{m:.{d}f} ± {sd:.{d}f}" if n_s > 1 else f"{m:.{d}f}"
        bold = "**" if arm == "MorphoJEPA_locked" else ""
        lines.append(
            f"| {bold}`{arm}`{bold} | {n_s} | {bold}{_f('genewise_median')}{bold} | "
            f"{bold}{_f('genes_ge_07', 1)}{bold} | {bold}{_f('hmhvg_200')}{bold} | "
            f"{bold}{_f('eval_fixed200')}{bold} | {bold}{_f('all_genes')}{bold} | "
            f"{_f('panel_r')} | {_f('shuf_r')} | {bold}{_f('id_lift')}{bold} |"
        )
    lines.append("")

    payload = {
        "cohort": cohort,
        "locked_model_sha256": LOCKED_UNIFIED_MODEL_SHA256,
        "n_slides": len(slides),
        "n_genes": n_genes,
        "summary": agg_out,
        "per_seed": per_seed_out,
    }
    _atomic_write_json(out_dir / "results_prospective_stp.json", payload)
    (out_dir / "SUMMARY.md").write_text("\n".join(lines), encoding="utf-8")
    return payload


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Locked Prospective Multi-Organ STP-Bench Runner")
    parser.add_argument("--cohort", type=str, default="pilot")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--data-dir", type=Path, default=Path("/data/stp_data"))
    parser.add_argument("--meta-dir", type=Path, default=Path("/data/stp_meta"))
    parser.add_argument("--uni2h-dir", type=Path, default=Path("/data/uni2h"))
    parser.add_argument("--gene-set", type=str, default="hmhvg_1000")
    parser.add_argument("--jepa-seeds", type=str, default="0,1,2")
    parser.add_argument("--baselines", type=str, default="LinearProb,Path2Space,DeepSpot,TRIPLEX-UNI2h")
    parser.add_argument("--no-sup-ablation", action="store_true")
    parser.add_argument("--epochs", type=int, default=None)
    parser.add_argument("--d-model", type=int, default=None)
    parser.add_argument("--n-ensemble", type=int, default=None)
    parser.add_argument("--device", type=str, default="auto")
    parser.add_argument("--no-amp", action="store_true")
    parser.add_argument("--skip-extract", action="store_true")
    parser.add_argument("--patches-gcs", type=str, default=None)
    args = parser.parse_args(argv)

    assert_prospective_guards(args.cohort, verify_model_lock=True)
    seeds = [int(x) for x in args.jepa_seeds.split(",") if x.strip()]
    baselines = [x.strip() for x in args.baselines.split(",") if x.strip()]

    if args.cohort == "pilot":
        slides, rows, target_genes, hmhvg_idx = make_synthetic_stp_cohort()
        fixed_idx = hmhvg_idx
        epochs = args.epochs or 6
        d_model = args.d_model or 48
        n_ensemble = args.n_ensemble or 4
    else:
        ids_path = args.meta_dir / "ids.csv"
        with ids_path.open("r", encoding="utf-8-sig") as f:
            sample_ids = [r["sample_id"] for r in csv.DictReader(f)]
        if not args.skip_extract:
            dev = ("cuda" if torch.cuda.is_available() else "cpu") if args.device == "auto" else args.device
            extract_uni2h_features_for_cohort(
                sample_ids=sample_ids,
                patches_dir=args.data_dir / "patches",
                emb_dir=args.data_dir / "emb",
                uni2h_dir=args.uni2h_dir,
                device=dev,
                patches_gcs=args.patches_gcs,
                st_dir=args.data_dir / "st",
            )
        slides, rows, target_genes, hmhvg_idx, fixed_idx = load_prospective_stp_cohort(
            cohort=args.cohort, data_dir=args.data_dir, meta_dir=args.meta_dir, gene_set=args.gene_set
        )
        epochs = args.epochs or 30
        d_model = args.d_model or 512
        n_ensemble = args.n_ensemble or 8

    run_prospective_cohort(
        cohort=args.cohort,
        slides=slides,
        rows=rows,
        target_genes=target_genes,
        hmhvg_idx=hmhvg_idx,
        fixed_idx=fixed_idx,
        out_dir=args.out,
        baselines=baselines,
        jepa_seeds=seeds,
        include_sup_ablation=(not args.no_sup_ablation),
        epochs=epochs,
        d_model=d_model,
        n_ensemble=n_ensemble,
        device=args.device,
        use_amp=(not args.no_amp),
        verify_model_lock=True,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
