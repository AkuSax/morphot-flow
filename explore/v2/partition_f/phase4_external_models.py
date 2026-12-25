"""Offline Phase 4 external-model adapters for MoLF and STPath.

Implements production offline loaders matching:
  - molf_audit/vm_run_molf.py (LatentFlow_CFG, Euler 2 steps, guidance 2.0,
    explicit per-device torch.Generator seeding, embedded-VAE parity check)
  - stpath_audit/stpath_wrapper.py (STFM, exact (tissue, assay) token
    round-trip, ORF-case gene symbol normalization, query-chunked spatial
    attention, strict zero-context mode rna_context=None)

And integrates directly with:
  - phase4_predict.py (--adapters phase4_external_models, predict_molf,
    predict_stpath, convert_external_log1p, scale_centers, write_external_models)
  - phase4_eval.py (freeze path allowlist/blocklist and external_models.json)

No network downloads, VM calls, GCS access, or Partition F RNA access occur here.
"""
from __future__ import annotations

import hashlib
import importlib
import os
import re
import sys
from pathlib import Path
from typing import Any, Callable, Mapping, Sequence

import numpy as np
import torch
import yaml

import phase4_eval as ev
import phase4_extract_images as images
import phase4_predict as p4

# ---------------------------------------------------------------------------
# Protocol & model constants (verified against vm_run_molf.py & audit_config.py)
# ---------------------------------------------------------------------------

EMBEDDING_DIM = images.DIM  # 1536
MOLF_EXPECTED_GENE_DIM = 1386
MOLF_MAX_POS_PE = 21000
DEFAULT_ENV_CONFIG = "PHASE4_EXTERNAL_CONFIG"

MOLF_SPEC = ev.PROTOCOL["prediction"]["molf"]
STPATH_SPEC = ev.PROTOCOL["prediction"]["stpath"]

MOLF_CHECKPOINT_KEYS = ("molf_flow_0", "molf_flow_1", "molf_vae_0", "molf_vae_1")
STPATH_CHECKPOINT_KEYS = ("stpath",)
ALL_CHECKPOINT_KEYS = (*MOLF_CHECKPOINT_KEYS, *STPATH_CHECKPOINT_KEYS)
VOCAB_KEYS = ("molf_vocab", "stpath_vocab")
REQUIRED_REVISION_KEYS = (*ALL_CHECKPOINT_KEYS, *VOCAB_KEYS)
REQUIRED_CHECK_KEYS = (
    "token_roundtrip",
    "coordinates",
    "preprocessing",
    "log1p",
    "zero_rna_context",
)

# Exact 29-class order from susuhu/MoLF oncotree_code_list.txt (vm_run_molf.py)
MOLF_ONCOTREE_CODES: tuple[str, ...] = (
    "PAAD", "CESC", "ACYC", "GBM", "Diseased_Unspecified", "CSCC",
    "Treated_Unspecified", "IDC", "HGSOC", "READ", "SKCM", "LUNG",
    "EPM", "SOC", "LYMPH_IDC", "BLCA", "CCRCC", "Unknown", "LNET",
    "ILC", "Cancer_Unspecified", "Healthy", "ALL", "PRCC", "PRAD",
    "COADREAD", "COAD", "LUSC", "HCC",
)

# Exact STPath vocabularies from stpath_audit/audit_config.py (case-sensitive)
STPATH_ORGAN_VOC: frozenset[str] = frozenset({
    "Spinal cord", "Brain", "Breast", "Bowel", "Skin", "Heart", "Kidney",
    "Prostate", "Lung", "Liver", "Uterus", "Bone", "Muscle", "Eye",
    "Pancreas", "Mouth", "Ovary", "Glioma", "Glioblastoma", "Stomach",
    "Colon", "Others",
})
STPATH_TECH_VOC: frozenset[str] = frozenset({
    "Spatial Transcriptomics", "Visium", "Xenium", "Visium HD",
})

# Explicit ORF-case fixes matching stpath_audit/audit_config.py
ORF_CASE_FIXES: dict[str, str] = {
    "C11ORF96": "C11orf96",
    "C1ORF43": "C1orf43",
}
_ORF_RE = re.compile(r"(C(?:\d+|X|Y))ORF(\d+[A-Z0-9]*)")
_HEX64 = re.compile(r"[0-9a-f]{64}")

# Module-level lazy adapter state (for `phase4_predict.py --adapters phase4_external_models`)
_CONFIG: dict[str, Any] | None = None
_ADAPTERS: dict[str, Any] | None = None


def _require(ok: bool, message: str) -> None:
    if not ok:
        raise ValueError(message)


def _enforce_offline_env() -> None:
    """Prevent accidental Hub/network access during adapter loading or execution."""
    os.environ["HF_HUB_OFFLINE"] = "1"
    os.environ["TRANSFORMERS_OFFLINE"] = "1"
    os.environ["HF_DATASETS_OFFLINE"] = "1"
    for var in ("HF_TOKEN", "HUGGING_FACE_HUB_TOKEN"):
        os.environ.pop(var, None)


# ---------------------------------------------------------------------------
# Input / token / coordinate / digest validation helpers
# ---------------------------------------------------------------------------


def _verify_file_digest(
    file_path: str | Path,
    expected_sha256: str | None = None,
    *,
    label: str = "file",
) -> dict[str, Any]:
    """Require an independent digest for every artifact."""
    _require(ev._is_digest(expected_sha256), f"Missing or invalid expected SHA-256 for {label}")
    fp = images.check_plain(file_path)
    _require(fp.is_file(), f"Missing {label}: {fp}")
    actual = images.sha256(fp)
    _require(actual == expected_sha256, f"SHA-256 mismatch for {label}")
    return {
        "source_filename": fp.name,
        "sha256": actual,
        "size_bytes": int(os.lstat(fp).st_size),
    }


def _load_checkpoint(file, expected, device):
    """Hash and deserialize through the same guarded file descriptor."""
    with images.open_checked(file) as stream:
        before = os.fstat(stream.fileno())
        h = hashlib.sha256()
        for chunk in iter(lambda: stream.read(1 << 22), b""):
            h.update(chunk)
        _require(h.hexdigest() == expected, "Changed checkpoint before load")
        stream.seek(0)
        state = torch.load(stream, map_location=device, weights_only=True)
        after = os.fstat(stream.fileno())
        _require((before.st_size, before.st_mtime_ns) == (after.st_size, after.st_mtime_ns),
                 "Changed checkpoint during load")
    return state


def load_molf_vocabulary(vocab_path: str | Path) -> list[str]:
    """Load and validate MoLF gene YAML (Hallmark_n_HVG50_genes.yaml / molf_genes.yaml)."""
    raw = images.read_bytes(Path(vocab_path))
    data = yaml.safe_load(raw.decode("utf-8"))
    genes = data["genes"] if isinstance(data, dict) and "genes" in data else data
    _require(isinstance(genes, list) and len(genes) > 0, "Invalid MoLF gene YAML")
    _require(
        all(isinstance(g, str) and g for g in genes) and len(set(genes)) == len(genes),
        "MoLF vocabulary must contain unique non-empty strings",
    )
    return list(genes)


def normalize_gene_symbol_for_stpath(symbol: str, symbol2gene: Mapping[str, str]) -> str | None:
    """Map gene symbol to STPath's case-sensitive symbol2gene key with ORF-case fixes."""
    s = str(symbol).strip()
    if s in symbol2gene:
        return s
    up = s.upper()
    if up in ORF_CASE_FIXES and ORF_CASE_FIXES[up] in symbol2gene:
        return ORF_CASE_FIXES[up]
    m = _ORF_RE.fullmatch(up)
    if m:
        cand = f"{m.group(1)}orf{m.group(2)}"
        if cand in symbol2gene:
            return cand
    return None


def build_stpath_vocab_index(
    symbol2gene: Mapping[str, str],
    gene2id: Mapping[str, int],
    target_symbols: Sequence[str] | None = None,
) -> tuple[list[str], list[int], dict[str, Any]]:
    """Build unique (vocabulary, token_ids, audit) mapping for STPath outputs.

    When target_symbols is provided, mirrors stpath_wrapper.map_genes_exact so
    outputs can be sliced on GPU before transferring to CPU. Rejects Ensembl
    collisions and duplicate vocabulary entries.
    """
    vocab: list[str] = []
    token_ids: list[int] = []
    missing: list[str] = []
    seen_ensembl: set[str] = set()
    collisions = 0

    if target_symbols is not None:
        _require(len(target_symbols) > 0, "Empty target_symbols")
        for g in target_symbols:
            key = normalize_gene_symbol_for_stpath(g, symbol2gene)
            if key is None:
                missing.append(str(g))
                continue
            ens = symbol2gene[key]
            if ens not in gene2id:
                missing.append(str(g))
                continue
            if ens in seen_ensembl:
                collisions += 1
            seen_ensembl.add(ens)
            vocab.append(str(g))
            token_ids.append(int(gene2id[ens]))
        _require(collisions == 0, f"STPath Ensembl collision count: {collisions}")
    else:
        # Full canonical vocabulary: one deterministic symbol per Ensembl token ID.
        id_to_symbol: dict[int, str] = {}
        for sym in sorted(symbol2gene.keys()):
            ens = symbol2gene[sym]
            if ens not in gene2id:
                continue
            tid = int(gene2id[ens])
            if tid not in id_to_symbol:
                id_to_symbol[tid] = str(sym)
        for tid in sorted(id_to_symbol.keys()):
            vocab.append(id_to_symbol[tid])
            token_ids.append(tid)

    _require(len(vocab) > 0 and len(set(vocab)) == len(vocab), "Ambiguous or empty STPath vocabulary")
    _require(len(set(token_ids)) == len(token_ids), "Duplicate STPath token IDs")
    audit = {
        "n_mapped": len(vocab),
        "n_missing": len(missing),
        "missing_genes": missing,
        "n_ensembl_collisions": collisions,
    }
    return vocab, token_ids, audit


def validate_unit_keys(unit_keys: Any) -> np.ndarray:
    """Validate 1D unique non-empty string unit keys and return an owned copy."""
    arr = np.asarray(unit_keys)
    _require(
        arr.ndim == 1 and arr.dtype.kind in "US" and len(arr) > 0,
        "unit_keys must be a non-empty 1D string array",
    )
    keys = arr.copy()
    vals = keys.tolist()
    _require(all(isinstance(k, str) and k for k in vals), "unit_keys contains empty entry")
    _require(len(set(vals)) == len(vals), "unit_keys must be unique")
    return keys


def validate_embeddings(emb: Any, n_units: int, *, name: str = "embeddings") -> np.ndarray:
    """Validate [N, 1536] finite embeddings and return contiguous float32 copy."""
    arr = np.asarray(emb)
    _require(
        arr.ndim == 2 and arr.shape == (n_units, EMBEDDING_DIM),
        f"{name}: expected shape ({n_units}, {EMBEDDING_DIM}), got {arr.shape}",
    )
    _require(arr.dtype.kind == "f", f"{name}: expected floating dtype, got {arr.dtype}")
    out = np.ascontiguousarray(arr, dtype=np.float32)
    _require(np.isfinite(out).all(), f"{name}: contains non-finite values")
    return out


def validate_scaled_centers(
    centers_px: Any,
    n_units: int,
    *,
    tol: float = 1e-9,
) -> np.ndarray:
    """Validate pre-scaled [0, 100] coordinates without double-rescaling.

    NOTE on alignment with stpath_wrapper.rescale_coords_full_section:
      - phase4_predict.predict_stpath calls phase4_predict.scale_centers(centers)
        before invoking this adapter.
      - On non-degenerate sections (span > 0 on both axes),
        scale_centers(xy).astype(np.float32) matches
        stpath_wrapper.rescale_coords_full_section(xy, 100.0) identically.
      - Passing already-scaled coordinates straight through avoids double-scaling
        and catches callers that accidentally pass unscaled pixel coordinates.
    """
    arr = np.asarray(centers_px)
    _require(
        arr.ndim == 2 and arr.shape == (n_units, 2),
        f"centers_px: expected shape ({n_units}, 2), got {arr.shape}",
    )
    _require(arr.dtype.kind in "fiu", f"centers_px: expected numeric dtype, got {arr.dtype}")
    xy = np.ascontiguousarray(arr, dtype=np.float64)
    _require(np.isfinite(xy).all(), "centers_px: contains non-finite values")
    _require(
        float(xy.min()) >= -tol and float(xy.max()) <= 100.0 + tol,
        f"centers_px out of [0, 100] range (min={xy.min()}, max={xy.max()}); "
        "expected coordinates scaled by phase4_predict.scale_centers (no double-scaling)",
    )
    return np.clip(xy, 0.0, 100.0).astype(np.float32, copy=False)


def check_molf_oncotree(
    oncotree: Any,
    codes: Sequence[str] = MOLF_ONCOTREE_CODES,
) -> tuple[int, str]:
    """Validate MoLF oncotree token and confirm exact index round-trip."""
    _require(isinstance(oncotree, str) and oncotree in codes, f"Unknown MoLF oncotree token: {oncotree!r}")
    idx = list(codes).index(oncotree)
    _require(codes[idx] == oncotree, f"MoLF oncotree round-trip mismatch for {oncotree!r}")
    return idx, oncotree


def make_onco_onehot(
    code: str,
    device: str | torch.device = "cpu",
    codes: Sequence[str] = MOLF_ONCOTREE_CODES,
) -> torch.Tensor:
    """Exact (1, 1, len(codes)) one-hot conditioning tensor matching vm_run_molf.py."""
    idx, _ = check_molf_oncotree(code, codes)
    t = torch.zeros(1, 1, len(codes), dtype=torch.float32, device=device)
    t[0, 0, idx] = 1.0
    return t


def _verify_id_tokenizer_roundtrip(tok: Any, value: str, allowed: frozenset[str], label: str) -> int:
    _require(isinstance(value, str) and value in allowed, f"Unsupported STPath {label}: {value!r}")
    tid = tok.encode(value, align_first=True)
    _require(isinstance(tid, (int, np.integer)) and not isinstance(tid, bool), f"Bad {label} token id: {tid!r}")
    tid_int = int(tid)
    if hasattr(tok, "voc"):
        voc = tok.voc
        _require(0 <= tid_int < len(voc), f"STPath {label} token id out of range: {tid_int}")
        decoded = voc[tid_int]
        _require(
            decoded == value,
            f"STPath {label} round-trip mismatch: {value!r} -> id={tid_int} -> {decoded!r}",
        )
    elif hasattr(tok, "decode"):
        try:
            decoded = tok.decode(tid_int)
        except (KeyError, IndexError) as error:
            raise ValueError(f"Invalid {label} token ID") from error
        _require(
            decoded == value,
            f"STPath {label} round-trip mismatch: {value!r} -> id={tid_int} -> {decoded!r}",
        )
    else:
        raise ValueError(f"Missing reverse lookup for {label}")
    _require(tid_int >= 0, "Invalid token ID")
    return tid_int


def check_stpath_tokens(tokenizer: Any, tissue: Any, assay: Any) -> tuple[int, int]:
    """Validate and round-trip STPath (organ/tissue, tech/assay) tokens.

    Catches silent case bugs (e.g. 'Ovary' -> 'Others') identically to stpath_wrapper.py.
    """
    org_id = _verify_id_tokenizer_roundtrip(tokenizer.organ_tokenizer, tissue, STPATH_ORGAN_VOC, "tissue/organ")
    tech_id = _verify_id_tokenizer_roundtrip(tokenizer.tech_tokenizer, assay, STPATH_TECH_VOC, "assay/tech")
    _require(org_id == {"Brain": 4, "Others": 24}.get(tissue, org_id)
             and tech_id == {"Visium": 2, "Visium HD": 4}.get(assay, tech_id), "Wrong STPath token IDs")
    return org_id, tech_id


# ---------------------------------------------------------------------------
# Production offline loaders (matching vm_run_molf.py and stpath_wrapper.py)
# ---------------------------------------------------------------------------


def _inspect_molf_state(fstate: Mapping[str, torch.Tensor], vstate: Mapping[str, torch.Tensor]) -> dict[str, Any]:
    """Infer MoLF architecture dimensions and verify embedded VAE matches standalone VAE."""
    prefix = "gene_autoencoder."
    embedded = {k[len(prefix):]: v for k, v in fstate.items() if k.startswith(prefix)}
    _require(embedded.keys() == vstate.keys(), "Standalone VAE key set mismatch")
    for k, v in vstate.items():
        other = embedded[k]
        _require(v.shape == other.shape and v.dtype == other.dtype and torch.equal(
            v.contiguous().reshape(-1).view(torch.uint8),
            other.contiguous().reshape(-1).view(torch.uint8)), f"Embedded VAE differs from standalone VAE: {k}")
    _require("gene_input_proj.weight" in embedded and embedded["gene_input_proj.weight"].ndim == 2
             and "latent_norm.weight" in embedded and embedded["latent_norm.weight"].ndim == 1,
             "Missing or invalid VAE projections")
    gene_dim = int(fstate["gene_autoencoder.gene_input_proj.weight"].shape[1])
    vae_model_dim = int(fstate["gene_autoencoder.gene_input_proj.weight"].shape[0])
    vae_latent_dim = int(fstate["gene_autoencoder.latent_norm.weight"].shape[0])
    indices = {k.split(".")[3] for k in fstate if k.startswith("gene_autoencoder.transformer_encoder.layers.")}
    vae_layers = len(indices)
    _require(vae_layers and indices == set(map(str, range(vae_layers))), "Noncontiguous VAE layers")
    _require(gene_dim == MOLF_EXPECTED_GENE_DIM and vae_model_dim > 0 and vae_latent_dim > 0
             and embedded["latent_norm.weight"].shape == (vae_latent_dim,), "Invalid VAE dimensions")
    for key in ("gene_output_proj.weight", "decoder_output_proj.weight"):
        if key in embedded:
            _require(embedded[key].shape[0] == gene_dim, "Invalid VAE output dimension")
    capacity = int(fstate["spatial_pos_encoder.pe"].shape[0]) if "spatial_pos_encoder.pe" in fstate else MOLF_MAX_POS_PE
    _require(capacity > 0, "Invalid positional capacity")
    use_spatial = any(k.startswith("spatial_transformer.") for k in fstate)
    spatial_layers = len({k.split(".")[2] for k in fstate if k.startswith("spatial_transformer.layers.")})
    img_emb_dim = int(fstate["unconditional_embedding"].shape[-1])
    onco_dim = int(fstate["onco_embedder.weight"].shape[1]) if "onco_embedder.weight" in fstate else 0
    use_moe = any(k.startswith("velocity_predictor.experts.") for k in fstate)
    num_experts = len({k.split(".")[2] for k in fstate if k.startswith("velocity_predictor.experts.")}) if use_moe else 0
    expert_dim = int(fstate["velocity_predictor.experts.0.input_proj.weight"].shape[0]) if use_moe else 0
    expert_layers = (
        len({k.split(".")[5] for k in fstate if k.startswith("velocity_predictor.experts.0.transformer.layers.")})
        if use_moe
        else 0
    )

    return {
        "gene_dim": gene_dim,
        "vae_model_dim": vae_model_dim,
        "vae_latent_dim": vae_latent_dim,
        "vae_layers": vae_layers,
        "use_spatial": use_spatial,
        "spatial_layers": spatial_layers,
        "img_emb_dim": img_emb_dim,
        "onco_dim": onco_dim,
        "use_moe": use_moe,
        "num_experts": num_experts,
        "expert_dim": expert_dim,
        "expert_layers": expert_layers,
        "vae_vs_flow_max_abs_diff": 0.0,
        "pos_pe_max_len": capacity,
    }


def _repo_module(repo, name):
    root = images.check_plain(repo, directory=True)
    sys.path.insert(0, str(root))
    try:
        module = importlib.import_module(name)
        for key, obj in tuple(sys.modules.items()):
            if key.split(".")[0] == name.split(".")[0] and getattr(obj, "__file__", None):
                _require(root in images.check_plain(obj.__file__).parents, f"Wrong module origin: {key}")
        _require(getattr(module, "__file__", None), f"Unknown module origin: {name}")
        return module
    finally:
        sys.path.pop(0)


def load_molf_split_bundle(
    flow_ckpt_path: str | Path,
    vae_ckpt_path: str | Path,
    molf_repo_path: str | Path,
    device: str | torch.device = "cuda",
    *,
    expected_flow_sha256: str | None = None,
    expected_vae_sha256: str | None = None,
) -> tuple[Any, dict[str, Any]]:
    """Offline loader for one MoLF (flow, VAE) split pair matching vm_run_molf.py."""
    _enforce_offline_env()
    flow_meta = _verify_file_digest(flow_ckpt_path, expected_flow_sha256, label="MoLF flow checkpoint")
    vae_meta = _verify_file_digest(vae_ckpt_path, expected_vae_sha256, label="MoLF VAE checkpoint")

    LatentFlow_CFG = _repo_module(molf_repo_path, "models.flow_matching").LatentFlow_CFG
    from flow_matching.path import AffineProbPath
    from flow_matching.path.scheduler import CondOTScheduler

    fc = _load_checkpoint(flow_ckpt_path, expected_flow_sha256, "cpu")
    vc = _load_checkpoint(vae_ckpt_path, expected_vae_sha256, "cpu")
    fstate = fc["model_state"] if isinstance(fc, dict) and "model_state" in fc else fc
    vstate = vc["model_state"] if isinstance(vc, dict) and "model_state" in vc else vc
    info = _inspect_molf_state(fstate, vstate)
    _require(info["img_emb_dim"] == EMBEDDING_DIM, f"Unexpected MoLF img_emb_dim: {info['img_emb_dim']}")
    _require(info["onco_dim"] == len(MOLF_ONCOTREE_CODES), f"Unexpected MoLF onco_dim: {info['onco_dim']}")

    cfg = {
        "model": "molf",
        "PFM_name": "univ2",
        "hidden_dim": 256,
        "dropout_rate": 0.1,
        "cross_attn_heads": 4,
        "gene_vae_pretrained_path": "",
        "loss_config": {
            "flow_loss_weight": 1.0,
            "gene_loss_weight": 1.0,
            "kl_loss_weight": 1e-6,
            "load_balancing_loss_weight": 1.0,
        },
        "gene_autoencoder": {
            "n_heads": 4,
            "n_layers": info["vae_layers"],
            "model_dim": info["vae_model_dim"],
            "latent_dim": info["vae_latent_dim"],
        },
        "spatial_encoding": {
            "use_spatial_encoding": info["use_spatial"],
            "spatial_transformer_heads": 12,
            "spatial_transformer_layers": info["spatial_layers"],
        },
        "onco_onehot_dim": info["onco_dim"],
        "mixture_of_expert": {
            "use_moe": info["use_moe"],
            "num_experts": info["num_experts"],
            "expert_dim": info["expert_dim"],
            "expert_heads": 4,
            "expert_layers": info["expert_layers"],
            "gating_hidden_dim": 128,
            "moe_dropout": 0.1,
            "top_k": 2,
        },
        "velocity_head": {"model_dim": 256, "n_head": 4},
        "CFG_params": {"CFG_dropout": 0.1},
    }
    model = LatentFlow_CFG(
        config=cfg,
        gene_dim=info["gene_dim"],
        time_dim=1,
        img_emb_dim=info["img_emb_dim"],
        flow_path=AffineProbPath(scheduler=CondOTScheduler()),
    )
    missing, unexpected = model.load_state_dict(fstate, strict=True)
    _require(not missing and not unexpected, f"MoLF state_dict mismatch: missing={missing}, unexpected={unexpected}")
    _require(model.gene_latent_dim == info["vae_latent_dim"], "MoLF latent dimension")
    model.to(device).eval()
    info.update(flow_file=flow_meta, vae_file=vae_meta)
    return model, info


def _install_stpath_chunked_attention(query_chunk: int, attention_cls=None) -> None:
    """Install exact query-chunked SpatialTransformer Attention matching stpath_wrapper.py."""
    if attention_cls is None:
        from stpath.model.encoder.spatial_transformer import Attention
    else:
        Attention = attention_cls

    def chunked_forward(self, x, coords, pad_mask=None):
        B, N, C = x.shape
        if N <= query_chunk:
            return Attention._orig_forward(self, x, coords, pad_mask)
        q, k, v = self.layernorm_qkv(x).chunk(3, dim=-1)
        q, k, v = map(lambda t: t.reshape(B, N, self.n_heads, -1).transpose(1, 2), (q, k, v))
        q = q * self.scale
        k_t = k.transpose(-2, -1)
        out = torch.empty((B, self.n_heads, N, self.d_head), dtype=v.dtype, device=v.device)
        for s in range(0, N, query_chunk):
            e = min(s + query_chunk, N)
            M = e - s
            qc = q[:, :, s:e, :]
            attn = qc @ k_t
            radial = coords[:, s:e, :].unsqueeze(2) - coords.unsqueeze(1)
            radial_norm = radial.norm(dim=-1).reshape(B * M, N, 1)
            radial_flat = radial.flatten(0, 1)
            if pad_mask is not None:
                pm_chunk = pad_mask[:, s:e, :]
                nbr_mask = ~pm_chunk.flatten(0, 1)
            else:
                pm_chunk = None
                nbr_mask = None
            frame_feats, _, _ = self.create_frame(radial_flat, nbr_mask)
            frame_feats = frame_feats.view(B * M, self.n_frames, N, -1)
            rn = radial_norm.unsqueeze(1).expand(B * M, self.n_frames, N, -1)
            spatial_bias = self.edge_bias(torch.cat([frame_feats, rn], dim=-1)).mean(dim=1)
            spatial_bias = spatial_bias.reshape(B, M, N, self.n_heads).permute(0, 3, 1, 2)
            attn = attn + spatial_bias
            if pm_chunk is not None:
                attn = attn.masked_fill(pm_chunk.unsqueeze(1), -1e9)
            attn = attn.softmax(dim=-1)
            attn = self.attn_dropout(attn)
            out[:, :, s:e, :] = attn @ v
        out = out.transpose(1, 2).reshape(B, N, C)
        return self.W_output(out)

    if not hasattr(Attention, "_orig_forward"):
        Attention._orig_forward = Attention.forward
    Attention.forward = chunked_forward


def load_stpath_bundle(
    stpath_repo_path: str | Path,
    ckpt_path: str | Path,
    device: str | torch.device = "cuda",
    *,
    vocab_path: str | Path | None = None,
    expected_ckpt_sha256: str | None = None,
    expected_vocab_sha256: str | None = None,
    target_symbols: Sequence[str] | None = None,
) -> tuple[Any, Any, torch.Tensor, list[str], list[int], dict[str, Any]]:
    """Offline loader for STPath matching stpath_wrapper.py."""
    _enforce_offline_env()
    repo = images.check_plain(stpath_repo_path, directory=True)
    gene_voc_path = Path(vocab_path) if vocab_path is not None else repo / "utils_data" / "symbol2ensembl.json"
    ckpt_meta = _verify_file_digest(ckpt_path, expected_ckpt_sha256, label="STPath checkpoint")
    vocab_meta = _verify_file_digest(gene_voc_path, expected_vocab_sha256, label="STPath vocabulary")

    _require(target_symbols is not None and len(target_symbols), "Require ordered target_symbols")
    STFM = _repo_module(repo, "stpath.model.model").STFM
    from stpath.model.nn_utils.config import ModelConfig
    from stpath.tokenization import (
        AnnotationTokenizer,
        GeneExpTokenizer,
        IDTokenizer,
        ImageTokenizer,
        TokenizerTools,
    )

    dev = torch.device(device)
    tokenizer = TokenizerTools(
        ge_tokenizer=GeneExpTokenizer(str(gene_voc_path)),
        image_tokenizer=ImageTokenizer(feature_dim=EMBEDDING_DIM),
        tech_tokenizer=IDTokenizer(id_type="tech"),
        specie_tokenizer=IDTokenizer(id_type="specie"),
        organ_tokenizer=IDTokenizer(id_type="organ"),
        cancer_anno_tokenizer=AnnotationTokenizer(id_type="disease"),
        domain_anno_tokenizer=AnnotationTokenizer(id_type="domain"),
    )
    cfg = ModelConfig.get_default_config()
    cfg.feature_dim = EMBEDDING_DIM
    cfg.activation = "gelu"
    cfg.n_genes = tokenizer.ge_tokenizer.n_tokens
    cfg.n_tech = tokenizer.tech_tokenizer.n_tokens
    cfg.n_species = tokenizer.specie_tokenizer.n_tokens
    cfg.n_organs = tokenizer.organ_tokenizer.n_tokens
    cfg.backbone = "spatial_transformer"

    model = STFM(cfg).to(dev)
    state = _load_checkpoint(ckpt_path, expected_ckpt_sha256, dev)
    model.load_state_dict(state)
    model.eval()
    mask_token = tokenizer.ge_tokenizer.mask_token.float().to(dev)
    vocab, token_ids, vocab_audit = build_stpath_vocab_index(
        tokenizer.ge_tokenizer.symbol2gene,
        tokenizer.ge_tokenizer.gene2id,
        target_symbols=target_symbols,
    )
    _require(vocab == list(target_symbols), "STPath target coverage")
    info = {"ckpt_file": ckpt_meta, "vocab_file": vocab_meta, "vocab_audit": vocab_audit}
    return model, tokenizer, mask_token, vocab, token_ids, info


# ---------------------------------------------------------------------------
# Offline adapters
# ---------------------------------------------------------------------------


class MoLFAdapter:
    """Strict offline MoLF adapter implementing phase4_predict.predict_molf contract.

    Signature:
        adapter(unit_keys=..., uni2h=..., split=..., seed=..., solver=...,
                steps=..., guidance=..., oncotree=...)
    Returns:
        {"log1p": np.ndarray[float32, (N, V)], "vocabulary": list[str], "unit_keys": np.ndarray}

    NOTE on solver casing:
      phase4_protocol.json stores `"solver": "Euler"`, while vm_run_molf.py passes
      `"method": "euler"` into ODESolver. This adapter accepts exactly `{"Euler", "euler"}`
      and normalizes to `"euler"` when calling model.sample.
    """

    def __init__(
        self,
        *,
        vocabulary: Sequence[str],
        split_models: Mapping[int, Any] | None = None,
        split_loader: Callable[[int], tuple[Any, dict[str, Any]]] | None = None,
        oncotree_codes: Sequence[str] = MOLF_ONCOTREE_CODES,
        device: str | torch.device = "cpu",
        max_batch_size: int = MOLF_MAX_POS_PE,
        keep_loaded: bool = True,
        dtype: Any = np.float32,
    ) -> None:
        _require(
            (split_models is not None) != (split_loader is not None),
            "Provide exactly one of split_models or split_loader",
        )
        _require(isinstance(max_batch_size, int) and max_batch_size >= 1, "Invalid max_batch_size")
        vocab = list(vocabulary)
        _require(
            len(vocab) > 0 and all(isinstance(g, str) and g for g in vocab) and len(set(vocab)) == len(vocab),
            "MoLF vocabulary must contain unique non-empty strings",
        )
        self.vocabulary = vocab
        self.oncotree_codes = tuple(oncotree_codes)
        self.device = torch.device(device)
        self.max_batch_size = int(max_batch_size)
        self.keep_loaded = bool(keep_loaded)
        self.dtype = np.dtype(dtype)
        self._split_models: dict[int, Any] = {int(k): v for k, v in split_models.items()} if split_models else {}
        self._split_loader = split_loader
        self._split_info: dict[int, dict[str, Any]] = {}

    def _get_model(self, split: int) -> Any:
        if split in self._split_models:
            return self._split_models[split]
        _require(self._split_loader is not None, f"MoLF split {split} not available")
        model, info = self._split_loader(split)
        if self.keep_loaded:
            self._split_models[split] = model
        self._split_info[split] = info
        return model

    def _run_grid(
        self,
        model: Any,
        emb_grid: np.ndarray,
        onco_t: torch.Tensor,
        seed: int,
        solver_method: str,
        steps: int,
        guidance: float,
    ) -> np.ndarray:
        emb_t = torch.from_numpy(emb_grid).unsqueeze(0).to(self.device)  # (1, M, 1536)
        B, M, _ = emb_t.shape
        latent_dim = int(getattr(model, "gene_latent_dim", 128))
        g = torch.Generator(device=self.device)
        g.manual_seed(int(seed))
        x_init = torch.randn((B, M, latent_dim), generator=g, device=self.device, dtype=torch.float32)
        solver_config = {"method": solver_method, "num_steps": int(steps)}
        result = model.sample(
            emb=emb_t,
            onco_onehot=onco_t,
            mask=None,
            solver_config=solver_config,
            guidance_scale=float(guidance),
            x_init_override=x_init,
        )
        pred = result[0] if isinstance(result, tuple) else result
        _require(isinstance(pred, torch.Tensor), "MoLF model.sample must return a Tensor or (Tensor, ...)")
        arr = pred.squeeze(0).detach().to(dtype=torch.float32, device="cpu").numpy()
        _require(
            arr.shape == (M, len(self.vocabulary)),
            f"MoLF grid output shape {arr.shape} != ({M}, {len(self.vocabulary)})",
        )
        return arr

    @torch.inference_mode()
    def __call__(
        self,
        *,
        unit_keys: Any,
        uni2h: Any,
        split: int,
        seed: int,
        solver: str,
        steps: int,
        guidance: float,
        oncotree: str,
    ) -> dict[str, Any]:
        # Strict protocol guards matching phase4_protocol.json & vm_run_molf.py
        _require(
            isinstance(split, (int, np.integer)) and not isinstance(split, bool) and int(split) in MOLF_SPEC["splits"],
            f"Invalid MoLF split: {split!r} (expected one of {MOLF_SPEC['splits']})",
        )
        _require(
            isinstance(seed, (int, np.integer)) and not isinstance(seed, bool),
            f"Invalid MoLF seed: {seed!r}",
        )
        _require(
            isinstance(solver, str) and solver in ("Euler", "euler"),
            f"Invalid MoLF solver: {solver!r} (expected 'Euler' or 'euler')",
        )
        _require(
            isinstance(steps, (int, np.integer))
            and not isinstance(steps, bool)
            and int(steps) == int(MOLF_SPEC["steps"]),
            f"Invalid MoLF steps: {steps!r} (expected {MOLF_SPEC['steps']})",
        )
        _require(
            isinstance(guidance, (int, float, np.integer, np.floating))
            and not isinstance(guidance, bool)
            and np.isfinite(float(guidance))
            and float(guidance) == float(MOLF_SPEC["guidance"]),
            f"Invalid MoLF guidance: {guidance!r} (expected {MOLF_SPEC['guidance']})",
        )
        check_molf_oncotree(oncotree, self.oncotree_codes)

        keys = validate_unit_keys(unit_keys)
        emb = validate_embeddings(uni2h, len(keys), name="uni2h")
        model = self._get_model(int(split))
        onco_t = make_onco_onehot(oncotree, device=self.device, codes=self.oncotree_codes)
        solver_method = "euler"

        n = len(keys)
        capacity = self._split_info.get(split, {}).get("pos_pe_max_len", getattr(model, "pos_pe_max_len", None))
        limit = MOLF_MAX_POS_PE if capacity is None else capacity
        _require(n <= min(limit, self.max_batch_size), "MoLF grid exceeds positional capacity or batch limit")
        out = self._run_grid(model, emb, onco_t, int(seed), solver_method, int(steps),
                             float(guidance)).astype(self.dtype, copy=False)
        _require(
            out.shape == (n, len(self.vocabulary)) and np.isfinite(out).all(),
            "MoLF output must be finite [N, V]",
        )
        return {
            "log1p": out,
            "vocabulary": list(self.vocabulary),
            "unit_keys": keys.copy(),
        }


class STPathAdapter:
    """Strict offline zero-context STPath adapter implementing phase4_predict.predict_stpath.

    Signature:
        adapter(unit_keys=..., gigapath=..., centers_px=..., tissue=...,
                assay=..., rna_context=None)
    Returns:
        {"log1p": np.ndarray[float32, (N, V)], "vocabulary": list[str], "unit_keys": np.ndarray}
    """

    def __init__(
        self,
        *,
        model: Any,
        tokenizer: Any,
        vocabulary: Sequence[str],
        token_ids: Sequence[int] | None = None,
        mask_token: torch.Tensor | None = None,
        device: str | torch.device = "cpu",
        chunk_installer: Callable[[int], None] | None = None,
        max_batch_size: int | None = None,
        dtype: Any = np.float32,
        coord_tol: float = 1e-9,
    ) -> None:
        vocab = list(vocabulary)
        _require(
            len(vocab) > 0 and all(isinstance(g, str) and g for g in vocab) and len(set(vocab)) == len(vocab),
            "STPath vocabulary must contain unique non-empty strings",
        )
        if token_ids is None:
            tids = list(range(2, 2 + len(vocab)))
        else:
            tids = [int(t) for t in token_ids]
            _require(len(tids) == len(vocab) and len(set(tids)) == len(tids), "STPath token_ids mismatch")
            _require(all(t >= 0 for t in tids), "Negative STPath token_id")

        if mask_token is None:
            _require(
                hasattr(tokenizer, "ge_tokenizer") and hasattr(tokenizer.ge_tokenizer, "mask_token"),
                "Provide mask_token or tokenizer.ge_tokenizer.mask_token",
            )
            mask_token = tokenizer.ge_tokenizer.mask_token

        _require(
            max_batch_size is None or (isinstance(max_batch_size, int) and max_batch_size >= 1),
            "Invalid max_batch_size",
        )
        self.model = model
        self.tokenizer = tokenizer
        self.vocabulary = vocab
        self.token_ids = tids
        self.device = torch.device(device)
        self.mask_token = torch.as_tensor(mask_token, dtype=torch.float32, device=self.device)
        reference = tokenizer.ge_tokenizer.mask_token
        _require(self.mask_token.ndim == 1 and self.mask_token.isfinite().all()
                 and torch.equal(self.mask_token, reference.to(self.mask_token))
                 and max(tids) < len(self.mask_token), "Invalid STPath mask token")
        expected_mask = torch.zeros_like(self.mask_token)
        expected_mask[1] = 1
        _require(tokenizer.ge_tokenizer.mask_token_id == 1 and torch.equal(self.mask_token, expected_mask)
                 and min(tids) >= 2, "Wrong STPath mask or gene token ID")
        self.mask_token = self.mask_token.clone()
        self.chunk_installer = chunk_installer
        self.max_batch_size = max_batch_size
        self.dtype = np.dtype(dtype)
        self.coord_tol = float(coord_tol)

    @torch.inference_mode()
    def __call__(
        self,
        *,
        unit_keys: Any,
        gigapath: Any,
        centers_px: Any,
        tissue: str,
        assay: str,
        rna_context: Any = None,
    ) -> dict[str, Any]:
        # Hard zero-context guard BEFORE any other work
        if rna_context is not None:
            raise ValueError("STPath adapter strictly requires rna_context=None (zero-context mode)")

        keys = validate_unit_keys(unit_keys)
        n = len(keys)
        feats = validate_embeddings(gigapath, n, name="gigapath")
        coords = validate_scaled_centers(centers_px, n, tol=self.coord_tol)
        org_id, tech_id = check_stpath_tokens(self.tokenizer, tissue, assay)

        tid_t = torch.tensor(self.token_ids, dtype=torch.long, device=self.device)
        _require(self.max_batch_size is None or n <= self.max_batch_size, "STPath requires full grid")
        _require((coords.min(0) == 0).all() and (coords.max(0) == 100).all(), "STPath grid endpoints")
        _require(torch.equal(self.mask_token, self.tokenizer.ge_tokenizer.mask_token.to(self.mask_token)),
                 "Changed mask token")
        m = n
        if self.chunk_installer is not None:
            dyn_chunk = 256 if m <= 6000 else (128 if m <= 12000 else 64)
            self.chunk_installer(dyn_chunk)
        img_t = torch.from_numpy(feats).to(self.device)
        coord_t = torch.from_numpy(coords).to(self.device)
        ge_t = self.mask_token.unsqueeze(0).expand(m, -1)
        tech_t = torch.full((m,), tech_id, dtype=torch.long, device=self.device)
        org_t = torch.full((m,), org_id, dtype=torch.long, device=self.device)
        bidx = torch.zeros(m, dtype=torch.long, device=self.device)
        pred_all = self.model.prediction_head(
            img_tokens=img_t,
            coords=coord_t,
            ge_tokens=ge_t,
            batch_idx=bidx,
            tech_tokens=tech_t,
            organ_tokens=org_t,
        )
        _require(isinstance(pred_all, torch.Tensor) and pred_all.ndim == 2, "Invalid STPath output tensor")
        _require(pred_all.shape[0] == m, f"STPath output rows {pred_all.shape[0]} != {m}")
        _require(pred_all.shape[1] > max(self.token_ids), "STPath output width smaller than token_ids")
        out = pred_all[:, tid_t].detach().float().cpu().numpy().astype(self.dtype, copy=False)
        _require(
            out.shape == (n, len(self.vocabulary)) and np.isfinite(out).all(),
            "STPath output must be finite [N, V]",
        )
        return {
            "log1p": out,
            "vocabulary": list(self.vocabulary),
            "unit_keys": keys.copy(),
        }


# ---------------------------------------------------------------------------
# Factory functions & module-level lazy adapter entrypoints
# ---------------------------------------------------------------------------


def make_molf_adapter(
    config: Mapping[str, Any],
    *,
    device: str | torch.device | None = None,
    split_loader: Callable[[int], tuple[Any, dict[str, Any]]] | None = None,
) -> MoLFAdapter:
    """Build a production MoLFAdapter from a verified offline config dict."""
    _enforce_offline_env()
    dev = config.get("device", "cuda") if device is None else device
    expected = _pins(config.get("expected_sha256"))
    vocab_path = config["vocab_path"]
    adapter_vocab = _verify_file_digest(vocab_path, expected.get("molf_vocab"), label="molf_vocab")
    vocab = load_molf_vocabulary(vocab_path)

    _require(len(vocab) == MOLF_EXPECTED_GENE_DIM, "MoLF vocabulary width")
    if split_loader is None:
        repo_path = config["repo_path"]
        flow_paths = {0: config["flow_0"], 1: config["flow_1"]}
        vae_paths = {0: config["vae_0"], 1: config["vae_1"]}

        def split_loader(split: int) -> tuple[Any, dict[str, Any]]:
            return load_molf_split_bundle(
                flow_paths[split],
                vae_paths[split],
                repo_path,
                device=dev,
                expected_flow_sha256=expected.get(f"molf_flow_{split}"),
                expected_vae_sha256=expected.get(f"molf_vae_{split}"),
            )

    adapter = MoLFAdapter(
        vocabulary=vocab,
        split_loader=split_loader,
        device=dev,
        max_batch_size=int(config.get("max_batch_size", MOLF_MAX_POS_PE)),
        keep_loaded=bool(config.get("keep_loaded", True)),
    )
    adapter.vocab_info = adapter_vocab
    return adapter


def make_stpath_adapter(
    config: Mapping[str, Any],
    *,
    device: str | torch.device | None = None,
    bundle_loader: Callable[..., tuple[Any, Any, torch.Tensor, list[str], list[int], dict[str, Any]]] | None = None,
) -> STPathAdapter:
    """Build a production STPathAdapter from a verified offline config dict."""
    _enforce_offline_env()
    dev = config.get("device", "cuda") if device is None else device
    expected = _pins(config.get("expected_sha256"))
    _require(config.get("target_symbols"), "Require ordered target_symbols")
    loader = load_stpath_bundle if bundle_loader is None else bundle_loader
    model, tokenizer, mask_token, vocab, token_ids, info = loader(
        config["repo_path"],
        config["ckpt_path"],
        device=dev,
        vocab_path=config.get("vocab_path"),
        expected_ckpt_sha256=expected.get("stpath"),
        expected_vocab_sha256=expected.get("stpath_vocab"),
        target_symbols=config.get("target_symbols"),
    )
    installer = _install_stpath_chunked_attention if bundle_loader is None else None
    adapter = STPathAdapter(
        model=model,
        tokenizer=tokenizer,
        vocabulary=vocab,
        token_ids=token_ids,
        mask_token=mask_token,
        device=dev,
        chunk_installer=installer,
        max_batch_size=config.get("max_batch_size"),
    )
    adapter.bundle_info = info
    return adapter


def configure(config_or_path: Mapping[str, Any] | str | Path) -> None:
    """Configure lazy module-level `molf` / `stpath` adapters from a JSON path or dict."""
    global _CONFIG, _ADAPTERS
    _enforce_offline_env()
    if isinstance(config_or_path, (str, Path)):
        cfg = ev._object(images.read_bytes(Path(config_or_path)), str(config_or_path))
    else:
        cfg = dict(config_or_path)
    _require("molf" in cfg and "stpath" in cfg, "External config must define 'molf' and 'stpath' sections")
    _CONFIG = cfg
    _ADAPTERS = None


def configure_adapters(molf_adapter: Callable[..., dict[str, Any]], stpath_adapter: Callable[..., dict[str, Any]]) -> None:
    """Directly register prebuilt adapters for module-level `molf` and `stpath`."""
    global _ADAPTERS
    _enforce_offline_env()
    _ADAPTERS = {"molf": molf_adapter, "stpath": stpath_adapter}


def reset_configuration() -> None:
    """Clear module-level adapter configuration."""
    global _CONFIG, _ADAPTERS
    _CONFIG = None
    _ADAPTERS = None


def _artifacts(config):
    m, s = config["molf"], config["stpath"]
    return {**{k: m[k.removeprefix("molf_")] for k in MOLF_CHECKPOINT_KEYS},
            "stpath": s["ckpt_path"], "molf_vocab": m["vocab_path"], "stpath_vocab": s["vocab_path"]}


def _pins(expected):
    _require(isinstance(expected, dict) and set(expected) == set(REQUIRED_REVISION_KEYS)
             and all(ev._is_digest(v) for v in expected.values()) and len(set(expected.values())) == 7, "Require all seven SHA-256 pins")
    _require(not set(expected.values()).intersection(p4.opaque_digests()), "Opaque external digest")
    return expected


def _validate_paths(files, roots):
    for file in files.values():
        images.assert_unsealed(file)
        fp = images.check_plain(file)
        p4.separate_roots(*roots, fp.parent)


def _verify_sources(config, roots):
    """Check all pins and both code trees before importing or deserializing either model."""
    _require(not any(config[k].get("synthetic") for k in ("molf", "stpath"))
             and not config.get("synthetic"), "Synthetic configuration")
    expected = _pins(config.get("expected_sha256"))
    _require(ev._is_digest(config.get("unit_evidence_sha256"))
             and p4.digest(config.get("unit_evidence")) == config["unit_evidence_sha256"],
             "Missing or changed unit evidence")
    files = _artifacts(config)
    _validate_paths(files, roots)
    repos = {k: images.check_plain(config[k]["repo_path"], directory=True) for k in ("molf", "stpath")}
    p4.separate_roots(*roots, *repos.values())
    code = {}
    for key, repo in repos.items():
        revision = config[key].get("revision")
        _require(isinstance(revision, str) and re.fullmatch("[a-f0-9]{40,64}", revision), "Repository revision")
        entries = {f.relative_to(repo).as_posix(): images.sha256(f) for f in sorted(repo.rglob("*.py"))}
        _require(entries and p4.digest(entries) == config[key].get("code_sha256"), "Repository code digest")
        code[key] = dict(revision=revision, code_sha256=p4.digest(entries))
    for k, file in files.items():
        _verify_file_digest(file, expected[k], label=k)
    return code


def _get_adapters(*, roots=()) -> dict[str, Any]:
    global _ADAPTERS
    if _ADAPTERS is not None:
        return _ADAPTERS
    if _CONFIG is None:
        env_path = os.environ.get(DEFAULT_ENV_CONFIG)
        if not env_path:
            raise RuntimeError(
                f"External adapters are not configured. Call configure(...) or set {DEFAULT_ENV_CONFIG} "
                "to a verified local JSON manifest path. Refusing to download models from the network."
            )
        configure(env_path)
    assert _CONFIG is not None
    code = _verify_sources(_CONFIG, (*roots, p4.HERE))
    dev = _CONFIG.get("device", "cuda")
    pins = _CONFIG["expected_sha256"]
    m = make_molf_adapter(dict(_CONFIG["molf"], expected_sha256=pins), device=dev)
    s = make_stpath_adapter(dict(_CONFIG["stpath"], expected_sha256=pins), device=dev)
    for split in MOLF_SPEC["splits"]:
        m._get_model(split)
    m.source_config = s.source_config = _CONFIG
    m.source_code = s.source_code = code
    _ADAPTERS = {"molf": m, "stpath": s}
    return _ADAPTERS


def molf(
    *,
    unit_keys: Any,
    uni2h: Any,
    split: int,
    seed: int,
    solver: str,
    steps: int,
    guidance: float,
    oncotree: str,
) -> dict[str, Any]:
    """Module-level offline MoLF entrypoint for `phase4_predict.py --adapters phase4_external_models`."""
    return _get_adapters()["molf"](
        unit_keys=unit_keys,
        uni2h=uni2h,
        split=split,
        seed=seed,
        solver=solver,
        steps=steps,
        guidance=guidance,
        oncotree=oncotree,
    )


def stpath(
    *,
    unit_keys: Any,
    gigapath: Any,
    centers_px: Any,
    tissue: str,
    assay: str,
    rna_context: Any = None,
) -> dict[str, Any]:
    """Module-level offline STPath entrypoint for `phase4_predict.py --adapters phase4_external_models`."""
    return _get_adapters()["stpath"](
        unit_keys=unit_keys,
        gigapath=gigapath,
        centers_px=centers_px,
        tissue=tissue,
        assay=assay,
        rna_context=rna_context,
    )


# ---------------------------------------------------------------------------
# Programmatic verification & freeze-compliant external_models.json builder
# ---------------------------------------------------------------------------


def _assert_raises(fn: Callable[[], Any], exc_type: type[BaseException] = ValueError) -> bool:
    try:
        fn()
    except exc_type:
        return True
    except Exception:
        return False
    return False


def verify_external_adapters(
    molf_adapter: MoLFAdapter,
    stpath_adapter: STPathAdapter,
    *,
    symbols: Sequence[str],
    rng_seed: int = 0,
    evidence=None,
    evidence_sha256=None,
    synthetic=False,
) -> dict[str, bool]:
    """Run concrete programmatic verification checks for all 5 external_models.json flags."""
    rng = np.random.default_rng(rng_seed)
    n = 4
    keys = np.array([f"u{i:02d}" for i in range(n)], dtype="U8")
    emb_f16 = rng.normal(size=(n, EMBEDDING_DIM)).astype(np.float16)
    emb_f32 = emb_f16.astype(np.float32)
    raw_xy = np.array([[10.0, 20.0], [50.0, 40.0], [110.0, 90.0], [210.0, 120.0]], dtype=np.float64)
    scaled_xy = p4.scale_centers(raw_xy)
    syms = list(symbols)

    # 1. token_roundtrip
    token_ok = True
    try:
        for cohort, onco in MOLF_SPEC["oncotree"].items():
            check_molf_oncotree(onco, molf_adapter.oncotree_codes)
            res = molf_adapter(
                unit_keys=keys,
                uni2h=emb_f16,
                split=0,
                seed=MOLF_SPEC["draw_seeds"][0],
                solver=MOLF_SPEC["solver"],
                steps=MOLF_SPEC["steps"],
                guidance=MOLF_SPEC["guidance"],
                oncotree=onco,
            )
            if not np.array_equal(res["unit_keys"], keys):
                token_ok = False
        token_ok &= _assert_raises(
            lambda: molf_adapter(
                unit_keys=keys,
                uni2h=emb_f16,
                split=0,
                seed=MOLF_SPEC["draw_seeds"][0],
                solver=MOLF_SPEC["solver"],
                steps=MOLF_SPEC["steps"],
                guidance=MOLF_SPEC["guidance"],
                oncotree="__INVALID_ONCOTREE__",
            )
        )
        for cohort in ev.PROTOCOL["cohort_order"]:
            tissue, assay = STPATH_SPEC[cohort]
            check_stpath_tokens(stpath_adapter.tokenizer, tissue, assay)
            res = stpath_adapter(
                unit_keys=keys,
                gigapath=emb_f16,
                centers_px=scaled_xy,
                tissue=tissue,
                assay=assay,
                rna_context=None,
            )
            if not np.array_equal(res["unit_keys"], keys):
                token_ok = False
        # Reject lowercase bug & unknown tokens
        for bad_t, bad_a in (("ovary", "Visium"), ("__INVALID__", "Visium"), ("Brain", "__INVALID__")):
            token_ok &= _assert_raises(
                lambda t=bad_t, a=bad_a: stpath_adapter(
                    unit_keys=keys,
                    gigapath=emb_f16,
                    centers_px=scaled_xy,
                    tissue=t,
                    assay=a,
                    rna_context=None,
                )
            )
    except Exception:
        token_ok = False

    # 2. coordinates
    coord_ok = True
    try:
        mn = raw_xy.min(axis=0)
        ref = ((raw_xy - mn) / (raw_xy.max(axis=0) - mn) * 100.0).astype(np.float32)
        coord_ok &= bool(np.allclose(scaled_xy.astype(np.float32), ref, atol=1e-5))
        coord_ok &= bool(float(scaled_xy.min()) == 0.0 and float(scaled_xy.max()) == 100.0)
        degen = np.column_stack([np.full(n, 7.0), raw_xy[:, 1]])
        coord_ok &= _assert_raises(lambda: p4.scale_centers(degen))
        # Non-boundary [0, 100] coords must NOT be double-rescaled
        inner = np.array([[10.0, 20.0], [30.0, 40.0], [50.0, 60.0], [70.0, 80.0]], dtype=np.float64)
        np.testing.assert_allclose(validate_scaled_centers(inner, n), inner.astype(np.float32), atol=0.0)
        # Negative coordinate checks
        bad_nan = scaled_xy.copy()
        bad_nan[0, 0] = np.nan
        for bad_c in (
            scaled_xy - 1.0,
            scaled_xy + 1.0,
            raw_xy,  # unscaled pixels > 100
            bad_nan,
            scaled_xy[:-1],
            np.zeros((n, 3)),
        ):
            coord_ok &= _assert_raises(lambda c=bad_c: validate_scaled_centers(c, n))
        # Ensure adapter itself rejects out-of-range coordinates
        t0, a0 = STPATH_SPEC["F1"]
        coord_ok &= _assert_raises(
            lambda: stpath_adapter(
                unit_keys=keys,
                gigapath=emb_f16,
                centers_px=raw_xy,
                tissue=t0,
                assay=a0,
                rna_context=None,
            )
        )
    except Exception:
        coord_ok = False

    # 3. preprocessing
    prep_ok = True
    try:
        t0, a0 = STPATH_SPEC["F1"]
        m_f16 = molf_adapter(
            unit_keys=keys,
            uni2h=emb_f16,
            split=0,
            seed=MOLF_SPEC["draw_seeds"][0],
            solver=MOLF_SPEC["solver"],
            steps=MOLF_SPEC["steps"],
            guidance=MOLF_SPEC["guidance"],
            oncotree=MOLF_SPEC["oncotree"]["F1"],
        )
        m_f32 = molf_adapter(
            unit_keys=keys,
            uni2h=emb_f32,
            split=0,
            seed=MOLF_SPEC["draw_seeds"][0],
            solver=MOLF_SPEC["solver"],
            steps=MOLF_SPEC["steps"],
            guidance=MOLF_SPEC["guidance"],
            oncotree=MOLF_SPEC["oncotree"]["F1"],
        )
        prep_ok &= bool(np.array_equal(m_f16["log1p"], m_f32["log1p"]))
        prep_ok &= bool(np.array_equal(m_f16["unit_keys"], keys))

        s_f16 = stpath_adapter(
            unit_keys=keys, gigapath=emb_f16, centers_px=scaled_xy, tissue=t0, assay=a0, rna_context=None
        )
        s_f32 = stpath_adapter(
            unit_keys=keys, gigapath=emb_f32, centers_px=scaled_xy, tissue=t0, assay=a0, rna_context=None
        )
        prep_ok &= bool(np.array_equal(s_f16["log1p"], s_f32["log1p"]))
        prep_ok &= bool(np.array_equal(s_f16["unit_keys"], keys))

        bad_nan_emb = emb_f32.copy()
        bad_nan_emb[0, 0] = np.nan
        for bad_e in (emb_f32[:, :-1], emb_f32[:-1], bad_nan_emb):
            prep_ok &= _assert_raises(lambda e=bad_e: validate_embeddings(e, n))
        prep_ok &= _assert_raises(lambda: validate_unit_keys(np.array(["a", "a"])))
        prep_ok &= _assert_raises(lambda: validate_unit_keys(np.array(["a", ""])))
    except Exception:
        prep_ok = False

    # 4. log1p
    log1p_ok = synthetic
    try:
        if not synthetic:
            _require(rng_seed == 0 and ev._is_digest(evidence_sha256)
                     and p4.digest(evidence) == evidence_sha256, "Unpinned unit evidence")
            for key in ("molf", "stpath"):
                meta = evidence[key]
                _require(meta["target_transform"] == "log1p" and meta["log_base"] == "e"
                         and all(isinstance(meta[k], str) and meta[k].strip() for k in ("decoder", "normalization"))
                         and all(ev._is_digest(meta[k]) for k in ("target_sha256", "decoder_sha256",
                                                                  "reference_code_sha256")), "Unit metadata")
            # Compare raw decoder outputs before expm1, clipping or panel restriction.
            for split in MOLF_SPEC["splits"]:
                raw = molf_adapter(unit_keys=keys, uni2h=emb_f16, split=split, seed=MOLF_SPEC["draw_seeds"][0],
                                   solver=MOLF_SPEC["solver"], steps=MOLF_SPEC["steps"],
                                   guidance=MOLF_SPEC["guidance"], oncotree=MOLF_SPEC["oncotree"]["F1"])
                _require(ev._array_hash(raw["log1p"]) == evidence["molf"]["reference_sha256"][str(split)],
                         "MoLF reference mismatch")
            _require(ev._array_hash(s_f16["log1p"]) == evidence["stpath"]["reference_sha256"],
                     "STPath reference mismatch")
            log1p_ok = True
        rm, am = p4.predict_molf(molf_adapter, "F1", keys, emb_f16, syms)
        rs, as_ = p4.predict_stpath(stpath_adapter, "F1", keys, emb_f16, raw_xy, syms)
        for r, audit in ((rm, am), (rs, as_)):
            log1p_ok &= bool(
                r.dtype == np.float64
                and r.shape == (n, len(syms))
                and np.isfinite(r).all()
                and (r >= 0.001).all()
                and audit["imputed_genes"] == 0
                and audit["panel_coverage"] == len(syms)
            )
        # Verify exact clipping at 50 and flooring at 0.001
        probe = np.array([[-10.0, 0.0], [50.0, 80.0]], dtype=np.float32)
        conv, conv_info = p4.convert_external_log1p(probe, ["G0", "G1"], ["G0", "G1"])
        expected = np.array([[0.001, 0.001], [np.expm1(50.0), np.expm1(50.0)]], dtype=np.float64)
        log1p_ok &= bool(np.array_equal(conv, expected) and conv_info["floor_fraction"] == 0.5
                         and conv_info["upper_clip_fraction"] == 0.25)
    except Exception:
        log1p_ok = False

    # 5. zero_rna_context
    zero_ctx_ok = True
    try:
        t0, a0 = STPATH_SPEC["F1"]
        for bad_ctx in (np.zeros((n, len(syms))), {}, "", 0, []):
            zero_ctx_ok &= _assert_raises(
                lambda ctx=bad_ctx: stpath_adapter(
                    unit_keys=keys,
                    gigapath=emb_f16,
                    centers_px=scaled_xy,
                    tissue=t0,
                    assay=a0,
                    rna_context=ctx,
                )
            )
        r1 = stpath_adapter(
            unit_keys=keys, gigapath=emb_f16, centers_px=scaled_xy, tissue=t0, assay=a0, rna_context=None
        )
        r2 = stpath_adapter(
            unit_keys=keys, gigapath=emb_f16, centers_px=scaled_xy, tissue=t0, assay=a0, rna_context=None
        )
        zero_ctx_ok &= bool(np.array_equal(r1["log1p"], r2["log1p"]))
    except Exception:
        zero_ctx_ok = False

    return {
        "token_roundtrip": bool(token_ok),
        "coordinates": bool(coord_ok),
        "preprocessing": bool(prep_ok),
        "log1p": bool(log1p_ok),
        "zero_rna_context": bool(zero_ctx_ok),
    }


@torch.inference_mode()
def attention_parity(layer):
    """Exercise the installed attention class against its original full forward."""
    cls = type(layer)
    original = cls.forward
    reference = getattr(cls, "_orig_forward", original)
    device = next(layer.parameters()).device
    generator = torch.Generator(device=device).manual_seed(320)
    x = torch.randn(1, 320, layer.d_head * layer.n_heads, generator=generator, device=device)
    coords = torch.randn(1, 320, 2, generator=generator, device=device)
    precision = torch.get_float32_matmul_precision()
    errors = {}
    try:
        torch.set_float32_matmul_precision("highest")
        baseline = reference(layer, x, coords, None)
        for q in (64, 128, 256):
            _install_stpath_chunked_attention(q, cls)
            error = float((baseline - layer(x, coords, None)).abs().max())
            _require(error < 1e-5, "STPath attention parity")
            errors[str(q)] = error
    finally:
        cls.forward = original
        torch.set_float32_matmul_precision(precision)
    return errors


def verified_runtime(molf_adapter, stpath_adapter, weights, roots, symbols, device):
    """Recompute runtime provenance from loaded models and independently pinned sources."""
    m, s = molf_adapter, stpath_adapter
    _require(type(m) is MoLFAdapter and type(s) is STPathAdapter and hasattr(m, "source_config")
             and m.source_config is getattr(s, "source_config", None), "Unverified adapter instances")
    cfg = m.source_config
    code = _verify_sources(cfg, (*roots, p4.HERE))
    _require(m.source_code == code == s.source_code and m.device == s.device == torch.device(device),
             "Changed runtime code or device")
    _require(m.oncotree_codes == MOLF_ONCOTREE_CODES and s.chunk_installer is _install_stpath_chunked_attention
             and m.keep_loaded and m.dtype == s.dtype == np.float32, "Changed adapter settings")
    weights = images.check_weights(weights)
    ev._reject_synthetic(weights, "encoder weights")
    _require(weights == cfg["encoder_weights_sha256"],
             "Encoder weight mismatch")
    _require(s.vocabulary == list(symbols), "STPath ordered panel union")
    p4._panel_indices(m.vocabulary, symbols)
    _require(load_molf_vocabulary(cfg["molf"]["vocab_path"]) == m.vocabulary, "MoLF vocabulary drift")
    ge = s.tokenizer.ge_tokenizer
    mapping = ev._object(images.read_bytes(Path(cfg["stpath"]["vocab_path"])), "STPath vocabulary")
    _require(mapping == ge.symbol2gene and ge.gene2id == {g: i + 2 for i, g in enumerate(sorted(set(mapping.values())))},
             "STPath gene token map")
    vocab, ids, _ = build_stpath_vocab_index(mapping, ge.gene2id, symbols)
    expected = p4.run.lock.load()["ensembl"]
    _require(vocab == s.vocabulary and ids == s.token_ids and all(
        mapping[normalize_gene_symbol_for_stpath(g, mapping)] == expected[g] for g in symbols), "Gene identity")
    revisions = {"molf_vocab": m.vocab_info["sha256"], "stpath": s.bundle_info["ckpt_file"]["sha256"],
                 "stpath_vocab": s.bundle_info["vocab_file"]["sha256"]}
    capacities = {}
    for split in MOLF_SPEC["splits"]:
        info = m._split_info[split]
        capacities[str(split)] = info["pos_pe_max_len"]
        for kind in ("flow", "vae"):
            revisions[f"molf_{kind}_{split}"] = info[kind + "_file"]["sha256"]
    _require(revisions == cfg["expected_sha256"], "Loaded artifact digest mismatch")
    from stpath.model.encoder.spatial_transformer import Attention
    layer = next((a for a in s.model.modules() if isinstance(a, Attention)), None)
    _require(layer is not None, "Missing STPath attention")
    errors = attention_parity(layer)
    checks = verify_external_adapters(m, s, symbols=symbols, evidence=cfg["unit_evidence"],
                                      evidence_sha256=cfg["unit_evidence_sha256"])
    _require(all(checks.values()), "External verification failed")
    return dict(revisions=revisions, repositories=code, device=str(m.device), settings=ev.PROTOCOL["prediction"],
                encoder_weights_sha256=weights, checks=checks, attention_errors=errors,
                adapter_sha256=images.sha256(Path(__file__)), predictor_sha256=images.sha256(Path(p4.__file__)),
                unit_evidence=cfg["unit_evidence"], unit_evidence_sha256=cfg["unit_evidence_sha256"],
                tokens=dict(oncotree=list(m.oncotree_codes), molf=m.vocabulary, stpath=vocab, gene_ids=ids,
                            mask=ge.mask_token_id, cohorts={c: list(check_stpath_tokens(s.tokenizer, *STPATH_SPEC[c]))
                                                           for c in ev.PROTOCOL["cohort_order"]}),
                chunk_policy=dict(full_grid=True, capacities=capacities, molf_limit=m.max_batch_size,
                                  stpath_limit=s.max_batch_size, queries=[[6000, 256], [12000, 128], [None, 64]]))


def write_external_inventory(release_root, *, checkpoint_paths, vocab_paths, encoder_weights,
                             expected_sha256=None, checks=None, spec_subdir="external_specs",
                             synthetic=False, adapters=None, source=None, cache=None):
    """Write seven specifications. Production derives checks from the active models."""
    root = Path(release_root)
    p4.writable(root)
    _require(spec_subdir == "external_specs" and set(checkpoint_paths) == set(ALL_CHECKPOINT_KEYS)
             and set(vocab_paths) == set(VOCAB_KEYS), "External inventory layout")
    expected = _pins(expected_sha256)
    files = {**checkpoint_paths, **vocab_paths}
    roots = (root, source, cache)
    _validate_paths(files, (*roots, p4.HERE))
    verified = {k: _verify_file_digest(f, expected[k], label=k) for k, f in files.items()}
    if synthetic:
        runtime = {"synthetic": True}
    else:
        active = adapters or _get_adapters(roots=roots)
        m, s = active["molf"], active["stpath"]
        runtime = verified_runtime(m, s, encoder_weights, roots, s.vocabulary, s.device)
        _require(runtime["revisions"] == expected, "Runtime digest mismatch")
        checks = runtime["checks"]
    members = {}
    for key, info in verified.items():
        rel = f"{spec_subdir}/{key}.json"
        record = dict(key=key, offline_verified=True, runtime=runtime, **info)
        if key in VOCAB_KEYS and not synthetic:
            record["genes"] = runtime["tokens"][key.removesuffix("_vocab")]
        members[rel] = images.write_json(p4.path(root, rel), record)
    return p4.write_external_models(root, members, encoder_weights, expected, checks,
                                    runtime=runtime, synthetic=synthetic)
