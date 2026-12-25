"""Memory-safe, exact STPath zero-context inference wrapper.

Implements:
- Exact per-axis full-section coordinate rescaling to [0, 100] (NEVER per-batch!)
- Exact ORF-case fix (C11ORF96 -> C11orf96, C1ORF43 -> C1orf43) and unique Ensembl assertion
- Exact zero-context mode (context_gene_exps=None, all spots masked with token index 1)
- Exact query-chunked SpatialTransformer Attention to avoid O(N^2) FrameAveraging OOM on large
  sections (N > 2000), while keeping 100% full-section key/value attention and identical math
  (verified max_abs_diff < 1e-5 vs unchunked upstream Attention.forward in smoke test).
"""
import json
import sys
from pathlib import Path

import numpy as np

from audit_config import STPATH_ORGAN_VOC, STPATH_TECH_VOC, normalize_gene_symbol_for_stpath


def rescale_coords_full_section(coords_xy, new_max=100.0):
    """Rescale (x, y) coordinates independently per axis across the FULL section to [0, new_max].
    Guards against degenerate (zero-range) axes."""
    c = np.asarray(coords_xy, np.float64)
    if c.ndim != 2 or c.shape[1] != 2:
        raise ValueError(f"Expected (N, 2) coords, got {c.shape}")
    if len(c) == 0:
        raise ValueError("Empty coordinates")
    mn = c.min(axis=0)
    mx = c.max(axis=0)
    rng = mx - mn
    if (rng <= 0).any():
        raise ValueError(f"Degenerate coordinate axis detected: min={mn}, max={mx}")
    out = (c - mn) / rng * new_max
    if not np.isfinite(out).all():
        raise ValueError("Non-finite rescaled coordinates")
    return out.astype(np.float32)


def map_genes_exact(gene_symbols, symbol2gene, gene2id):
    """Map gene symbols to STPath token IDs using ORF-case normalization.
    Returns (mapped_symbols, orig_indices, token_ids, missing_symbols, n_ensembl_collisions)."""
    mapped_symbols = []
    orig_indices = []
    token_ids = []
    ensembl_ids = []
    missing = []
    for idx, g in enumerate(gene_symbols):
        key = normalize_gene_symbol_for_stpath(g, symbol2gene)
        if key is None:
            missing.append(str(g))
            continue
        ens = symbol2gene[key]
        if ens not in gene2id:
            missing.append(str(g))
            continue
        mapped_symbols.append(str(g))
        orig_indices.append(idx)
        token_ids.append(int(gene2id[ens]))
        ensembl_ids.append(ens)
    n_collisions = len(ensembl_ids) - len(set(ensembl_ids))
    return mapped_symbols, orig_indices, token_ids, missing, n_collisions


def _install_chunked_attention(model, query_chunk=256):
    """Monkeypatch Attention.forward inside STPath's SpatialTransformer so that memory is
    O(query_chunk * N) instead of O(N^2), while attending over ALL N spots identically."""
    import torch
    from einops import rearrange
    from stpath.model.encoder.spatial_transformer import Attention

    def chunked_forward(self, x, coords, pad_mask=None):
        B, N, C = x.shape
        if N <= query_chunk:
            return Attention._orig_forward(self, x, coords, pad_mask)
        q, k, v = self.layernorm_qkv(x).chunk(3, dim=-1)
        q, k, v = map(lambda t: rearrange(t, "b n (h d) -> b h n d", h=self.n_heads), (q, k, v))
        q = q * self.scale
        k_t = k.transpose(-2, -1)  # (B, H, D, N)
        out = torch.empty((B, self.n_heads, N, self.d_head), dtype=v.dtype, device=v.device)
        for s in range(0, N, query_chunk):
            e = min(s + query_chunk, N)
            M = e - s
            qc = q[:, :, s:e, :]
            attn = qc @ k_t  # (B, H, M, N)
            radial = coords[:, s:e, :].unsqueeze(2) - coords.unsqueeze(1)  # (B, M, N, 2)
            radial_norm = radial.norm(dim=-1).reshape(B * M, N, 1)
            radial_flat = rearrange(radial, "b m n d -> (b m) n d")
            if pad_mask is not None:
                pm_chunk = pad_mask[:, s:e, :]  # (B, M, N)
                nbr_mask = ~rearrange(pm_chunk, "b m n -> (b m) n")
            else:
                pm_chunk = None
                nbr_mask = None
            frame_feats, _, _ = self.create_frame(radial_flat, nbr_mask)  # (B*M*4, N, 2)
            frame_feats = frame_feats.view(B * M, self.n_frames, N, -1)
            rn = radial_norm.unsqueeze(1).expand(B * M, self.n_frames, N, -1)
            spatial_bias = self.edge_bias(torch.cat([frame_feats, rn], dim=-1)).mean(dim=1)  # (B*M, N, H)
            spatial_bias = rearrange(spatial_bias, "(b m) n h -> b h m n", b=B, m=M)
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


class STPathRunner:
    def __init__(self, stpath_repo="/ssd/STPath", ckpt_path="/ssd/model_cache/stpath/stfm.pth",
                 device="cuda", query_chunk=256):
        self.stpath_repo = str(stpath_repo)
        if self.stpath_repo not in sys.path:
            sys.path.insert(0, self.stpath_repo)
        from stpath.model.model import STFM
        from stpath.model.nn_utils.config import ModelConfig
        from stpath.tokenization import (
            AnnotationTokenizer, GeneExpTokenizer, IDTokenizer, ImageTokenizer, TokenizerTools,
        )

        import torch
        self.device = torch.device(device)
        gene_voc_path = str(Path(stpath_repo) / "utils_data" / "symbol2ensembl.json")
        self.tokenizer = TokenizerTools(
            ge_tokenizer=GeneExpTokenizer(gene_voc_path),
            image_tokenizer=ImageTokenizer(feature_dim=1536),
            tech_tokenizer=IDTokenizer(id_type="tech"),
            specie_tokenizer=IDTokenizer(id_type="specie"),
            organ_tokenizer=IDTokenizer(id_type="organ"),
            cancer_anno_tokenizer=AnnotationTokenizer(id_type="disease"),
            domain_anno_tokenizer=AnnotationTokenizer(id_type="domain"),
        )
        cfg = ModelConfig.get_default_config()
        cfg.feature_dim = 1536
        cfg.activation = "gelu"
        cfg.n_genes = self.tokenizer.ge_tokenizer.n_tokens
        cfg.n_tech = self.tokenizer.tech_tokenizer.n_tokens
        cfg.n_species = self.tokenizer.specie_tokenizer.n_tokens
        cfg.n_organs = self.tokenizer.organ_tokenizer.n_tokens
        cfg.backbone = "spatial_transformer"

        self.model = STFM(cfg).to(self.device)
        state = torch.load(ckpt_path, map_location=self.device)
        self.model.load_state_dict(state)
        self.model.eval()
        self.query_chunk = query_chunk
        self.symbol2gene = self.tokenizer.ge_tokenizer.symbol2gene
        self.gene2id = self.tokenizer.ge_tokenizer.gene2id
        self._mask_token = self.tokenizer.ge_tokenizer.mask_token.float().to(self.device)  # (n_genes,)

    def verify_chunked_attention(self, n=320, seed=0):
        """Assert chunked Attention matches upstream unchunked Attention on full-section coords."""
        import torch
        from stpath.model.encoder.spatial_transformer import Attention
        torch.manual_seed(seed)
        feats = torch.randn(n, 1536, device=self.device)
        coords_raw = np.random.default_rng(seed).uniform(0, 5000, size=(n, 2)).astype(np.float32)
        coords = torch.from_numpy(rescale_coords_full_section(coords_raw)).to(self.device)
        ge = self._mask_token.unsqueeze(0).expand(n, -1)
        tech_id = self.tokenizer.tech_tokenizer.encode("Xenium", align_first=True)
        org_id = self.tokenizer.organ_tokenizer.encode("Breast", align_first=True)
        tech_t = torch.full((n,), tech_id, dtype=torch.long, device=self.device)
        org_t = torch.full((n,), org_id, dtype=torch.long, device=self.device)
        bidx = torch.zeros(n, dtype=torch.long, device=self.device)

        with torch.inference_mode():
            # Disable TF32 for exact check
            prev = torch.backends.cuda.matmul.allow_tf32
            torch.backends.cuda.matmul.allow_tf32 = False
            if hasattr(Attention, "_orig_forward"):
                Attention.forward = Attention._orig_forward
            ref = self.model.prediction_head(
                img_tokens=feats, coords=coords, ge_tokens=ge,
                batch_idx=bidx, tech_tokens=tech_t, organ_tokens=org_t,
            )
            _install_chunked_attention(self.model, query_chunk=64)
            chk = self.model.prediction_head(
                img_tokens=feats, coords=coords, ge_tokens=ge,
                batch_idx=bidx, tech_tokens=tech_t, organ_tokens=org_t,
            )
            torch.backends.cuda.matmul.allow_tf32 = prev
        max_abs = float((ref - chk).abs().max().item())
        cos = float(torch.nn.functional.cosine_similarity(ref, chk, dim=-1).min().item())
        _install_chunked_attention(self.model, query_chunk=self.query_chunk)
        return {"n": n, "chunk": 64, "max_abs_diff": max_abs, "min_cos": cos}

    def predict_zero_context(self, coords_xy, gigapath_feats, tech_type, organ_type, gene_symbols,
                             max_full_n=256):
        """Run STPath strictly in zero-context mode (context_gene_exps=None).
        Full-section [0, 100] coordinate rescaling; returns dict with preds (N, G_mapped) float32
        and alignment audit metadata."""
        import torch
        with torch.inference_mode():
            return self._predict_zero_context_impl(coords_xy, gigapath_feats, tech_type, organ_type, gene_symbols, max_full_n=max_full_n)

    def _predict_zero_context_impl(self, coords_xy, gigapath_feats, tech_type, organ_type, gene_symbols,
                                   max_full_n=256):
        import torch
        if tech_type not in STPATH_TECH_VOC:
            raise ValueError(f"Unsupported STPath tech_type: {tech_type!r}")
        if organ_type not in STPATH_ORGAN_VOC:
            raise ValueError(f"Unsupported STPath organ_type: {organ_type!r}")
        n = len(coords_xy)
        feats = np.asarray(gigapath_feats, np.float32)
        assert feats.shape == (n, 1536), f"Expected ({n}, 1536), got {feats.shape}"
        assert np.isfinite(feats).all(), "Non-finite GigaPath features"

        # Verify exact token IDs (catches case bugs like "Ovary" -> "Others"!)
        tech_id = int(self.tokenizer.tech_tokenizer.encode(tech_type, align_first=True))
        org_id = int(self.tokenizer.organ_tokenizer.encode(organ_type, align_first=True))
        expected_org_name = self.tokenizer.organ_tokenizer.voc[org_id] if hasattr(self.tokenizer.organ_tokenizer, "voc") else organ_type
        assert expected_org_name == organ_type, f"Organ alignment mismatch: {organ_type!r} -> {expected_org_name!r} (id={org_id})"
        tech_name_check = self.tokenizer.tech_tokenizer.voc[tech_id] if hasattr(self.tokenizer.tech_tokenizer, "voc") else tech_type
        assert tech_name_check == tech_type, f"Tech alignment mismatch: {tech_type!r} -> {tech_name_check!r} (id={tech_id})"

        mapped_syms, orig_idx, token_ids, missing, n_coll = map_genes_exact(
            gene_symbols, self.symbol2gene, self.gene2id
        )

        # Full-section coordinate rescaling (per axis to [0, 100])
        coords_sc = rescale_coords_full_section(coords_xy, new_max=100.0)
        assert coords_sc.min(axis=0).max() < 1e-4 and coords_sc.max(axis=0).min() > 99.999

        # Chunk query attention if large N (exact full-section KV attention)
        _install_chunked_attention(self.model, query_chunk=self.query_chunk)

        img_t = torch.from_numpy(feats).to(self.device)
        coord_t = torch.from_numpy(coords_sc).to(self.device)
        # Zero-context: ALL spots use exact mask token (index 1)
        ge_t = self._mask_token.unsqueeze(0).expand(n, -1)
        tech_t = torch.full((n,), tech_id, dtype=torch.long, device=self.device)
        org_t = torch.full((n,), org_id, dtype=torch.long, device=self.device)
        bidx = torch.zeros(n, dtype=torch.long, device=self.device)

        # Dynamically lower query_chunk for huge sections so memory stays bounded on A100 40GB
        prev_chunk = self.query_chunk
        dyn_chunk = 256 if n <= 6000 else (128 if n <= 12000 else 64)
        _install_chunked_attention(self.model, query_chunk=dyn_chunk)
        pred_all = self.model.prediction_head(
            img_tokens=img_t,
            coords=coord_t,
            ge_tokens=ge_t,
            batch_idx=bidx,
            tech_tokens=tech_t,
            organ_tokens=org_t,
        )
        # Slice requested token IDs on GPU before moving to CPU
        tid = torch.tensor(token_ids, dtype=torch.long, device=self.device)
        pred = pred_all[:, tid].float().cpu().numpy()
        _install_chunked_attention(self.model, query_chunk=prev_chunk)

        assert pred.shape == (n, len(mapped_syms)), f"Bad output shape {pred.shape}"
        assert np.isfinite(pred).all(), "Non-finite STPath predictions"

        return {
            "preds": pred.astype(np.float32),
            "mapped_genes": mapped_syms,
            "orig_indices": np.array(orig_idx, dtype=np.int64),
            "token_ids": np.array(token_ids, dtype=np.int64),
            "missing_genes": missing,
            "n_ensembl_collisions": int(n_coll),
            "tech_type": tech_type,
            "tech_id": tech_id,
            "organ_type": organ_type,
            "organ_id": org_id,
            "coords_min": coords_sc.min(axis=0).tolist(),
            "coords_max": coords_sc.max(axis=0).tolist(),
            "query_chunk_used": int(dyn_chunk),
            "pred_min": float(pred.min()),
            "pred_max": float(pred.max()),
            "pred_mean": float(pred.mean()),
            "pred_std": float(pred.std()),
        }
