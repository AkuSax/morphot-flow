"""Offline unit & integration tests for phase4_external_models.py.

Run with:
    python -B -m pytest -p no:cacheprovider test_phase4_external_models.py

Uses ONLY synthetic arrays, tiny temp checkpoint files, and fake model/tokenizer
stubs. Zero network access, zero VM/GCS access, zero Partition F RNA access.
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import sys
import subprocess
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
import torch

import phase4_eval as ev
import phase4_external_models as pem
import phase4_extract_images as images
import phase4_predict as p4
import test_phase4_eval as signing
import test_phase4_predict as tp4

PIN = "249385a95f3c9df88a5caac8b0ecc3ed31e0be8b6e615a25b0c56de466c4c9cd"
HERE = Path(__file__).resolve().parent
def mask(width):
    return torch.nn.functional.one_hot(torch.tensor(1), width).float()


@pytest.fixture(autouse=True)
def _clean_env_and_pin(monkeypatch):
    pem.reset_configuration()
    monkeypatch.delenv(pem.DEFAULT_ENV_CONFIG, raising=False)
    prev_threads = torch.get_num_threads()
    torch.set_num_threads(1)
    yield
    pem.reset_configuration()
    torch.set_num_threads(prev_threads)
    assert p4.run.code_hash() == PIN


# ---------------------------------------------------------------------------
# Lightweight offline fakes matching susuhu/MoLF & STPath interfaces
# ---------------------------------------------------------------------------


class FakeMoLFModel:
    """Deterministic row-independent MoLF stand-in capturing call arguments."""

    def __init__(self, gene_dim: int, latent_dim: int = 8, bias: float = 0.0, *, nan_out: bool = False):
        self.gene_dim = gene_dim
        self.gene_latent_dim = latent_dim
        self.bias = float(bias)
        self.nan_out = nan_out
        self.calls: list[dict] = []

    def sample(self, *, emb, onco_onehot, mask, solver_config, guidance_scale, x_init_override):
        assert mask is None
        assert emb.ndim == 3 and emb.shape[0] == 1 and emb.shape[2] == pem.EMBEDDING_DIM
        assert onco_onehot.shape == (1, 1, len(pem.MOLF_ONCOTREE_CODES))
        assert float(onco_onehot.sum().item()) == 1.0
        assert x_init_override.shape == (1, emb.shape[1], self.gene_latent_dim)
        self.calls.append({
            "n": emb.shape[1],
            "solver_config": dict(solver_config),
            "guidance_scale": float(guidance_scale),
            "onco_idx": int(onco_onehot.argmax().item()),
            "x_init_first": float(x_init_override[0, 0, 0].item()),
            "emb_dtype": str(emb.dtype),
        })
        n = emb.shape[1]
        # Deterministic function of emb, onco_idx, latent noise, and split bias
        base = emb[0, :, : self.gene_dim].float() * 0.1
        onco_shift = float(onco_onehot.argmax().item()) * 0.01
        noise = x_init_override[0, :, :1].float() * 0.05
        out = (base + onco_shift + noise + self.bias).unsqueeze(0)
        if self.nan_out:
            out = out.clone()
            out[0, 0, 0] = float("nan")
        return out, None


class FakeIDTokenizer:
    """Minimal STPath IDTokenizer stand-in supporting optional silent-bug mode."""

    def __init__(self, voc: list[str], *, silent_bug_map: dict[str, int] | None = None):
        self.voc = list(voc)
        self._map = {name: i for i, name in enumerate(self.voc)}
        self._bug = dict(silent_bug_map or {})

    def encode(self, name: str, align_first: bool = True) -> int:
        assert align_first is True
        if name in self._bug:
            return self._bug[name]
        if name not in self._map:
            return self._map.get("<unk>", 0)
        return self._map[name]


def make_fake_stpath_tokenizer(*, silent_ovary_bug: bool = False):
    organ_voc = [
        "<pad>", "<mask>", "<unk>", "Spinal cord", "Brain", "Breast", "Bowel",
        "Skin", "Heart", "Kidney", "Prostate", "Lung", "Liver", "Uterus",
        "Bone", "Muscle", "Eye", "Pancreas", "Mouth", "Ovary", "Glioma",
        "Glioblastoma", "Stomach", "Colon", "Others",
    ]
    tech_voc = ["<pad>", "Spatial Transcriptomics", "Visium", "Xenium", "Visium HD"]
    bug = {"Ovary": organ_voc.index("Others")} if silent_ovary_bug else {}
    return SimpleNamespace(
        organ_tokenizer=FakeIDTokenizer(organ_voc, silent_bug_map=bug),
        tech_tokenizer=FakeIDTokenizer(tech_voc),
        ge_tokenizer=SimpleNamespace(mask_token=mask(16), mask_token_id=1),
    )


class FakeSTPathModel:
    """Deterministic row-independent STPath stand-in capturing call arguments."""

    def __init__(self, n_tokens: int = 16, *, nan_out: bool = False, bad_rows: bool = False):
        self.n_tokens = n_tokens
        self.nan_out = nan_out
        self.bad_rows = bad_rows
        self.calls: list[dict] = []

    def prediction_head(self, *, img_tokens, coords, ge_tokens, batch_idx, tech_tokens, organ_tokens):
        n = img_tokens.shape[0]
        assert coords.shape == (n, 2)
        assert ge_tokens.shape == (n, self.n_tokens)
        assert torch.all(ge_tokens == mask(self.n_tokens))  # strictly zero-context mask tokens
        assert torch.all(batch_idx == 0)
        assert tech_tokens.shape == (n,) and organ_tokens.shape == (n,)
        self.calls.append({
            "n": n,
            "coords": coords.detach().cpu().numpy().copy(),
            "tech_id": int(tech_tokens[0].item()),
            "organ_id": int(organ_tokens[0].item()),
            "img_dtype": str(img_tokens.dtype),
        })
        if self.bad_rows:
            return torch.zeros((max(1, n - 1), self.n_tokens), dtype=torch.float32)
        feat = img_tokens[:, : self.n_tokens].float() * 0.1
        coord_term = (coords[:, :1] * 0.005) + (coords[:, 1:2] * 0.002)
        tok_term = (tech_tokens.float().unsqueeze(1) * 0.02) + (organ_tokens.float().unsqueeze(1) * 0.01)
        out = feat + coord_term + tok_term + 0.5
        if self.nan_out:
            out = out.clone()
            out[0, :] = float("nan")
        return out


def _make_pair(vocab: list[str], *, stpath_n_tokens: int = 16, molf_max_batch: int = pem.MOLF_MAX_POS_PE):
    m0 = FakeMoLFModel(len(vocab), bias=0.1)
    m1 = FakeMoLFModel(len(vocab), bias=0.4)
    molf = pem.MoLFAdapter(
        vocabulary=vocab,
        split_models={0: m0, 1: m1},
        device="cpu",
        max_batch_size=molf_max_batch,
    )
    tok = make_fake_stpath_tokenizer()
    st_model = FakeSTPathModel(n_tokens=max(stpath_n_tokens, len(vocab) + 2))
    # Intentionally offset token_ids to exercise non-trivial column slicing
    tids = [i + 2 for i in range(len(vocab))]
    tok.ge_tokenizer.mask_token = mask(st_model.n_tokens)
    stpath = pem.STPathAdapter(
        model=st_model,
        tokenizer=tok,
        vocabulary=vocab,
        token_ids=tids,
        mask_token=mask(st_model.n_tokens),
        device="cpu",
    )
    return molf, (m0, m1), stpath, st_model


def _write_fake_artifacts(base: Path) -> tuple[dict[str, Path], dict[str, Path], dict[str, str]]:
    ckpts: dict[str, Path] = {}
    for k in pem.ALL_CHECKPOINT_KEYS:
        p = base / "ckpts" / f"{k}.pt"
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(f"fake-weight-{k}".encode())
        ckpts[k] = p
    vocabs: dict[str, Path] = {}
    p_m = base / "vocabs" / "molf_genes.yaml"
    p_m.parent.mkdir(parents=True, exist_ok=True)
    p_m.write_text("genes:\n- G0\n- G1\n- G2\n", encoding="utf-8")
    vocabs["molf_vocab"] = p_m
    p_s = base / "vocabs" / "symbol2ensembl.json"
    p_s.write_text(json.dumps({"G0": "ENSG0", "G1": "ENSG1", "G2": "ENSG2"}), encoding="utf-8")
    vocabs["stpath_vocab"] = p_s
    shas = {k: hashlib.sha256(p.read_bytes()).hexdigest() for k, p in {**ckpts, **vocabs}.items()}
    return ckpts, vocabs, shas


# ---------------------------------------------------------------------------
# 1. Protocol pin & real MoLF gene vocabulary
# ---------------------------------------------------------------------------


def test_phase3_code_hash_and_molf_vocab(tmp_path):
    assert p4.run.code_hash() == PIN
    assert p4.run.lock.load()["sha256"] == p4.LOCK["manifest_sha256"]
    file = tmp_path / "molf_genes.yaml"
    file.write_text(json.dumps({"genes": [f"G{i}" for i in range(1386)]}))
    genes = pem.load_molf_vocabulary(file)
    assert len(genes) == pem.MOLF_EXPECTED_GENE_DIM == 1386
    assert len(set(genes)) == 1386


# ---------------------------------------------------------------------------
# 2. MoLF adapter tests
# ---------------------------------------------------------------------------


def test_molf_adapter_protocol_determinism_and_solver_casing():
    vocab = ["G0", "G1", "G2", "G3"]
    molf, (m0, m1), _, _ = _make_pair(vocab)
    rng = np.random.default_rng(1)
    keys = np.array(["u0", "u1", "u2", "u3"])
    emb_f16 = rng.normal(size=(4, pem.EMBEDDING_DIM)).astype(np.float16)
    emb_f16_copy = emb_f16.copy()

    # Accepts both "Euler" (phase4_protocol.json) and "euler" (vm_run_molf.py), normalizes to "euler"
    r_cap = molf(
        unit_keys=keys, uni2h=emb_f16, split=0, seed=2025,
        solver="Euler", steps=2, guidance=2.0, oncotree="Unknown",
    )
    _ = torch.randn(50)  # perturb global RNG
    r_low = molf(
        unit_keys=keys, uni2h=emb_f16.astype(np.float32), split=0, seed=2025,
        solver="euler", steps=2, guidance=2.0, oncotree="Unknown",
    )
    assert np.array_equal(emb_f16, emb_f16_copy)  # input not mutated
    assert r_cap["log1p"].dtype == np.float32
    assert r_cap["log1p"].shape == (4, 4)
    assert r_cap["vocabulary"] == vocab
    assert np.array_equal(r_cap["unit_keys"], keys)
    np.testing.assert_array_equal(r_cap["log1p"], r_low["log1p"])
    assert all(c["solver_config"] == {"method": "euler", "num_steps": 2} for c in m0.calls)
    assert all(c["emb_dtype"] == "torch.float32" for c in m0.calls)

    # Different seed -> different noise & output
    r_seed2 = molf(
        unit_keys=keys, uni2h=emb_f16, split=0, seed=2026,
        solver="Euler", steps=2, guidance=2.0, oncotree="Unknown",
    )
    assert not np.array_equal(r_cap["log1p"], r_seed2["log1p"])

    # Split 1 routes to distinct model
    r_s1 = molf(
        unit_keys=keys, uni2h=emb_f16, split=1, seed=2025,
        solver="Euler", steps=2, guidance=2.0, oncotree="Cancer_Unspecified",
    )
    assert len(m1.calls) == 1
    assert not np.array_equal(r_cap["log1p"], r_s1["log1p"])


def test_molf_adapter_guards_and_chunking():
    vocab = ["G0", "G1", "G2"]
    molf_full, _, _, _ = _make_pair(vocab, molf_max_batch=100)
    molf_chunk, (mc0, _), _, _ = _make_pair(vocab, molf_max_batch=3)
    rng = np.random.default_rng(2)
    keys = np.array([f"k{i}" for i in range(7)])
    emb = rng.normal(size=(7, pem.EMBEDDING_DIM)).astype(np.float32)

    emb.fill(0)
    args = dict(unit_keys=keys, uni2h=emb, split=0, seed=2025, solver="Euler", steps=2,
                guidance=2.0, oncotree="Unknown")
    rf = molf_full(**args)
    assert not np.array_equal(rf["log1p"][:3], rf["log1p"][3:6])
    assert [x["n"] for x in molf_full._split_models[0].calls] == [7]
    with pytest.raises(ValueError, match="capacity"):
        molf_chunk(**args)
    assert not mc0.calls
    molf_full._split_info[0] = {"pos_pe_max_len": 6}
    with pytest.raises(ValueError, match="capacity"):
        molf_full(**args)
    molf_full._split_info.clear()

    # Reject bad protocol settings
    base = dict(unit_keys=keys, uni2h=emb, split=0, seed=2025, solver="Euler", steps=2, guidance=2.0, oncotree="Unknown")
    bad_overrides = [
        dict(split=2),
        dict(split=True),
        dict(seed=True),
        dict(seed="2025"),
        dict(solver="rk4"),
        dict(solver="EULER"),
        dict(steps=1),
        dict(steps=10),
        dict(steps=True),
        dict(guidance=1.0),
        dict(guidance=3.0),
        dict(guidance=float("nan")),
        dict(guidance=True),
        dict(oncotree="UNKNOWN"),
        dict(oncotree="HNSC"),
        dict(uni2h=emb[:, :-1]),
        dict(uni2h=emb[:-1]),
        dict(unit_keys=np.array(["a"] * 7)),
    ]
    for ov in bad_overrides:
        with pytest.raises(ValueError):
            molf_full(**{**base, **ov})

    bad_emb = emb.copy()
    bad_emb[1, 3] = np.nan
    with pytest.raises(ValueError):
        molf_full(**{**base, "uni2h": bad_emb})

    # Reject non-finite model output
    nan_adapter = pem.MoLFAdapter(
        vocabulary=vocab, split_models={0: FakeMoLFModel(len(vocab), nan_out=True)}, device="cpu"
    )
    with pytest.raises(ValueError, match="finite"):
        nan_adapter(**base)


def test_molf_lazy_loader_and_vae_parity_check():
    loaded = []

    def loader(split):
        loaded.append(split)
        return FakeMoLFModel(2, bias=float(split)), {"split": split}

    adapter = pem.MoLFAdapter(vocabulary=["A", "B"], split_loader=loader, device="cpu", keep_loaded=False)
    keys = np.array(["u0", "u1"])
    emb = np.zeros((2, pem.EMBEDDING_DIM), dtype=np.float32)
    adapter(unit_keys=keys, uni2h=emb, split=0, seed=2025, solver="Euler", steps=2, guidance=2.0, oncotree="Unknown")
    adapter(unit_keys=keys, uni2h=emb, split=0, seed=2026, solver="Euler", steps=2, guidance=2.0, oncotree="Unknown")
    assert loaded == [0, 0]

    # Embedded vs standalone VAE parity helper
    vstate = {"gene_input_proj.weight": torch.ones(4, 1386), "latent_norm.weight": torch.ones(3).double(),
              **{f"transformer_encoder.layers.{i}.weight": torch.ones(1) for i in range(3)}}
    fstate = {"gene_autoencoder." + k: v for k, v in vstate.items()}
    fstate["unconditional_embedding"] = torch.zeros(1, pem.EMBEDDING_DIM)
    info = pem._inspect_molf_state(fstate, vstate)
    assert (info["vae_layers"], info["gene_dim"], info["vae_latent_dim"]) == (3, 1386, 3)
    for bad in (torch.ones(3).double() + 1e-9, torch.ones(3), torch.ones(1, 3).double()):
        with pytest.raises(ValueError, match="differs from standalone VAE"):
            pem._inspect_molf_state(fstate, {**vstate, "latent_norm.weight": bad})
    with pytest.raises(ValueError, match="key set"):
        pem._inspect_molf_state(fstate, dict(vstate, extra=torch.ones(1)))
    key = "transformer_encoder.layers.1.weight"
    del vstate[key]
    with pytest.raises(ValueError, match="key set"):
        pem._inspect_molf_state(fstate, vstate)
    del fstate["gene_autoencoder." + key]
    with pytest.raises(ValueError, match="Noncontiguous"):
        pem._inspect_molf_state(fstate, vstate)


# ---------------------------------------------------------------------------
# 3. STPath adapter tests
# ---------------------------------------------------------------------------


def test_stpath_adapter_zero_context_tokens_coords_and_chunking():
    vocab = ["G0", "G1", "G2", "G3"]
    _, _, stpath, st_model = _make_pair(vocab)
    rng = np.random.default_rng(3)
    keys = np.array(["s0", "s1", "s2", "s3", "s4"])
    emb_f16 = rng.normal(size=(5, pem.EMBEDDING_DIM)).astype(np.float16)
    raw_xy = np.array([[10, 20], [30, 50], [60, 80], [90, 120], [210, 220]], dtype=np.float64)
    scaled_xy = p4.scale_centers(raw_xy)

    # Hard zero-context guard rejects every non-None value BEFORE calling model
    for bad_ctx in (np.zeros((5, 4)), {}, "", 0, [], False):
        with pytest.raises(ValueError, match="rna_context=None"):
            stpath(
                unit_keys=keys, gigapath=emb_f16, centers_px=scaled_xy,
                tissue="Brain", assay="Visium HD", rna_context=bad_ctx,
            )
    assert len(st_model.calls) == 0

    # Valid call passes exact [0, 100] coords straight through (no double-scaling)
    inner_xy = np.array([[10.0, 20.0], [20.0, 30.0], [40.0, 50.0], [60.0, 70.0], [80.0, 90.0]])
    with pytest.raises(ValueError, match="endpoints"):
        stpath(unit_keys=keys, gigapath=emb_f16, centers_px=inner_xy, tissue="Brain", assay="Visium HD")
    r1 = stpath(unit_keys=keys, gigapath=emb_f16, centers_px=scaled_xy, tissue="Brain", assay="Visium HD", rna_context=None)
    r2 = stpath(unit_keys=keys, gigapath=emb_f16.astype(np.float32), centers_px=scaled_xy, tissue="Brain", assay="Visium HD", rna_context=None)
    np.testing.assert_array_equal(r1["log1p"], r2["log1p"])
    assert np.array_equal(r1["unit_keys"], keys)
    assert r1["vocabulary"] == vocab
    np.testing.assert_allclose(st_model.calls[0]["coords"], scaled_xy.astype(np.float32), atol=0.0)

    # Silent Ovary -> Others bug caught by exact token round-trip
    buggy_tok = make_fake_stpath_tokenizer(silent_ovary_bug=True)
    with pytest.raises(ValueError, match="round-trip mismatch"):
        pem.check_stpath_tokens(buggy_tok, "Ovary", "Visium")

    # Reject invalid tokens & out-of-range coords
    for t, a in (("ovary", "Visium"), ("Unknown", "Visium"), ("Brain", "Invalid")):
        with pytest.raises(ValueError):
            stpath(unit_keys=keys, gigapath=emb_f16, centers_px=scaled_xy, tissue=t, assay=a, rna_context=None)
    for bad_xy in (raw_xy, scaled_xy - 0.5, scaled_xy + 0.5, np.full((5, 2), np.nan), scaled_xy[:-1], np.zeros((5, 3))):
        with pytest.raises(ValueError):
            stpath(unit_keys=keys, gigapath=emb_f16, centers_px=bad_xy, tissue="Brain", assay="Visium HD", rna_context=None)

    with pytest.raises(ValueError, match="span"):
        p4.scale_centers(np.column_stack([np.full(5, 42.0), raw_xy[:, 1]]))

    chunks_installed = []
    st_chunk_model = FakeSTPathModel(n_tokens=16)
    st_chunk = pem.STPathAdapter(
        model=st_chunk_model,
        tokenizer=make_fake_stpath_tokenizer(),
        vocabulary=vocab,
        token_ids=[2, 3, 4, 5],
        mask_token=mask(16),
        chunk_installer=chunks_installed.append,
        max_batch_size=2,
        device="cpu",
    )
    r_full = stpath(unit_keys=keys, gigapath=emb_f16, centers_px=scaled_xy, tissue="Others", assay="Visium", rna_context=None)
    with pytest.raises(ValueError, match="full grid"):
        st_chunk(unit_keys=keys, gigapath=emb_f16, centers_px=scaled_xy, tissue="Others", assay="Visium")
    assert not st_chunk_model.calls
    st_chunk.max_batch_size = 5
    r_chk = st_chunk(unit_keys=keys, gigapath=emb_f16, centers_px=scaled_xy, tissue="Others", assay="Visium", rna_context=None)
    assert [c["n"] for c in st_chunk_model.calls] == [5]
    assert chunks_installed == [256]
    np.testing.assert_array_equal(r_full["log1p"], r_chk["log1p"])

    # Non-finite & bad row count model outputs rejected
    for kwargs in (dict(nan_out=True), dict(bad_rows=True)):
        bad_st = pem.STPathAdapter(
            model=FakeSTPathModel(n_tokens=16, **kwargs),
            tokenizer=make_fake_stpath_tokenizer(),
            vocabulary=vocab,
            token_ids=[2, 3, 4, 5],
            mask_token=mask(16),
            device="cpu",
        )
        with pytest.raises(ValueError):
            bad_st(unit_keys=keys, gigapath=emb_f16, centers_px=scaled_xy, tissue="Brain", assay="Visium HD", rna_context=None)


def test_stpath_vocab_normalization_and_collision_guard():
    symbol2gene = {"C11orf96": "ENSG01", "C1orf43": "ENSG02", "C2orf15": "ENSG03", "TP53": "ENSG04"}
    gene2id = {"ENSG01": 10, "ENSG02": 11, "ENSG03": 12, "ENSG04": 13}
    vocab, tids, audit = pem.build_stpath_vocab_index(
        symbol2gene, gene2id, target_symbols=["C11ORF96", "C1ORF43", "C2ORF15", "TP53", "MISSING_GENE"]
    )
    assert vocab == ["C11ORF96", "C1ORF43", "C2ORF15", "TP53"]
    assert tids == [10, 11, 12, 13]
    assert audit["n_missing"] == 1 and audit["missing_genes"] == ["MISSING_GENE"]
    assert audit["n_ensembl_collisions"] == 0

    # Full canonical vocab when target_symbols=None
    full_v, full_ids, _ = pem.build_stpath_vocab_index(symbol2gene, gene2id, target_symbols=None)
    assert full_ids == [10, 11, 12, 13] and len(set(full_v)) == 4

    # Ensembl collision rejected
    with pytest.raises(ValueError, match="collision"):
        pem.build_stpath_vocab_index(symbol2gene, gene2id, target_symbols=["C11ORF96", "C11orf96"])


# ---------------------------------------------------------------------------
# 4. Module-level lazy config & offline enforcement
# ---------------------------------------------------------------------------


def test_module_level_unconfigured_and_env_config(tmp_path, monkeypatch):
    keys = np.array(["u0", "u1"])
    emb = np.zeros((2, pem.EMBEDDING_DIM), dtype=np.float16)
    xy = np.array([[0.0, 0.0], [100.0, 100.0]])

    # Unconfigured calls fail closed (never attempt network download)
    with pytest.raises(RuntimeError, match="not configured"):
        pem.molf(unit_keys=keys, uni2h=emb, split=0, seed=2025, solver="Euler", steps=2, guidance=2.0, oncotree="Unknown")
    with pytest.raises(RuntimeError, match="not configured"):
        pem.stpath(unit_keys=keys, gigapath=emb, centers_px=xy, tissue="Brain", assay="Visium HD", rna_context=None)

    # Direct configure_adapters enforces offline env and routes calls
    molf, _, stpath, _ = _make_pair(["G0", "G1"])
    pem.configure_adapters(molf, stpath)
    assert os.environ.get("HF_HUB_OFFLINE") == "1"
    assert os.environ.get("TRANSFORMERS_OFFLINE") == "1"
    rm = pem.molf(unit_keys=keys, uni2h=emb, split=0, seed=2025, solver="Euler", steps=2, guidance=2.0, oncotree="Unknown")
    rs = pem.stpath(unit_keys=keys, gigapath=emb, centers_px=xy, tissue="Brain", assay="Visium HD", rna_context=None)
    assert rm["log1p"].shape == (2, 2) and rs["log1p"].shape == (2, 2)

    # JSON config via PHASE4_EXTERNAL_CONFIG loads cleanly offline
    pem.reset_configuration()
    cfg_path = tmp_path / "ext_cfg.json"
    cfg_path.write_text(json.dumps({"device": "cpu", "molf": {}, "stpath": {}}), encoding="utf-8")
    monkeypatch.setenv(pem.DEFAULT_ENV_CONFIG, str(cfg_path))
    with pytest.raises(ValueError, match="seven"):
        pem.molf(unit_keys=keys, uni2h=emb, split=1, seed=2025, solver="Euler", steps=2,
                 guidance=2.0, oncotree="Cancer_Unspecified")


# ---------------------------------------------------------------------------
# 5. Programmatic verification checks (positive + negative)
# ---------------------------------------------------------------------------


def test_verify_external_adapters_all_pass_and_detect_failures():
    vocab = ["G0", "G1", "G2", "G3"]
    molf, _, stpath, _ = _make_pair(vocab)
    checks = pem.verify_external_adapters(molf, stpath, symbols=vocab, synthetic=True)
    assert set(checks) == set(pem.REQUIRED_CHECK_KEYS)
    assert all(v is True for v in checks.values())

    # Failing adapter returning NaN fails log1p
    bad_molf = pem.MoLFAdapter(
        vocabulary=vocab, split_models={0: FakeMoLFModel(len(vocab), nan_out=True), 1: FakeMoLFModel(len(vocab))}, device="cpu"
    )
    c_nan = pem.verify_external_adapters(bad_molf, stpath, symbols=vocab, synthetic=True)
    assert c_nan["log1p"] is False

    # Failing STPath ignoring rna_context fails zero_rna_context
    def leaky_stpath(*, unit_keys, gigapath, centers_px, tissue, assay, rna_context=None):
        return stpath(unit_keys=unit_keys, gigapath=gigapath, centers_px=centers_px, tissue=tissue, assay=assay, rna_context=None)

    leaky_stpath.tokenizer = stpath.tokenizer
    c_leak = pem.verify_external_adapters(molf, leaky_stpath, symbols=vocab, synthetic=True)
    assert c_leak["zero_rna_context"] is False


# ---------------------------------------------------------------------------
# 6. Inventory builder, SHA-256 verification & full signed freeze integration
# ---------------------------------------------------------------------------


def test_write_external_inventory_digest_and_path_guards(tmp_path):
    ckpts, vocabs, shas = _write_fake_artifacts(tmp_path / "models")
    release = tmp_path / "release"
    weights = images.mock_weights()
    checks = {k: True for k in pem.REQUIRED_CHECK_KEYS}

    # Mismatched SHA-256 rejected
    bad_shas = dict(shas, stpath="0" * 64)
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        pem.write_external_inventory(
            release,
            checkpoint_paths=ckpts,
            vocab_paths=vocabs,
            encoder_weights=weights,
            checks=checks,
            expected_sha256=bad_shas,
        )

    # Forbidden spec_subdir rejected by phase4_eval._check_path
    for bad_dir in ("features_specs", "counts", "matrix_specs", "barcodes"):
        with pytest.raises(ValueError):
            pem.write_external_inventory(
                release,
                checkpoint_paths=ckpts,
                vocab_paths=vocabs,
                encoder_weights=weights,
                checks=checks,
                expected_sha256=shas,
                spec_subdir=bad_dir,
            )

    # Valid build creates 7 lightweight compliant JSON files (no checkpoint bytes copied)
    inv = pem.write_external_inventory(
        release,
        checkpoint_paths=ckpts,
        vocab_paths=vocabs,
        encoder_weights=weights,
        checks=checks,
        expected_sha256=shas,
        synthetic=True,
    )
    assert inv["revisions"] == shas
    assert inv["settings"] == ev.PROTOCOL["prediction"]
    assert inv["zero_rna_count_access"] is True and inv["rna_files_touched"] == []
    assert len(inv["members"]) == 7
    for m in inv["members"]:
        rel = m["path"]
        assert rel.startswith("external_specs/") and rel.endswith(".json")
        assert ev._check_path(rel) == rel
        assert images.sha256(release / rel) == m["sha256"]


def test_end_to_end_phase4_predict_and_signed_freeze(tmp_path, monkeypatch):
    # Build minimal synthetic Phase 3 replay & release root using existing test helpers
    source, root = tmp_path / "source", tmp_path / "release"
    source.mkdir()
    cfg = p4.run.lock.load()
    rng = np.random.default_rng(909)
    data = [
        (
            rng.normal(size=(2, pem.EMBEDDING_DIM)).astype("f2"),
            rng.poisson(2, (2, 1321)).astype("f"),
            rng.random((2, 3)).astype("f"),
        )
        for _ in cfg["rows"]
    ]
    tp4.make_checkpoints(source, cfg, data)
    replay = p4.replay_phase3_and_bind(source, root, synthetic=True)
    p4.calibrate_winners_oof(replay, data, "cpu", synthetic=True)
    tp4.prepare_release(root, replay.cfg)

    # Replace synthetic external_models.json with real write_external_inventory output
    for old in (root / "external").glob("*.json"):
        old.unlink()
    (root / "external").rmdir()
    (root / "external_models.json").unlink()

    symbols = p4.read(root, "panel_F1.json")["symbols"]
    molf, _, stpath, _ = _make_pair(symbols, stpath_n_tokens=len(symbols) + 4)
    checks = pem.verify_external_adapters(molf, stpath, symbols=symbols, synthetic=True)
    assert all(checks.values())

    ckpts, vocabs, shas = _write_fake_artifacts(tmp_path / "models")
    ext_inv = pem.write_external_inventory(
        root,
        checkpoint_paths=ckpts,
        vocab_paths=vocabs,
        encoder_weights=images.mock_weights(),
        checks=checks,
        expected_sha256=shas,
        synthetic=True,
    )
    assert ext_inv["revisions"] == shas

    # Route module-level adapters via configure_adapters and run refit_hest_and_predict
    pem.configure_adapters(molf, stpath)
    outputs = p4.refit_hest_and_predict(replay, data, pem.molf, pem.stpath, device="cpu", synthetic=True)
    for cohort, n_grids in (("F1", 26), ("F2", 23)):
        assert len(outputs[cohort]["records"]) == 7 * n_grids

    # Verify full signed freeze passes
    if os.name == "nt" and not shutil.which("openssl"):
        monkeypatch.setenv("PATH", r"C:\Program Files\Git\usr\bin" + os.pathsep + os.environ["PATH"])
    private, public = signing.key_pair(tmp_path)
    ev.build_freeze_manifest(root)
    signing.sign(root, private)
    verified = ev.verify_freeze_manifest(root, public)
    assert verified["authorized_release"] is True
    assert p4.run.code_hash() == PIN


def test_clean_import_and_both_split_origins(tmp_path):
    for package in ("models", "flow_matching", "flow_matching/path"):
        folder = tmp_path / package
        folder.mkdir()
        (folder / "__init__.py").write_text("")
    (tmp_path / "models/flow_matching.py").write_text("""
class LatentFlow_CFG:
    def __init__(self, config, **kwargs):
        self.gene_latent_dim = config["gene_autoencoder"]["latent_dim"]
    def load_state_dict(self, state, strict):
        assert strict and "onco_embedder.weight" in state
        return [], []
    def to(self, device):
        return self
    def eval(self):
        return self
""")
    (tmp_path / "flow_matching/path/__init__.py").write_text("def AffineProbPath(scheduler): return scheduler")
    (tmp_path / "flow_matching/path/scheduler.py").write_text("class CondOTScheduler: pass")
    code = """
import sys
from pathlib import Path
import phase4_predict as p
assert not {"run", "metrics", "models", "manifest", "learning_curves"}.intersection(sys.modules)
import phase4_external_models as a
import torch
root = Path(sys.argv[1])
sys.path.append(str(root))
for split in range(2):
    vae = {"gene_input_proj.weight":torch.ones(4,1386), "latent_norm.weight":torch.ones(8),
           "transformer_encoder.layers.0.weight":torch.tensor([split])}
    flow = {"gene_autoencoder."+k:v for k,v in vae.items()}
    flow.update({"onco_embedder.weight": torch.zeros(2,29), "unconditional_embedding":torch.zeros(1,1536)})
    f, v = root / f"f{split}.pt", root / f"v{split}.pt"
    torch.save(flow,f)
    torch.save(vae,v)
    model, info = a.load_molf_split_bundle(f,v,root,"cpu", expected_flow_sha256=p.images.sha256(f),
                                          expected_vae_sha256=p.images.sha256(v))
    assert Path(sys.modules[type(model).__module__].__file__) == root / "models/flow_matching.py"
    assert Path(p.net.__file__).parent == p.P3
    assert p.run.code_hash() == sys.argv[2]
"""
    subprocess.run([sys.executable, "-B", "-c", code, str(tmp_path), PIN], cwd=HERE, check=True)


def test_attention_full_matrix_against_all_query_chunks():
    class Attention(torch.nn.Module):
        """Full spatial attention with four signed coordinate frames."""
        n_heads, d_head, n_frames, scale = 4, 8, 4, 8 ** -0.5

        def __init__(self):
            super().__init__()
            nn = torch.nn
            self.layernorm_qkv = nn.Sequential(nn.LayerNorm(32), nn.Linear(32, 96))
            self.edge_bias = nn.Linear(3, 4, bias=False)
            self.attn_dropout = nn.Dropout(0)
            self.W_output = nn.Linear(32, 32)

        def create_frame(self, delta, mask):
            assert mask is None
            signs = delta.new_tensor([[1, 1], [1, -1], [-1, 1], [-1, -1]])
            return (delta[:, None] * signs[None, :, None]).flatten(0, 1), None, None

        def forward(self, x, coords, pad_mask):
            assert x.shape == (1, 320, 32) and not torch.backends.cuda.matmul.allow_tf32
            q, k, v = self.layernorm_qkv(x).view(320, 3, 4, 8).permute(1, 2, 0, 3)
            scores = torch.einsum("hid,hjd->hij", q, k) * self.scale
            delta = coords[0, :, None] - coords[0, None, :]
            # The four signed linear terms cancel. The distance term remains.
            bias = self.edge_bias.weight[:, 2, None, None] * delta.norm(dim=-1)
            values = torch.einsum("hij,hjd->ihd", (scores + bias).softmax(-1), v)
            return self.W_output(values.reshape(1, 320, 32))

    original = Attention.forward
    errors = pem.attention_parity(Attention().eval())
    assert set(errors) == {"64", "128", "256"} and max(errors.values()) < 1e-5
    assert Attention.forward is original


def test_reverse_lookup_mask_and_token_collisions():
    tok = make_fake_stpath_tokenizer()
    tok.organ_tokenizer = SimpleNamespace(encode=lambda *a, **kw: 4)
    with pytest.raises(ValueError, match="reverse"):
        pem.check_stpath_tokens(tok, "Brain", "Visium")
    with pytest.raises(ValueError, match="mask"):
        pem.STPathAdapter(model=None, tokenizer=tok, vocabulary=["A"], token_ids=[2], mask_token=torch.ones(16))
    with pytest.raises(ValueError, match="Duplicate"):
        pem.build_stpath_vocab_index({"A": "E1", "B": "E2"}, {"E1": 2, "E2": 2}, ["A", "B"])


def test_seven_pins_precede_deserialization_and_frozen_guard(tmp_path, monkeypatch):
    ckpts, vocabs, pins = _write_fake_artifacts(tmp_path / "models")
    release = tmp_path / "release"
    release.mkdir()
    monkeypatch.setattr(torch, "load", lambda *a, **kw: pytest.fail("deserialization"))
    for key in pins:
        bad = {k: v for k, v in pins.items() if k != key}
        pem.configure(dict(molf={}, stpath={}, expected_sha256=bad))
        with pytest.raises(ValueError, match="seven"):
            pem._get_adapters()
    kwargs = dict(checkpoint_paths=ckpts, vocab_paths=vocabs, expected_sha256=pins,
                  encoder_weights=images.mock_weights())
    with pytest.raises(ValueError, match="overlapping"):
        pem.write_external_inventory(tmp_path / "models/ckpts", **kwargs)
    (release / ev.CONTROL[0]).touch()
    with pytest.raises(ValueError, match="Frozen"):
        pem.write_external_inventory(release, **kwargs)
    assert not (release / "external_specs").exists()


def test_pinned_reference_before_conversion():
    vocab = ["G0", "G1"]
    m, _, s, _ = _make_pair(vocab)
    assert not pem.verify_external_adapters(m, s, symbols=vocab)["log1p"]
    x = np.random.default_rng(0).normal(size=(4, 1536)).astype("f2").astype("f")
    meta = dict(target_transform="log1p", log_base="e", normalization="identity", decoder="linear",
                target_sha256="1"*64, decoder_sha256="2"*64, reference_code_sha256="3"*64)
    references = {}
    for split, bias in enumerate((0.1, 0.4)):
        noise = torch.randn((1, 4, 8), generator=torch.Generator().manual_seed(2025))[0, :, :1].numpy()
        references[str(split)] = ev._array_hash(x[:, :2] * 0.1 + 0.17 + noise * 0.05 + bias)
    xy = np.array([[0, 0], [20, 20], [50, 70], [100, 100]], np.float32)
    st = x[:, 2:4] * 0.1 + (xy[:, :1] * 0.005 + xy[:, 1:] * 0.002) + np.float32(0.12) + 0.5
    evidence = dict(molf=dict(meta, reference_sha256=references),
                    stpath=dict(meta, reference_sha256=ev._array_hash(st)))
    def check():
        return pem.verify_external_adapters(m, s, symbols=vocab, evidence=evidence,
                                            evidence_sha256=p4.digest(evidence))["log1p"]
    assert check()
    evidence["molf"]["reference_sha256"]["1"] = "0"*64
    assert not check()



def test_runtime_specs_and_drift(tmp_path, monkeypatch):
    ckpts, vocabs, pins = _write_fake_artifacts(tmp_path / "models")
    weights = {k: {"encoder": p4.digest(k)} for k in images.ENCODERS}
    symbols = ["G0", "G1", "G2"]
    runtime = dict(revisions=pins, device="cpu", settings=ev.PROTOCOL["prediction"],
                   adapter_sha256=images.sha256(pem.__file__), predictor_sha256=images.sha256(p4.__file__),
                   checks=dict.fromkeys(pem.REQUIRED_CHECK_KEYS, True), encoder_weights_sha256=weights,
                   tokens=dict(molf=symbols, stpath=symbols), unit_evidence={"test": 1},
                   unit_evidence_sha256=p4.digest({"test": 1}), attention_errors={"64": 0.0},
                   chunk_policy={"full_grid": True}, repositories={"code_sha256": "1"*64})
    m, _, s, _ = _make_pair(symbols)
    with pytest.raises(ValueError, match="Unverified adapter"):
        pem.verified_runtime(m, s, weights, (), symbols, "cpu")
    monkeypatch.setattr(pem, "verified_runtime", lambda *args: runtime)
    release = tmp_path / "release"
    kwargs = dict(checkpoint_paths=ckpts, vocab_paths=vocabs, expected_sha256=pins,
                  encoder_weights=weights, adapters={"molf": m, "stpath": s})
    inv = pem.write_external_inventory(release, **kwargs)
    assert inv["runtime"] == runtime
    for member in inv["members"]:
        assert p4.read(release, member["path"])["runtime"] == runtime
    with pytest.raises(ValueError, match="spec mismatch"):
        p4._check_specs(release, ev._members(inv, "external_models.json"), pins,
                        dict(runtime, device="cuda"), weights)
    runtime["revisions"] = dict(pins, stpath="0" * 64)
    with pytest.raises(ValueError, match="Runtime digest mismatch"):
        pem.write_external_inventory(tmp_path / "other", **kwargs)
    ckpts["stpath"].write_bytes(b"changed")
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        pem.write_external_inventory(tmp_path / "changed", **kwargs)

