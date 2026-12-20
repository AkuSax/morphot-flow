"""Candidate Midnight-12k encoder qualification, verification, and GCP pilot prep (s04).

IMPORTANT SCIENTIFIC & GOVERNANCE STATUS:
- ``Midnight-12k`` (``kaiko-ai/midnight``) is treated strictly as a **CANDIDATE** frozen
  encoder pending user/coordinator protocol approval — never permanently adopted here.
- Zero weights are auto-downloaded on import. ``download_midnight_checkpoint`` runs only
  when called explicitly with ``dry_run=False``.
- Zero RNA counts, outcomes, or private donor/sample/GSM identifiers are accessed or
  emitted into tracked summary artifacts.
"""
from __future__ import annotations

from collections import defaultdict
from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass
import hashlib
import json
import os
from pathlib import Path
import platform
import sys
import tempfile
import time
from typing import Any

import numpy as np

from phase2.production.features.benchmark_spec import (
    B1_PRIMARY_IPF_CTRL_TILES,
    B1_TOTAL_TILES,
)
from phase2.production.features.extractor import (
    INPUT_TILE_PX,
    MODEL_INPUT_PX,
    NATIVE_FOV_UM,
    NATIVE_UM_PER_PX,
    RESIZE_EFFECTIVE_UM_PER_PX,
    FrozenEncoderProtocol,
    _atomic_write_json,
    compare_extraction_reproducibility,
    extract_features_resumable,
    preprocess_tiles,
    verify_extracted_features,
)
from phase2.production.features.slide_probe import run_donor_disjoint_slide_probe
from phase2.production.types import sha256_hex, sha256_json

# ---------------------------------------------------------------------------
# Authoritative pinned candidate metadata
# Verified from:
# - local/phase2/b1-s01/encoders/hf_meta.json
# - local/phase2/b1-s01/encoders/kaiko-ai_midnight.README.md
# - local/phase2/b1-s01/encoders/midnight/config.json
# - phase2/validity/encoder/encoder-s01/REPORT.md
# ---------------------------------------------------------------------------

MIDNIGHT_REPO_ID = "kaiko-ai/midnight"
MIDNIGHT_REVISION = "adc6b15679c981cce6f9b018bbad09d16eeeda9f"
MIDNIGHT_CHECKPOINT_FILENAME = "model.safetensors"
MIDNIGHT_EXPECTED_BYTES = 4_546_005_432
MIDNIGHT_EXPECTED_SHA256 = "52c14f20386ca17c2af8a7bf32c31c352668a8fbf6aefc88d86be6eaa0c72ca1"
MIDNIGHT_LICENSE = "MIT"
MIDNIGHT_GATED = False
MIDNIGHT_EMBED_DIM = 3072
MIDNIGHT_HIDDEN_SIZE = 1536
MIDNIGHT_NUM_LAYERS = 40
MIDNIGHT_NUM_HEADS = 24
MIDNIGHT_PATCH_SIZE = 14
MIDNIGHT_NORMALIZE_MEAN = (0.5, 0.5, 0.5)
MIDNIGHT_NORMALIZE_STD = (0.5, 0.5, 0.5)
MIDNIGHT_TRAINING_SCALES_UM_PER_PX = (2.0, 1.0, 0.5, 0.25)
MIDNIGHT_CONFIG_TRANSFORMERS_VERSION = "4.43.4"
MIDNIGHT_SUPPORT_FILES = ("config.json", "README.md", MIDNIGHT_CHECKPOINT_FILENAME)


@dataclass(frozen=True)
class CandidateEncoderSpec:
    """Immutable pinned metadata for a candidate frozen pathology encoder."""

    encoder_id: str
    status: str
    repo_id: str
    revision: str
    filename: str
    expected_bytes: int
    expected_sha256: str
    license: str
    gated: bool
    architecture: str
    base_model: str
    hidden_size: int
    num_hidden_layers: int
    num_attention_heads: int
    patch_size: int
    embed_dim: int
    pooling: str
    preprocessing_strategy: str
    input_px: int
    model_px: int
    native_um_per_px: float
    effective_um_per_px: float
    fov_um: float
    normalize_mean: tuple[float, float, float]
    normalize_std: tuple[float, float, float]
    training_scales_um_per_px: tuple[float, ...]
    config_transformers_version: str
    citation: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


MIDNIGHT_CANDIDATE_SPEC = CandidateEncoderSpec(
    encoder_id="midnight-12k-candidate",
    status="candidate_only_not_final_protocol",
    repo_id=MIDNIGHT_REPO_ID,
    revision=MIDNIGHT_REVISION,
    filename=MIDNIGHT_CHECKPOINT_FILENAME,
    expected_bytes=MIDNIGHT_EXPECTED_BYTES,
    expected_sha256=MIDNIGHT_EXPECTED_SHA256,
    license=MIDNIGHT_LICENSE,
    gated=MIDNIGHT_GATED,
    architecture="Dinov2Model",
    base_model="facebook/dinov2-giant",
    hidden_size=MIDNIGHT_HIDDEN_SIZE,
    num_hidden_layers=MIDNIGHT_NUM_LAYERS,
    num_attention_heads=MIDNIGHT_NUM_HEADS,
    patch_size=MIDNIGHT_PATCH_SIZE,
    embed_dim=MIDNIGHT_EMBED_DIM,
    pooling="concat_cls_and_mean_patch_tokens",
    preprocessing_strategy="fov_preserving_resize_224",
    input_px=INPUT_TILE_PX,
    model_px=MODEL_INPUT_PX,
    native_um_per_px=NATIVE_UM_PER_PX,
    effective_um_per_px=RESIZE_EFFECTIVE_UM_PER_PX,
    fov_um=NATIVE_FOV_UM,
    normalize_mean=MIDNIGHT_NORMALIZE_MEAN,
    normalize_std=MIDNIGHT_NORMALIZE_STD,
    training_scales_um_per_px=MIDNIGHT_TRAINING_SCALES_UM_PER_PX,
    config_transformers_version=MIDNIGHT_CONFIG_TRANSFORMERS_VERSION,
    citation="arXiv:2504.05186",
)


def _sha256_file_stream(path: Path, chunk_bytes: int = 1 << 22) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(chunk_bytes), b""):
            h.update(block)
    return h.hexdigest()


def verify_checkpoint_integrity(
    weights_dir: str | Path,
    expected_sha256: str = MIDNIGHT_EXPECTED_SHA256,
    expected_bytes: int = MIDNIGHT_EXPECTED_BYTES,
    *,
    filename: str = MIDNIGHT_CHECKPOINT_FILENAME,
) -> dict[str, Any]:
    """Verify exact byte length and streaming SHA-256 of a checkpoint file."""
    target = Path(weights_dir) / filename
    expected_hex = expected_sha256.lower()
    if not target.is_file():
        return {
            "exists": False,
            "path": target.as_posix(),
            "filename": filename,
            "actual_bytes": 0,
            "expected_bytes": int(expected_bytes),
            "complete_pct": 0.0,
            "size_match": False,
            "actual_sha256": None,
            "expected_sha256": expected_hex,
            "sha256_match": False,
            "status": "missing",
            "passed": False,
        }

    actual_bytes = int(target.stat().st_size)
    complete_pct = round(100.0 * actual_bytes / expected_bytes, 4) if expected_bytes > 0 else 0.0
    size_match = actual_bytes == int(expected_bytes)
    actual_sha256 = _sha256_file_stream(target)
    sha256_match = actual_sha256.lower() == expected_hex

    if size_match and sha256_match:
        status = "verified"
    elif actual_bytes < int(expected_bytes):
        status = "partial"
    elif not size_match:
        status = "size_mismatch"
    else:
        status = "sha256_mismatch"

    return {
        "exists": True,
        "path": target.as_posix(),
        "filename": filename,
        "actual_bytes": actual_bytes,
        "expected_bytes": int(expected_bytes),
        "complete_pct": complete_pct,
        "size_match": size_match,
        "actual_sha256": actual_sha256,
        "expected_sha256": expected_hex,
        "sha256_match": sha256_match,
        "status": status,
        "passed": status == "verified",
    }


def download_midnight_checkpoint(
    dest_dir: str | Path,
    *,
    repo_id: str = MIDNIGHT_REPO_ID,
    revision: str = MIDNIGHT_REVISION,
    expected_sha256: str = MIDNIGHT_EXPECTED_SHA256,
    expected_bytes: int = MIDNIGHT_EXPECTED_BYTES,
    files: Sequence[str] = MIDNIGHT_SUPPORT_FILES,
    dry_run: bool = False,
) -> dict[str, Any]:
    """Download public ungated MIT Midnight-12k checkpoint via ``huggingface_hub``.

    Never invoked on module import. When ``dry_run=True``, returns the exact download
    plan and command without contacting the network or modifying disk.
    """
    dest = Path(dest_dir)
    cli_command = (
        f".\\run.ps1 python -c \"from phase2.production.features.midnight_pilot import "
        f"download_midnight_checkpoint; import json; print(json.dumps("
        f"download_midnight_checkpoint('{dest.as_posix()}', dry_run=False), indent=2))\""
    )
    plan: dict[str, Any] = {
        "repo_id": repo_id,
        "revision": revision,
        "license": MIDNIGHT_LICENSE,
        "gated": MIDNIGHT_GATED,
        "requires_new_license_acceptance": False,
        "dest_dir": dest.as_posix(),
        "files": list(files),
        "expected_bytes": int(expected_bytes),
        "expected_sha256": expected_sha256.lower(),
        "dry_run": bool(dry_run),
        "cli_command": cli_command,
    }
    if dry_run:
        plan["status"] = "dry_run_plan_only"
        plan["executed"] = False
        return plan

    from huggingface_hub import hf_hub_download

    dest.mkdir(parents=True, exist_ok=True)
    downloaded: list[str] = []
    for fname in files:
        local_path = hf_hub_download(
            repo_id=repo_id,
            filename=fname,
            revision=revision,
            local_dir=str(dest),
        )
        downloaded.append(Path(local_path).as_posix())

    integrity = verify_checkpoint_integrity(
        dest,
        expected_sha256=expected_sha256,
        expected_bytes=expected_bytes,
        filename=MIDNIGHT_CHECKPOINT_FILENAME,
    )
    if not integrity["passed"]:
        raise ValueError(
            f"Midnight-12k checkpoint integrity check failed after download: "
            f"status={integrity['status']} actual_bytes={integrity['actual_bytes']} "
            f"actual_sha256={integrity['actual_sha256']}"
        )

    plan["status"] = "downloaded_and_verified"
    plan["executed"] = True
    plan["downloaded_paths"] = downloaded
    plan["integrity"] = integrity
    return plan


def _get_memory_info_gb() -> dict[str, float | None]:
    try:
        import psutil

        vm = psutil.virtual_memory()
        return {
            "total_ram_gb": round(vm.total / (1024**3), 2),
            "available_ram_gb": round(vm.available / (1024**3), 2),
        }
    except Exception:
        return {"total_ram_gb": None, "available_ram_gb": None}


def _get_process_rss_mb() -> float | None:
    try:
        import psutil

        return round(psutil.Process(os.getpid()).memory_info().rss / (1024**2), 2)
    except Exception:
        return None


def _parse_version_tuple(version_str: str | None) -> tuple[int, ...] | None:
    if not version_str:
        return None
    parts: list[int] = []
    for token in version_str.split("+")[0].split("."):
        digits = "".join(ch for ch in token if ch.isdigit())
        if not digits:
            break
        parts.append(int(digits))
    return tuple(parts) if parts else None


def validate_inference_environment(*, require_cuda: bool = False) -> dict[str, Any]:
    """Inspect Python, PyTorch, Transformers, Hub, RAM, CUDA, and determinism flags."""
    modules: dict[str, str | None] = {}
    missing_required: list[str] = []
    missing_optional: list[str] = []

    for mod_name, is_required in (
        ("numpy", True),
        ("torch", True),
        ("transformers", True),
        ("huggingface_hub", True),
        ("safetensors", True),
        ("torchvision", False),
        ("PIL", False),
        ("tifffile", False),
        ("psutil", False),
    ):
        try:
            mod = __import__(mod_name)
            modules[mod_name] = getattr(mod, "__version__", "installed")
        except Exception:
            modules[mod_name] = None
            if is_required:
                missing_required.append(mod_name)
            else:
                missing_optional.append(mod_name)

    cuda_info: dict[str, Any] = {
        "available": False,
        "device_count": 0,
        "device_name": None,
        "total_vram_gb": None,
    }
    determinism: dict[str, Any] = {
        "torch_deterministic_algorithms_enabled": None,
        "cudnn_deterministic": None,
        "cudnn_benchmark": None,
    }

    if modules.get("torch") is not None:
        import torch

        cuda_avail = bool(torch.cuda.is_available())
        cuda_info["available"] = cuda_avail
        cuda_info["device_count"] = int(torch.cuda.device_count()) if cuda_avail else 0
        if cuda_avail:
            props = torch.cuda.get_device_properties(0)
            cuda_info["device_name"] = props.name
            cuda_info["total_vram_gb"] = round(props.total_memory / (1024**3), 2)

        determinism["torch_deterministic_algorithms_enabled"] = bool(
            torch.are_deterministic_algorithms_enabled()
        )
        if hasattr(torch.backends, "cudnn"):
            determinism["cudnn_deterministic"] = bool(torch.backends.cudnn.deterministic)
            determinism["cudnn_benchmark"] = bool(torch.backends.cudnn.benchmark)

    warnings: list[str] = []
    tf_ver = _parse_version_tuple(modules.get("transformers"))
    cfg_ver = _parse_version_tuple(MIDNIGHT_CONFIG_TRANSFORMERS_VERSION)
    if tf_ver is not None and cfg_ver is not None and tf_ver[0] > cfg_ver[0]:
        warnings.append(
            f"installed transformers {modules['transformers']} is a newer major version "
            f"than checkpoint config.json ({MIDNIGHT_CONFIG_TRANSFORMERS_VERSION}); verify "
            "AutoModel load parity during Wave 2 real-weight pilot."
        )
    if missing_optional and "tifffile" in missing_optional:
        warnings.append(
            "tifffile is not installed locally; needed for direct TIFF crop reading on real slides "
            "(or verify PIL/openslide alternative)."
        )

    issues: list[str] = []
    if missing_required:
        issues.append(f"missing_required_packages:{','.join(missing_required)}")
    if require_cuda and not cuda_info["available"]:
        issues.append("cuda_required_but_unavailable")

    return {
        "passed": len(issues) == 0,
        "issues": issues,
        "warnings": warnings,
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "cpu_count": int(os.cpu_count() or 1),
        "memory": _get_memory_info_gb(),
        "packages": modules,
        "missing_required": missing_required,
        "missing_optional": missing_optional,
        "cuda": cuda_info,
        "determinism": determinism,
        "checkpoint_config_transformers_version": MIDNIGHT_CONFIG_TRANSFORMERS_VERSION,
    }


def _configure_torch_determinism(deterministic: bool, num_threads: int | None = None) -> None:
    import torch

    if num_threads is not None and num_threads > 0:
        torch.set_num_threads(int(num_threads))
    if deterministic:
        torch.use_deterministic_algorithms(True, warn_only=True)
        if hasattr(torch.backends, "cudnn"):
            torch.backends.cudnn.benchmark = False
            torch.backends.cudnn.deterministic = True


def _resolve_torch_device(device: str) -> str:
    import torch

    if device == "auto":
        return "cuda" if torch.cuda.is_available() else "cpu"
    return device


class MidnightFrozenEncoder:
    """Candidate Midnight-12k frozen encoder implementing ``FrozenEncoderProtocol``.

    Expects ``preprocess_tiles(..., strategy='fov_preserving_resize_224',
    normalize_mean=(0.5, 0.5, 0.5), normalize_std=(0.5, 0.5, 0.5))`` output of shape
    ``[B, 224, 224, 3]`` and emits ``[B, embed_dim]`` float32 ``[CLS, mean patch tokens]``.
    """

    def __init__(
        self,
        weights_dir: str | Path | None = None,
        *,
        expected_sha256: str = MIDNIGHT_EXPECTED_SHA256,
        expected_bytes: int = MIDNIGHT_EXPECTED_BYTES,
        device: str = "auto",
        num_threads: int | None = None,
        verify_integrity: bool = True,
        deterministic: bool = True,
        encoder_id: str = MIDNIGHT_CANDIDATE_SPEC.encoder_id,
        embed_dim: int = MIDNIGHT_EMBED_DIM,
        _model: Any | None = None,
        _checkpoint_sha256: str | None = None,
    ) -> None:
        import torch

        self._torch = torch
        self.encoder_id = encoder_id
        self.embed_dim = int(embed_dim)
        self.device = _resolve_torch_device(device)
        self.deterministic = bool(deterministic)
        _configure_torch_determinism(self.deterministic, num_threads=num_threads)

        if _model is not None:
            self.model = _model
            self.checkpoint_sha256 = _checkpoint_sha256 or "synthetic-pytorch-module"
            self.weights_dir: str | None = None
            self.integrity_report: dict[str, Any] | None = None
        else:
            if weights_dir is None:
                raise ValueError("weights_dir is required unless using MidnightFrozenEncoder.from_model()")
            wpath = Path(weights_dir)
            if verify_integrity:
                report = verify_checkpoint_integrity(
                    wpath,
                    expected_sha256=expected_sha256,
                    expected_bytes=expected_bytes,
                )
                self.integrity_report = report
                if not report["passed"]:
                    raise ValueError(
                        f"checkpoint verification failed for {wpath.as_posix()}: "
                        f"status={report['status']} actual_bytes={report['actual_bytes']} "
                        f"expected_bytes={report['expected_bytes']}"
                    )
                self.checkpoint_sha256 = str(report["actual_sha256"])
            else:
                self.integrity_report = None
                self.checkpoint_sha256 = expected_sha256.lower()

            from transformers import AutoModel

            self.model = AutoModel.from_pretrained(str(wpath))
            self.weights_dir = wpath.as_posix()

        self.model.to(self.device)
        self.model.eval()
        for param in self.model.parameters():
            param.requires_grad_(False)
        self.n_parameters = int(sum(p.numel() for p in self.model.parameters()))
        self.all_params_frozen = bool(all(not p.requires_grad for p in self.model.parameters()))

    @classmethod
    def from_model(
        cls,
        model: Any,
        *,
        checkpoint_sha256: str,
        embed_dim: int,
        encoder_id: str = "midnight-wrapper-test",
        device: str = "cpu",
        deterministic: bool = True,
    ) -> MidnightFrozenEncoder:
        """Wrap an already-instantiated PyTorch ViT/DINOv2-compatible module."""
        return cls(
            weights_dir=None,
            device=device,
            verify_integrity=False,
            deterministic=deterministic,
            encoder_id=encoder_id,
            embed_dim=embed_dim,
            _model=model,
            _checkpoint_sha256=checkpoint_sha256,
        )

    def encode_batch(self, preprocessed_tiles: np.ndarray) -> np.ndarray:
        """Encode ``[B, 224, 224, 3]`` float32 tiles into ``[B, embed_dim]`` float32."""
        arr = np.asarray(preprocessed_tiles)
        if arr.ndim != 4 or arr.shape[1:] != (MODEL_INPUT_PX, MODEL_INPUT_PX, 3):
            raise ValueError(
                f"expected preprocessed batch shape [B, {MODEL_INPUT_PX}, {MODEL_INPUT_PX}, 3], "
                f"got {arr.shape}"
            )
        if not np.isfinite(arr).all():
            raise ValueError("preprocessed_tiles contains non-finite values")

        torch = self._torch
        x = torch.from_numpy(np.ascontiguousarray(arr, dtype=np.float32)).permute(0, 3, 1, 2)
        x = x.to(self.device)
        with torch.inference_mode():
            outputs = self.model(pixel_values=x)
            hidden = outputs.last_hidden_state if hasattr(outputs, "last_hidden_state") else outputs
            if hidden.ndim != 3 or hidden.shape[1] < 2:
                raise ValueError(
                    f"expected last_hidden_state [B, 1+patches, H], got {tuple(hidden.shape)}"
                )
            cls_tok = hidden[:, 0, :]
            patch_mean = hidden[:, 1:, :].mean(dim=1)
            emb = torch.cat([cls_tok, patch_mean], dim=-1)
            out = emb.detach().to("cpu", dtype=torch.float32).numpy()

        if out.shape != (arr.shape[0], self.embed_dim):
            raise ValueError(
                f"encoder output shape {out.shape} != expected {(arr.shape[0], self.embed_dim)}"
            )
        return out


class _TinyViTBackbone:
    """Factory wrapper creating a tiny DINOv2-interface-compatible PyTorch nn.Module."""

    @staticmethod
    def build(hidden_size: int = 16, patch_size: int = 32, seed: int = 20261220) -> Any:
        import torch
        import torch.nn as nn

        class _BackboneOutput:
            def __init__(self, last_hidden_state: torch.Tensor) -> None:
                self.last_hidden_state = last_hidden_state

        class _TinyDinov2Like(nn.Module):
            def __init__(self) -> None:
                super().__init__()
                gen = torch.Generator(device="cpu").manual_seed(int(seed))
                self.patch_embed = nn.Conv2d(
                    in_channels=3,
                    out_channels=hidden_size,
                    kernel_size=patch_size,
                    stride=patch_size,
                    bias=True,
                )
                self.cls_token = nn.Parameter(
                    torch.randn(1, 1, hidden_size, generator=gen) * 0.02
                )
                self.norm = nn.LayerNorm(hidden_size)
                self.proj = nn.Linear(hidden_size, hidden_size)
                self.act = nn.GELU()

                with torch.no_grad():
                    self.patch_embed.weight.copy_(
                        torch.randn(self.patch_embed.weight.shape, generator=gen) * 0.15
                    )
                    self.patch_embed.bias.zero_()
                    self.proj.weight.copy_(
                        torch.randn(self.proj.weight.shape, generator=gen) * 0.25
                    )
                    self.proj.bias.zero_()

            def forward(self, pixel_values: torch.Tensor) -> _BackboneOutput:
                # pixel_values: [B, 3, 224, 224]
                patches = self.patch_embed(pixel_values)  # [B, H, Gh, Gw]
                tokens = patches.flatten(2).transpose(1, 2)  # [B, Np, H]
                cls = self.cls_token.expand(tokens.shape[0], -1, -1)
                seq = torch.cat([cls, tokens], dim=1)
                # Pointwise MLP + LayerNorm guarantees strict batch-size invariance.
                seq = self.norm(seq)
                seq = seq + self.act(self.proj(seq))
                return _BackboneOutput(seq)

        return _TinyDinov2Like()


class TinyPyTorchFrozenEncoder(MidnightFrozenEncoder):
    """Lightweight deterministic PyTorch ViT/DINOv2-compatible encoder for offline smoke tests.

    Exercises the exact ``MidnightFrozenEncoder`` code path (``eval()``, ``requires_grad_(False)``,
    ``torch.inference_mode()``, determinism flags, ``[CLS, mean patch tokens]`` pooling) without
    downloading the 4.55 GB Midnight-12k checkpoint.
    """

    def __init__(
        self,
        *,
        embed_dim: int = 32,
        patch_size: int = 32,
        seed: int = 20261220,
        device: str = "cpu",
        encoder_id: str = "tiny-pytorch-dinov2-smoke-v1",
    ) -> None:
        if embed_dim <= 0 or embed_dim % 2 != 0:
            raise ValueError("embed_dim must be a positive even integer")
        if MODEL_INPUT_PX % patch_size != 0:
            raise ValueError(f"patch_size {patch_size} must divide {MODEL_INPUT_PX}")
        hidden_size = embed_dim // 2
        model = _TinyViTBackbone.build(hidden_size=hidden_size, patch_size=patch_size, seed=seed)
        ckpt_sha = sha256_json(
            {
                "encoder_id": encoder_id,
                "hidden_size": hidden_size,
                "patch_size": patch_size,
                "seed": int(seed),
            }
        )
        super().__init__(
            weights_dir=None,
            device=device,
            verify_integrity=False,
            deterministic=True,
            encoder_id=encoder_id,
            embed_dim=embed_dim,
            _model=model,
            _checkpoint_sha256=ckpt_sha,
        )
        self.hidden_size = hidden_size
        self.patch_size = patch_size
        self.seed = int(seed)


def select_batch_size(
    device: str = "cpu",
    available_mem_gb: float | None = None,
    *,
    embed_dim: int = MIDNIGHT_EMBED_DIM,
    precision: str = "float32",
) -> dict[str, Any]:
    """Deterministically select a conservative inference batch size from device memory."""
    if available_mem_gb is None:
        mem_info = _get_memory_info_gb()
        if device == "cuda":
            try:
                import torch

                if torch.cuda.is_available():
                    props = torch.cuda.get_device_properties(0)
                    available_mem_gb = float(props.total_memory / (1024**3))
            except Exception:
                available_mem_gb = None
        else:
            available_mem_gb = mem_info.get("available_ram_gb")
    mem_gb = float(available_mem_gb) if available_mem_gb is not None else 8.0

    # Conservative activation footprint estimate per tile for ViT-G/14 @ 224x224.
    bytes_per_elem = 2 if precision == "float16" else 4
    est_model_gb = 4.6 if embed_dim >= 3000 else 0.5
    est_per_tile_gb = (0.18 if device == "cuda" else 0.08) * (bytes_per_elem / 4.0)
    headroom_gb = max(0.5, mem_gb - est_model_gb - 2.0)

    if device == "cuda":
        if mem_gb >= 60.0:
            bs = 128
        elif mem_gb >= 32.0:
            bs = 64
        elif mem_gb >= 20.0:
            bs = 32
        elif mem_gb >= 12.0:
            bs = 16
        else:
            bs = 8
    else:
        if headroom_gb >= 32.0:
            bs = 32
        elif headroom_gb >= 12.0:
            bs = 16
        elif headroom_gb >= 4.0:
            bs = 8
        else:
            bs = 4

    est_peak_gb = round(est_model_gb + bs * est_per_tile_gb, 2)
    return {
        "batch_size": int(bs),
        "device": device,
        "available_mem_gb": round(mem_gb, 2),
        "precision": precision,
        "estimated_model_gb": round(est_model_gb, 2),
        "estimated_peak_gb": est_peak_gb,
        "rationale": f"{device} with {mem_gb:.1f} GB available ({precision}) -> batch_size={bs}",
    }


def _cosine_stats(a: np.ndarray, b: np.ndarray) -> dict[str, float]:
    af = np.asarray(a, dtype=np.float64)
    bf = np.asarray(b, dtype=np.float64)
    na = np.linalg.norm(af, axis=1)
    nb = np.linalg.norm(bf, axis=1)
    denom = na * nb
    cos = np.where(denom > 1e-12, np.sum(af * bf, axis=1) / np.where(denom > 1e-12, denom, 1.0), 1.0)
    return {
        "mean_cosine": float(np.mean(cos)),
        "min_cosine": float(np.min(cos)),
        "max_abs_diff": float(np.max(np.abs(af - bf))),
    }


def run_encoder_qualification_benchmark(
    tiles: np.ndarray,
    row_ids: Sequence[str] | np.ndarray,
    slide_ids: Sequence[str] | np.ndarray,
    donor_ids: Sequence[str] | np.ndarray,
    encoder: FrozenEncoderProtocol,
    out_dir: str | Path,
    *,
    batch_sizes: tuple[int, int] = (4, 16),
    strategy: str = "fov_preserving_resize_224",
    precision: str = "float32",
    n_probe_permutations: int = 49,
    seed: int = 20261220,
    atol: float = 1e-4,
    min_cosine_threshold: float = 0.9999,
) -> dict[str, Any]:
    """Run complete offline/pilot encoder qualification benchmark and write provenance JSON."""
    bs_small, bs_large = int(batch_sizes[0]), int(batch_sizes[1])
    if bs_small <= 0 or bs_large <= 0:
        raise ValueError("batch_sizes must be positive integers")

    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    rids = [str(r) for r in row_ids]
    n_tiles = len(rids)

    # Untimed warmup on 2 tiles so first-call kernel/allocator overhead does not skew throughput.
    warmup_prepped, _ = preprocess_tiles(tiles[: min(2, n_tiles)], strategy=strategy)
    _ = encoder.encode_batch(warmup_prepped)

    rss_before = _get_process_rss_mb()
    cuda_peak_mb: float | None = None
    has_cuda = False
    try:
        import torch

        if torch.cuda.is_available():
            has_cuda = True
            torch.cuda.reset_peak_memory_stats()
    except Exception:
        has_cuda = False

    # Pass A (batch_sizes[0]) — timed resumable extraction
    t0 = time.perf_counter()
    feats_a, rids_a, man_a = extract_features_resumable(
        tiles,
        rids,
        encoder,
        out_path / f"pass_a_bs{bs_small}",
        strategy=strategy,
        batch_size=bs_small,
        precision=precision,
    )
    elapsed_a = time.perf_counter() - t0
    assert man_a is not None

    # Pass B (batch_sizes[0]) — repeated inference reproducibility
    t1 = time.perf_counter()
    feats_b, rids_b, man_b = extract_features_resumable(
        tiles,
        rids,
        encoder,
        out_path / f"pass_b_bs{bs_small}",
        strategy=strategy,
        batch_size=bs_small,
        precision=precision,
    )
    elapsed_b = time.perf_counter() - t1
    assert man_b is not None

    # Batch-size invariance (batch_sizes[1])
    t2 = time.perf_counter()
    feats_lg, rids_lg, man_lg = extract_features_resumable(
        tiles,
        rids,
        encoder,
        out_path / f"pass_c_bs{bs_large}",
        strategy=strategy,
        batch_size=bs_large,
        precision=precision,
    )
    elapsed_lg = time.perf_counter() - t2
    assert man_lg is not None

    # Resumable interruption test (1 chunk then resume)
    resume_dir = out_path / f"resume_check_bs{bs_small}"
    _, _, partial_man = extract_features_resumable(
        tiles,
        rids,
        encoder,
        resume_dir,
        strategy=strategy,
        batch_size=bs_small,
        precision=precision,
        max_chunks_this_call=1,
    )
    feats_res, rids_res, man_res = extract_features_resumable(
        tiles,
        rids,
        encoder,
        resume_dir,
        strategy=strategy,
        batch_size=bs_small,
        precision=precision,
    )
    assert man_res is not None

    rss_after = _get_process_rss_mb()
    if has_cuda:
        import torch

        cuda_peak_mb = round(torch.cuda.max_memory_allocated() / (1024**2), 2)

    # Physical-scale preprocessing sensitivity: fov_preserving_resize_224 vs center_crop_224
    rz_prepped, rz_geom = preprocess_tiles(tiles, strategy="fov_preserving_resize_224")
    cr_prepped, cr_geom = preprocess_tiles(tiles, strategy="center_crop_224")
    emb_rz = encoder.encode_batch(rz_prepped)
    emb_cr = encoder.encode_batch(cr_prepped)
    scale_sensitivity = {
        "primary_strategy": rz_geom.to_dict(),
        "comparison_strategy": cr_geom.to_dict(),
        "embedding_diff": _cosine_stats(emb_rz, emb_cr),
        "area_discarded_by_crop_pct": round(100.0 * cr_geom.area_discarded_fraction, 2),
    }

    repro_repeat = compare_extraction_reproducibility(
        feats_a, rids_a, feats_b, rids_b, atol=atol, min_cosine_threshold=min_cosine_threshold
    )
    repro_batch = compare_extraction_reproducibility(
        feats_a, rids_a, feats_lg, rids_lg, atol=atol, min_cosine_threshold=min_cosine_threshold
    )
    repro_resume = compare_extraction_reproducibility(
        feats_a, rids_a, feats_res, rids_res, atol=atol, min_cosine_threshold=min_cosine_threshold
    )
    integrity = verify_extracted_features(
        feats_a,
        rids_a,
        rids,
        expected_dim=encoder.embed_dim,
        expected_sha256=man_a.embeddings_sha256,
    )
    slide_probe = run_donor_disjoint_slide_probe(
        feats_a,
        slide_ids,
        donor_ids,
        n_permutations=n_probe_permutations,
        seed=seed,
    )

    best_elapsed = min(elapsed_a, elapsed_lg)
    throughput_bs_small = n_tiles / elapsed_a if elapsed_a > 0 else 0.0
    throughput_bs_large = n_tiles / elapsed_lg if elapsed_lg > 0 else 0.0
    all_gates_passed = bool(
        repro_repeat["passed"]
        and repro_batch["passed"]
        and repro_resume["passed"]
        and integrity["passed"]
        and partial_man is None
    )

    result: dict[str, Any] = {
        "schema": "s04.encoder_qualification_benchmark.v1",
        "execution_context": "synthetic_or_pilot",
        "uses_rna": False,
        "encoder_id": encoder.encoder_id,
        "checkpoint_sha256": encoder.checkpoint_sha256,
        "embed_dim": int(encoder.embed_dim),
        "n_tiles": int(n_tiles),
        "precision": precision,
        "strategy": strategy,
        "batch_sizes_tested": [bs_small, bs_large],
        "throughput": {
            f"batch_{bs_small}_wall_s": round(elapsed_a, 4),
            f"batch_{bs_small}_tiles_per_s": round(throughput_bs_small, 3),
            f"batch_{bs_small}_repeat_wall_s": round(elapsed_b, 4),
            f"batch_{bs_large}_wall_s": round(elapsed_lg, 4),
            f"batch_{bs_large}_tiles_per_s": round(throughput_bs_large, 3),
            "best_tiles_per_s": round(n_tiles / best_elapsed, 3) if best_elapsed > 0 else 0.0,
        },
        "memory": {
            "rss_before_mb": rss_before,
            "rss_after_mb": rss_after,
            "rss_delta_mb": (
                round(rss_after - rss_before, 2)
                if (rss_before is not None and rss_after is not None)
                else None
            ),
            "cuda_peak_allocated_mb": cuda_peak_mb,
        },
        "checks": {
            "repeated_inference_reproducibility": repro_repeat,
            "batch_size_invariance": repro_batch,
            "resumable_interruption_verified": {
                "interrupted_manifest_was_none": partial_man is None,
                **repro_resume,
            },
            "feature_integrity_and_collapse": integrity,
            "preprocessing_scale_sensitivity": scale_sensitivity,
            "donor_disjoint_slide_probe": slide_probe,
        },
        "provenance_manifest": man_a.to_dict(),
        "all_gates_passed": all_gates_passed,
    }
    _atomic_write_json(out_path / "qualification_benchmark.json", result)
    return result


def project_extraction_costs(
    measured_tiles_per_s_cpu: float | None = None,
    *,
    primary_tiles: int = B1_PRIMARY_IPF_CTRL_TILES,
    all_tiles: int = B1_TOTAL_TILES,
    pilot_tiles: int = 512,
    measured_cpu_threads: int = 16,
    measured_tiles_per_s_vm80: float = 2.066,
) -> dict[str, Any]:
    """Project runtime and USD cost across local CPU and GCP CPU/GPU SKUs.

    Clearly distinguishes ``measured_extrapolation`` (based on ``encoder-s01`` VM 80-thread
    benchmark or caller-provided local CPU throughput) from ``assumption_pending_pilot``
    for GPU SKUs where real Midnight-12k throughput has not yet been measured.
    """
    local_rate = (
        float(measured_tiles_per_s_cpu)
        if (measured_tiles_per_s_cpu is not None and measured_tiles_per_s_cpu > 0)
        else round(measured_tiles_per_s_vm80 * (measured_cpu_threads / 80.0), 3)
    )
    local_basis = (
        "measured_extrapolation"
        if (measured_tiles_per_s_cpu is not None and measured_tiles_per_s_cpu > 0)
        else "scaled_assumption_from_vm80"
    )

    sku_specs = [
        {
            "profile": f"local_{measured_cpu_threads}_cpu",
            "hardware": f"Local {measured_cpu_threads}-thread CPU",
            "tiles_per_s": local_rate,
            "usd_per_hour": 0.0,
            "basis": local_basis,
        },
        {
            "profile": "gcp_n2_standard_80_cpu",
            "hardware": "GCP n2-standard-80 (80 vCPU, CPU-only)",
            "tiles_per_s": float(measured_tiles_per_s_vm80),
            "usd_per_hour": 3.88,
            "basis": "measured_extrapolation_encoder_s01",
        },
        {
            "profile": "gcp_c2_standard_60_cpu",
            "hardware": "GCP c2-standard-60 (60 vCPU, compute-optimized)",
            "tiles_per_s": round(measured_tiles_per_s_vm80 * 0.85, 3),
            "usd_per_hour": 3.13,
            "basis": "scaled_assumption_from_vm80",
        },
        {
            "profile": "gcp_t4_n1_standard_4",
            "hardware": "GCP n1-standard-4 + 1x NVIDIA T4 (16 GB)",
            "tiles_per_s": 22.0,
            "usd_per_hour": 0.54,
            "basis": "assumption_pending_pilot",
        },
        {
            "profile": "gcp_l4_g2_standard_4",
            "hardware": "GCP g2-standard-4 + 1x NVIDIA L4 (24 GB)",
            "tiles_per_s": 45.0,
            "usd_per_hour": 0.71,
            "basis": "assumption_pending_pilot",
        },
        {
            "profile": "gcp_a100_a2_highgpu_1g",
            "hardware": "GCP a2-highgpu-1g + 1x NVIDIA A100 (40 GB)",
            "tiles_per_s": 110.0,
            "usd_per_hour": 3.67,
            "basis": "assumption_pending_pilot",
        },
    ]

    projections: list[dict[str, Any]] = []
    for sp in sku_specs:
        rate = float(sp["tiles_per_s"])
        usd_hr = float(sp["usd_per_hour"])
        entry: dict[str, Any] = {
            "profile": sp["profile"],
            "hardware": sp["hardware"],
            "tiles_per_s": rate,
            "usd_per_hour": usd_hr,
            "basis": sp["basis"],
        }
        for label, count in (
            ("pilot", int(pilot_tiles)),
            ("primary", int(primary_tiles)),
            ("all", int(all_tiles)),
        ):
            seconds = count / rate if rate > 0 else float("inf")
            hours = seconds / 3600.0
            entry[f"{label}_tiles"] = count
            entry[f"{label}_minutes"] = round(seconds / 60.0, 2)
            entry[f"{label}_hours"] = round(hours, 3)
            entry[f"{label}_usd_est"] = round(hours * usd_hr, 2)
        projections.append(entry)

    return {
        "schema": "s04.extraction_cost_projection.v1",
        "primary_tiles": int(primary_tiles),
        "all_tiles": int(all_tiles),
        "pilot_tiles": int(pilot_tiles),
        "pricing_note": (
            "On-demand GCP us-central1 approximate list rates; exclude egress/disk overhead. "
            "GPU tiles/s values are assumptions until a real-weight pilot runs."
        ),
        "projections": projections,
    }


def _deterministic_select(items: list[str], k: int, seed: int, tag: str) -> list[str]:
    if k <= 0 or not items:
        return []
    ranked = sorted(
        items,
        key=lambda val: hashlib.sha256(f"{seed}:{tag}:{val}".encode("utf-8")).hexdigest(),
    )
    return ranked[: min(k, len(ranked))]


def build_real_image_pilot_manifest(
    b1_manifest_path: str | Path,
    b1_run1_dir: str | Path,
    *,
    tiles_per_tma: int = 16,
    seed: int = 20261220,
    b1_inputs_dir: str | Path | None = None,
) -> dict[str, Any]:
    """Build a deterministic, outcome-free, real-image-only pilot manifest across TMA1–4.

    Reads ONLY ``manifest.json`` and ``run1/<sample>/row_ids.txt``; never opens RNA matrices
    or outcome files. Returns:
    - ``public_summary``: strictly anonymized counts safe for tracked reports under ``phase2/``.
    - ``private_execution_plan``: relative TIFF paths and ``row_ids`` for local scratch ONLY.
    """
    mpath = Path(b1_manifest_path)
    rdir = Path(b1_run1_dir)
    idir = Path(b1_inputs_dir) if b1_inputs_dir is not None else (mpath.parent / "inputs")
    manifest = json.loads(mpath.read_text(encoding="utf-8"))

    by_tma_available: dict[str, list[dict[str, Any]]] = defaultdict(list)
    by_tma_total: dict[str, int] = defaultdict(int)
    by_tma_he_present: dict[str, int] = defaultdict(int)
    by_tma_row_ids_present: dict[str, int] = defaultdict(int)

    for entry in manifest.get("samples", []):
        tma = f"TMA{entry['tma']}"
        by_tma_total[tma] += 1
        sample_id = str(entry["sample"])
        he_name = str(entry["files"]["he"]["name"])
        he_path = idir / sample_id / he_name
        row_ids_path = rdir / sample_id / "row_ids.txt"
        he_ok = he_path.is_file() and he_path.stat().st_size > 0
        rid_ok = row_ids_path.is_file() and row_ids_path.stat().st_size > 0
        if he_ok:
            by_tma_he_present[tma] += 1
        if rid_ok:
            by_tma_row_ids_present[tma] += 1
        if he_ok and rid_ok:
            rows = [
                line.strip()
                for line in row_ids_path.read_text(encoding="utf-8").splitlines()
                if line.strip()
            ]
            if rows:
                by_tma_available[tma].append(
                    {
                        "sample_id": sample_id,
                        "he_rel_path": he_path.as_posix(),
                        "row_ids_rel_path": row_ids_path.as_posix(),
                        "row_ids": rows,
                    }
                )

    selected_items: list[dict[str, Any]] = []
    tma_selection_summary: dict[str, dict[str, int]] = {}
    for tma in sorted(by_tma_total.keys()):
        avail = sorted(by_tma_available.get(tma, []), key=lambda x: x["sample_id"])
        total_for_tma = 0
        if avail:
            # Spread tiles deterministically across available samples on this TMA.
            per_sample_quota = max(1, (tiles_per_tma + len(avail) - 1) // len(avail))
            remaining = int(tiles_per_tma)
            for s_idx, rec in enumerate(avail):
                if remaining <= 0:
                    break
                take = min(per_sample_quota, remaining)
                chosen = _deterministic_select(rec["row_ids"], take, seed, f"{tma}:{s_idx}")
                if chosen:
                    selected_items.append(
                        {
                            "tma": tma,
                            "sample_id": rec["sample_id"],
                            "he_path": rec["he_rel_path"],
                            "n_tiles": len(chosen),
                            "row_ids": chosen,
                        }
                    )
                    total_for_tma += len(chosen)
                    remaining -= len(chosen)

        tma_selection_summary[tma] = {
            "total_samples": int(by_tma_total[tma]),
            "he_tiff_present": int(by_tma_he_present[tma]),
            "row_ids_present": int(by_tma_row_ids_present[tma]),
            "ready_samples": len(avail),
            "selected_tiles": total_for_tma,
        }

    total_selected = sum(v["selected_tiles"] for v in tma_selection_summary.values())
    plan_digest = sha256_json(
        [
            {"tma": it["tma"], "n_tiles": it["n_tiles"], "row_ids_sha256": sha256_json(it["row_ids"])}
            for it in selected_items
        ]
    )

    return {
        "public_summary": {
            "schema": "s04.real_image_pilot_summary.v1",
            "uses_rna": False,
            "contains_private_ids": False,
            "seed": int(seed),
            "tiles_per_tma_requested": int(tiles_per_tma),
            "total_selected_tiles": int(total_selected),
            "tma_coverage": tma_selection_summary,
            "all_four_tmas_covered": all(
                tma_selection_summary.get(f"TMA{i}", {}).get("selected_tiles", 0) > 0
                for i in (1, 2, 3, 4)
            ),
            "plan_sha256": plan_digest,
        },
        "private_execution_plan": {
            "schema": "s04.real_image_pilot_private_plan.v1",
            "do_not_commit": True,
            "uses_rna": False,
            "seed": int(seed),
            "total_selected_tiles": int(total_selected),
            "plan_sha256": plan_digest,
            "entries": selected_items,
        },
    }


def write_pilot_plan_to_scratch(
    manifest_bundle: Mapping[str, Any],
    scratch_dir: str | Path,
) -> tuple[Path, Path]:
    """Write public summary and private local-only plan atomically to scratch."""
    out = Path(scratch_dir)
    out.mkdir(parents=True, exist_ok=True)
    pub_path = out / "real_image_pilot_public_summary.json"
    priv_path = out / "real_image_pilot_private_plan.json"
    _atomic_write_json(pub_path, manifest_bundle["public_summary"])
    _atomic_write_json(priv_path, manifest_bundle["private_execution_plan"])
    return pub_path, priv_path
