"""Secondary frozen-encoder panel: registry, access-aware loader and SHA-256 verification.

Registry values are taken from each model's Hugging Face model card (README and the repository
files that the card points to) and from the HF model API (revision commit hash and LFS SHA-256 of
the checkpoint). Any value that could not be read from a card is the literal string
``"unverified"``; an unpinned revision is ``"unpinned"``. Unverified values are never guessed.

``load_encoder`` refuses to build an encoder whose fields required for inference are unverified,
and it verifies the checkpoint SHA-256 after download. Gated repositories take a read token from a
file. The token is read only inside :func:`_read_token`, is passed to ``huggingface_hub`` and is
never stored, logged or included in an error message.

The protocol is :class:`phase2.production.features.extractor.FrozenEncoderProtocol`. Loaded
encoders accept preprocessed ``[B, 224, 224, 3]`` float32 tiles (see :meth:`LoadedEncoder.preprocess`)
and return ``[B, embed_dim]`` float32 embeddings.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, field
import hashlib
from pathlib import Path
from typing import Any

import numpy as np

from phase2.production.features.extractor import (
    MODEL_INPUT_PX,
    preprocess_tiles,
)

UNVERIFIED = "unverified"
UNPINNED = "unpinned"

PRIMARY = "primary"
SECONDARY = "secondary"
NEGATIVE_CONTROL = "negative_control"

# Pooling modes that the loader knows how to apply to ``forward`` tokens.
POOLING_CLS = "cls"
POOLING_CLS_MEAN_PATCH = "concat_cls_mean_patch"
POOLING_CLS_MEAN_PATCH_SKIP_4_REGISTERS = "concat_cls_mean_patch_skip_4_registers"
KNOWN_POOLING_MODES = (POOLING_CLS, POOLING_CLS_MEAN_PATCH, POOLING_CLS_MEAN_PATCH_SKIP_4_REGISTERS)

# Required for loading. A spec with any of these unverified (or an unpinned revision) is rejected.
LOAD_REQUIRED_FIELDS = (
    "revision",
    "checkpoint_sha256",
    "input_px",
    "normalize_mean",
    "normalize_std",
    "embed_dim",
    "pooling_mode",
)

ALL_SPEC_FIELDS = (
    "name",
    "hf_repo",
    "revision",
    "checkpoint_file",
    "checkpoint_sha256",
    "checkpoint_bytes",
    "license",
    "gated",
    "gate_kind",
    "loader",
    "architecture",
    "timm_model_name",
    "timm_kwargs",
    "input_px",
    "card_preprocessing",
    "normalize_mean",
    "normalize_std",
    "recommended_um_per_px",
    "embed_dim",
    "pooling",
    "pooling_mode",
    "role",
    "card_url",
    "notes",
)


class EncoderAccessPendingError(RuntimeError):
    """A gated repository returned HTTP 401 or 403: access approval is pending or was not granted."""


class EncoderAccessError(RuntimeError):
    """A gated repository was requested without a token file, or the token file is unusable."""


class UnverifiedSpecError(ValueError):
    """The registry entry has unverified or unpinned fields that are required for loading."""


class CheckpointIntegrityError(RuntimeError):
    """The downloaded checkpoint does not match the SHA-256 and size pinned from the HF API."""


@dataclass(frozen=True)
class EncoderSpec:
    name: str
    hf_repo: str
    revision: str
    checkpoint_file: str
    checkpoint_sha256: str
    checkpoint_bytes: Any
    license: str
    gated: Any
    gate_kind: str
    loader: str
    architecture: str
    timm_model_name: str
    timm_kwargs: dict = field(default_factory=dict)
    input_px: Any = UNVERIFIED
    card_preprocessing: str = ""
    normalize_mean: Any = UNVERIFIED
    normalize_std: Any = UNVERIFIED
    recommended_um_per_px: Any = UNVERIFIED
    embed_dim: Any = UNVERIFIED
    pooling: str = UNVERIFIED
    pooling_mode: str = UNVERIFIED
    role: str = SECONDARY
    card_url: str = ""
    notes: str = ""

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def field_status(spec: EncoderSpec) -> dict[str, str]:
    """Return ``verified``, ``unverified`` or ``unpinned`` for every registry field of ``spec``."""
    status: dict[str, str] = {}
    for name in ALL_SPEC_FIELDS:
        value = getattr(spec, name)
        if value == UNPINNED:
            status[name] = UNPINNED
        elif value == UNVERIFIED:
            status[name] = UNVERIFIED
        else:
            status[name] = "verified"
    return status


_MEAN_IMAGENET = (0.485, 0.456, 0.406)
_STD_IMAGENET = (0.229, 0.224, 0.225)
_MEAN_HALF = (0.5, 0.5, 0.5)

ENCODER_PANEL: dict[str, EncoderSpec] = {
    "midnight-12k": EncoderSpec(
        name="midnight-12k",
        hf_repo="kaiko-ai/midnight",
        revision="adc6b15679c981cce6f9b018bbad09d16eeeda9f",
        checkpoint_file="model.safetensors",
        checkpoint_sha256="52c14f20386ca17c2af8a7bf32c31c352668a8fbf6aefc88d86be6eaa0c72ca1",
        checkpoint_bytes=4_546_005_432,
        license="MIT",
        gated=False,
        gate_kind="none",
        loader="transformers",
        architecture="DINOv2 ViT-giant/14 (hidden 1536, 40 layers, 24 heads)",
        timm_model_name=UNVERIFIED,
        input_px=224,
        card_preprocessing="Resize(224), CenterCrop(224), Normalize(0.5, 0.5)",
        normalize_mean=_MEAN_HALF,
        normalize_std=_MEAN_HALF,
        recommended_um_per_px=UNVERIFIED,
        embed_dim=3072,
        pooling="concat(CLS token, mean of patch tokens), from last_hidden_state",
        pooling_mode=POOLING_CLS_MEAN_PATCH,
        role=PRIMARY,
        card_url="https://huggingface.co/kaiko-ai/midnight",
        notes="Primary encoder (Decision 4). Card does not state a um/px; training scales are not on the card.",
    ),
    "phikon-v2": EncoderSpec(
        name="phikon-v2",
        hf_repo="owkin/phikon-v2",
        revision="2ae989a9c40cffaa27f0a6cb29cc94d1d6f9a5fd",
        checkpoint_file="model.safetensors",
        checkpoint_sha256="261ae680fa699b3b951597fd57aa19c02ef735805acb104b93af69b36d928569",
        checkpoint_bytes=1_213_455_560,
        license="Owkin non-commercial licence (card metadata 'other'; LICENSE.pdf in repo)",
        gated=False,
        gate_kind="none",
        loader="transformers",
        architecture="DINOv2 ViT-L/16 (hidden 1024, 24 layers, 16 heads)",
        timm_model_name=UNVERIFIED,
        input_px=224,
        card_preprocessing="preprocessor_config.json: resize shortest edge 224 (bicubic), CenterCrop 224",
        normalize_mean=_MEAN_IMAGENET,
        normalize_std=_STD_IMAGENET,
        recommended_um_per_px=UNVERIFIED,
        embed_dim=1024,
        pooling="CLS token, last_hidden_state[:, 0] (card)",
        pooling_mode=POOLING_CLS,
        role=SECONDARY,
        card_url="https://huggingface.co/owkin/phikon-v2",
        notes="Card states 20x training magnification; no um/px value is printed, so recommended_um_per_px is unverified.",
    ),
    "uni2-h": EncoderSpec(
        name="uni2-h",
        hf_repo="MahmoodLab/UNI2-h",
        revision="d517a8dd47902dd7c308b3c36f63bce47e7b9a43",
        checkpoint_file="pytorch_model.bin",
        checkpoint_sha256="6e077eda234bebc595868d918d3458d9dd32a050199b0ff04443b2f46a0a3b1e",
        checkpoint_bytes=2_725_669_217,
        license="CC-BY-NC-ND-4.0",
        gated=True,
        gate_kind="auto",
        loader="timm",
        architecture="ViT-H/14 with SwiGLU, 8 register tokens",
        timm_model_name="vit_giant_patch14_224",
        timm_kwargs={
            "img_size": 224,
            "patch_size": 14,
            "depth": 24,
            "num_heads": 24,
            "init_values": 1e-5,
            "embed_dim": 1536,
            "mlp_ratio": 2.66667 * 2,
            "num_classes": 0,
            "no_embed_class": True,
            "mlp_layer": "SwiGLUPacked",
            "act_layer": "SiLU",
            "reg_tokens": 8,
            "dynamic_img_size": True,
        },
        input_px=224,
        card_preprocessing="Resize(224), ToTensor, Normalize(ImageNet mean/std)",
        normalize_mean=_MEAN_IMAGENET,
        normalize_std=_STD_IMAGENET,
        recommended_um_per_px=UNVERIFIED,
        embed_dim=1536,
        pooling="class token (card classifier description; timm default token pooling)",
        pooling_mode=POOLING_CLS,
        role=SECONDARY,
        card_url="https://huggingface.co/MahmoodLab/UNI2-h",
        notes="Gated, CC-BY-NC-ND. Card gives a timm architecture name and kwargs.",
    ),
    "conch-v1.5": EncoderSpec(
        name="conch-v1.5",
        hf_repo="MahmoodLab/conchv1_5",
        revision="3e5766a5d1500d53c73c03005e24c30c1f27be13",
        checkpoint_file="pytorch_model_vision.bin",
        checkpoint_sha256="0c2588cef394daab46cbd5b64a556bf1d5d032262492d81d0e0d19c3118a5520",
        checkpoint_bytes=1_226_956_806,
        license="CC-BY-NC-ND-4.0",
        gated=True,
        gate_kind="auto",
        loader="timm",
        architecture="ViT-L/16 vision tower, CoCa-trained (card)",
        timm_model_name=UNVERIFIED,
        input_px=UNVERIFIED,
        card_preprocessing=UNVERIFIED,
        normalize_mean=UNVERIFIED,
        normalize_std=UNVERIFIED,
        recommended_um_per_px=UNVERIFIED,
        embed_dim=UNVERIFIED,
        pooling=UNVERIFIED,
        pooling_mode=UNVERIFIED,
        role=SECONDARY,
        card_url="https://huggingface.co/MahmoodLab/conchv1_5",
        notes="Card has no code block, no input size, no normalisation and no output dimension. Loading is blocked until verified.",
    ),
    "h-optimus-1": EncoderSpec(
        name="h-optimus-1",
        hf_repo="bioptimus/H-optimus-1",
        revision="73eae5560d9850d978f7289a1585a91a90dd7cf1",
        checkpoint_file="model.safetensors",
        checkpoint_sha256="c4f1e5b457ddf00679626053b0bf2899be6a19c3a04ad191c87ad1cdfd1abfe1",
        checkpoint_bytes=4_539_151_464,
        license="CC-BY-NC-ND-4.0",
        gated=True,
        gate_kind="manual",
        loader="timm",
        architecture="ViT-g/14 (timm, hf-hub)",
        timm_model_name=UNVERIFIED,
        timm_kwargs={"init_values": 1e-5, "dynamic_img_size": False},
        input_px=224,
        card_preprocessing="0.5 um/px tiles, ToTensor, Normalize(mean=(0.707223, 0.578729, 0.703617), std=(0.211883, 0.230117, 0.177517))",
        normalize_mean=(0.707223, 0.578729, 0.703617),
        normalize_std=(0.211883, 0.230117, 0.177517),
        recommended_um_per_px=0.5,
        embed_dim=1536,
        pooling=UNVERIFIED,
        pooling_mode=UNVERIFIED,
        role=SECONDARY,
        card_url="https://huggingface.co/bioptimus/H-optimus-1",
        notes="Manual gate with a non-commercial licence. The card's recommended path is the Bioptimus SDK, which is not used here.",
    ),
    "virchow2": EncoderSpec(
        name="virchow2",
        hf_repo="paige-ai/Virchow2",
        revision="3158645804b69e3f3bc4439d4116edddf0840a72",
        checkpoint_file="model.safetensors",
        checkpoint_sha256="8d6cea947eb2418c3b0dff48cfb9b238e47744ab0dfca21b2b0637b140769b4b",
        checkpoint_bytes=2_525_001_112,
        license="CC-BY-NC-ND-4.0",
        gated=True,
        gate_kind="auto",
        loader="timm",
        architecture="ViT-H/14, SwiGLU, 4 register tokens, embed 1280",
        timm_model_name=UNVERIFIED,
        timm_kwargs={"mlp_layer": "SwiGLUPacked", "act_layer": "SiLU"},
        input_px=224,
        card_preprocessing="timm resolve_data_config(model.pretrained_cfg) transform (mean/std not printed on the card)",
        normalize_mean=UNVERIFIED,
        normalize_std=UNVERIFIED,
        recommended_um_per_px=UNVERIFIED,
        embed_dim=2560,
        pooling="concat(class token, mean of patch tokens after the first 4 register tokens), per card",
        pooling_mode=POOLING_CLS_MEAN_PATCH_SKIP_4_REGISTERS,
        role=SECONDARY,
        card_url="https://huggingface.co/paige-ai/Virchow2",
        notes="Pretraining scales 2.0, 1.0, 0.5, 0.25 um/px are stated; the inference recommendation is not. The timm model name is not on the card.",
    ),
    "prov-gigapath": EncoderSpec(
        name="prov-gigapath",
        hf_repo="prov-gigapath/prov-gigapath",
        revision="64f9e26c15019f2d4f6d9113c6822f88bb16b01b",
        checkpoint_file="pytorch_model.bin",
        checkpoint_sha256="877947214318afa9e011754b74bbc3894a1f480a253afc7bc8045b8321dedd63",
        checkpoint_bytes=4_540_023_137,
        license="apache-2.0",
        gated=True,
        gate_kind="auto",
        loader="timm",
        architecture="ViT-g/14 tile encoder (timm hf_hub)",
        timm_model_name=UNVERIFIED,
        timm_kwargs={},
        input_px=224,
        card_preprocessing="Resize(256, bicubic), CenterCrop(224), ToTensor, Normalize(ImageNet mean/std)",
        normalize_mean=_MEAN_IMAGENET,
        normalize_std=_STD_IMAGENET,
        recommended_um_per_px=UNVERIFIED,
        embed_dim=1536,
        pooling=UNVERIFIED,
        pooling_mode=UNVERIFIED,
        role=SECONDARY,
        card_url="https://huggingface.co/prov-gigapath/prov-gigapath",
        notes="Card's tile geometry (Resize 256 then CenterCrop 224) differs from the project geometry. embed_dim 1536 is the slide-encoder input width on the card.",
    ),
    "imagenet-vit-b16-control": EncoderSpec(
        name="imagenet-vit-b16-control",
        hf_repo="google/vit-base-patch16-224",
        revision="3f49326eb077187dfe1c2a2bb15fbd74e6ab91e3",
        checkpoint_file="model.safetensors",
        checkpoint_sha256="1cea07110a4a47edc51420b2dda6f3b8b58e7256e8f44b4ea6aa9696162ccb5d",
        checkpoint_bytes=346_293_852,
        license="apache-2.0",
        gated=False,
        gate_kind="none",
        loader="transformers",
        architecture="ViT-B/16 (ImageNet-21k pretrained, ImageNet-1k fine-tuned)",
        timm_model_name=UNVERIFIED,
        input_px=224,
        card_preprocessing="Resize(224), Normalize(mean 0.5, std 0.5)",
        normalize_mean=_MEAN_HALF,
        normalize_std=_MEAN_HALF,
        recommended_um_per_px=UNVERIFIED,
        embed_dim=768,
        pooling="CLS token, last_hidden_state[:, 0]",
        pooling_mode=POOLING_CLS,
        role=NEGATIVE_CONTROL,
        card_url="https://huggingface.co/google/vit-base-patch16-224",
        notes="Natural-image negative control. Not a pathology encoder.",
    ),
}


def get_spec(name: str) -> EncoderSpec:
    """Return the registry entry for ``name``. Unknown names raise ``KeyError`` listing the valid ones."""
    try:
        return ENCODER_PANEL[name]
    except KeyError:
        raise KeyError(f"unknown encoder {name!r}; registered: {sorted(ENCODER_PANEL)}") from None


def assert_loadable(spec: EncoderSpec) -> None:
    """Raise :class:`UnverifiedSpecError` if any field needed for inference is unverified or unpinned."""
    problems: list[str] = []
    for name in LOAD_REQUIRED_FIELDS:
        value = getattr(spec, name)
        if value in (UNVERIFIED, UNPINNED):
            problems.append(f"{name}={value}")
    if spec.loader == "timm" and spec.timm_model_name == UNVERIFIED:
        problems.append("timm_model_name=unverified")
    if problems:
        raise UnverifiedSpecError(
            f"{spec.name}: cannot load, required card fields are not verified ({', '.join(problems)})"
        )


# --------------------------------------------------------------------------- access and integrity


def _read_token(token_file: str | Path) -> str:
    """Read a read-only HF token from a file. The value is returned only to the caller and never logged."""
    path = Path(token_file)
    try:
        token = path.read_text(encoding="utf-8").strip()
    except OSError as exc:
        raise EncoderAccessError(f"token file is unreadable: {path} ({exc.__class__.__name__})") from None
    if not token:
        raise EncoderAccessError(f"token file is empty: {path}")
    return token


def _map_hub_error(exc: Exception, repo_id: str, filename: str) -> Exception:
    """Translate a huggingface_hub HTTP error into a panel error. The token is never included."""
    status = getattr(getattr(exc, "response", None), "status_code", None)
    if status in (401, 403):
        return EncoderAccessPendingError(
            f"access pending for {repo_id}: Hugging Face returned HTTP {status} for {filename}. "
            "The gated-access request has not been approved for this account."
        )
    return RuntimeError(f"hub request failed for {repo_id}/{filename} (HTTP {status})")


def _probe_access(spec: EncoderSpec, token: str | None) -> None:
    """Metadata-only HEAD request on the checkpoint. Raises EncoderAccessPendingError without downloading."""
    from huggingface_hub import get_hf_file_metadata, hf_hub_url
    from huggingface_hub.utils import HfHubHTTPError

    url = hf_hub_url(repo_id=spec.hf_repo, filename=spec.checkpoint_file, revision=spec.revision)
    try:
        get_hf_file_metadata(url, token=token)
    except HfHubHTTPError as exc:
        raise _map_hub_error(exc, spec.hf_repo, spec.checkpoint_file) from None


def _hf_download(repo_id: str, filename: str, revision: str, token: str | None) -> Path:
    from huggingface_hub import hf_hub_download
    from huggingface_hub.utils import HfHubHTTPError

    try:
        return Path(hf_hub_download(repo_id=repo_id, filename=filename, revision=revision, token=token))
    except HfHubHTTPError as exc:
        raise _map_hub_error(exc, repo_id, filename) from None


def sha256_file(path: str | Path, chunk_bytes: int = 1 << 22) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(chunk_bytes), b""):
            h.update(block)
    return h.hexdigest()


def verify_checkpoint(path: str | Path, spec: EncoderSpec) -> str:
    """Check the downloaded checkpoint against the SHA-256 pinned for ``spec``. Returns the digest."""
    actual = sha256_file(path)
    if actual != spec.checkpoint_sha256:
        raise CheckpointIntegrityError(
            f"{spec.name}: checkpoint SHA-256 mismatch for {spec.checkpoint_file} "
            f"(expected {spec.checkpoint_sha256}, got {actual}). Do not use this file."
        )
    return actual


# --------------------------------------------------------------------------- loaded encoder


def _pool(tokens: Any, mode: str) -> Any:
    import torch

    if mode == POOLING_CLS:
        return tokens[:, 0]
    if mode == POOLING_CLS_MEAN_PATCH:
        return torch.cat([tokens[:, 0], tokens[:, 1:].mean(dim=1)], dim=-1)
    if mode == POOLING_CLS_MEAN_PATCH_SKIP_4_REGISTERS:
        return torch.cat([tokens[:, 0], tokens[:, 5:].mean(dim=1)], dim=-1)
    raise ValueError(f"unknown pooling mode {mode!r}")


class LoadedEncoder:
    """A verified, frozen encoder. Satisfies ``FrozenEncoderProtocol``. Holds no token."""

    def __init__(self, spec: EncoderSpec, model: Any, device: str) -> None:
        self._spec = spec
        self._model = model
        self._device = device
        self.encoder_id = spec.name
        self.checkpoint_sha256 = spec.checkpoint_sha256
        self.embed_dim = int(spec.embed_dim)

    @property
    def spec(self) -> EncoderSpec:
        return self._spec

    def __repr__(self) -> str:
        return (
            f"LoadedEncoder(name={self._spec.name!r}, repo={self._spec.hf_repo!r}, "
            f"revision={self._spec.revision[:8]!r}, embed_dim={self.embed_dim}, device={self._device!r})"
        )

    def preprocess(self, rgb_tiles: Any, strategy: str = "fov_preserving_resize_224") -> np.ndarray:
        """Apply the project geometry with this encoder's card mean and std. Returns ``[B, 224, 224, 3]``."""
        mean = tuple(self._spec.normalize_mean)
        std = tuple(self._spec.normalize_std)
        pixels, _ = preprocess_tiles(rgb_tiles, strategy, normalize_mean=mean, normalize_std=std)
        return pixels

    def encode_batch(self, preprocessed_tiles: Any) -> np.ndarray:
        import torch

        arr = np.asarray(preprocessed_tiles)
        if arr.ndim != 4 or arr.shape[1:] != (MODEL_INPUT_PX, MODEL_INPUT_PX, 3):
            raise ValueError(
                f"expected preprocessed batch [B, {MODEL_INPUT_PX}, {MODEL_INPUT_PX}, 3], got {arr.shape}"
            )
        if not np.isfinite(arr).all():
            raise ValueError("preprocessed_tiles contains non-finite values")
        x = torch.from_numpy(np.ascontiguousarray(arr.transpose(0, 3, 1, 2), dtype=np.float32)).to(self._device)
        with torch.inference_mode():
            if self._spec.loader == "transformers":
                tokens = self._model(pixel_values=x).last_hidden_state
            else:
                tokens = self._model.forward_features(x)
            feats = _pool(tokens, self._spec.pooling_mode).float().cpu().numpy()
        if feats.shape != (arr.shape[0], self.embed_dim) or not np.isfinite(feats).all():
            raise RuntimeError(
                f"{self._spec.name}: output shape {feats.shape} does not match embed_dim {self.embed_dim}"
            )
        return feats.astype(np.float32, copy=False)


def _build_timm(spec: EncoderSpec, ckpt: Path) -> Any:
    try:
        import timm
        import torch
    except ImportError as exc:
        raise RuntimeError(f"{spec.name}: timm is not installed in this environment ({exc.name})") from None

    kwargs = dict(spec.timm_kwargs)
    resolvers = {
        "SwiGLUPacked": lambda: timm.layers.SwiGLUPacked,
        "SiLU": lambda: torch.nn.SiLU,
    }
    for key in ("mlp_layer", "act_layer"):
        if isinstance(kwargs.get(key), str):
            kwargs[key] = resolvers[kwargs[key]]()
    model = timm.create_model(spec.timm_model_name, pretrained=False, **kwargs)
    if ckpt.suffix == ".safetensors":
        from safetensors.torch import load_file

        state = load_file(str(ckpt))
    else:
        state = torch.load(str(ckpt), map_location="cpu", weights_only=True)
    model.load_state_dict(state, strict=True)
    return model


def _build_transformers(spec: EncoderSpec, ckpt: Path) -> Any:
    from transformers import AutoModel

    # config.json sits next to the checkpoint in the same snapshot directory.
    return AutoModel.from_pretrained(str(ckpt.parent), local_files_only=True)


def load_encoder(name: str, token_file: str | Path | None = None, device: str = "cpu") -> LoadedEncoder:
    """Download (if needed), verify and load a frozen panel encoder.

    ``token_file`` is required for gated repositories. A gated repository whose access has not been
    approved raises :class:`EncoderAccessPendingError`. The checkpoint SHA-256 is verified before the
    weights are used.
    """
    spec = get_spec(name)
    if spec.gated and token_file is None:
        raise EncoderAccessError(f"{spec.name}: gated repository {spec.hf_repo}; a token_file is required")
    token = _read_token(token_file) if (spec.gated and token_file is not None) else None
    if spec.gated:
        _probe_access(spec, token)  # access check first, so a pending approval is reported as such
    assert_loadable(spec)

    ckpt = _hf_download(spec.hf_repo, spec.checkpoint_file, spec.revision, token)
    verify_checkpoint(ckpt, spec)
    if spec.loader == "transformers":
        _hf_download(spec.hf_repo, "config.json", spec.revision, token)
        model = _build_transformers(spec, ckpt)
    elif spec.loader == "timm":
        model = _build_timm(spec, ckpt)
    else:
        raise ValueError(f"{spec.name}: unknown loader {spec.loader!r}")
    model.eval()
    model.to(device)
    for p in model.parameters():
        p.requires_grad_(False)
    return LoadedEncoder(spec, model, device)


__all__ = [
    "ALL_SPEC_FIELDS",
    "CheckpointIntegrityError",
    "ENCODER_PANEL",
    "EncoderAccessError",
    "EncoderAccessPendingError",
    "EncoderSpec",
    "LOAD_REQUIRED_FIELDS",
    "LoadedEncoder",
    "NEGATIVE_CONTROL",
    "PRIMARY",
    "SECONDARY",
    "UNPINNED",
    "UNVERIFIED",
    "UnverifiedSpecError",
    "assert_loadable",
    "field_status",
    "get_spec",
    "load_encoder",
    "sha256_file",
    "verify_checkpoint",
]
