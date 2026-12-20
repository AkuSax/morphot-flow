"""Tests for the secondary encoder panel registry, access-gated loader and token handling.

No test contacts the network. Access and download calls are patched. The optional smoke test runs
only when MORPHOT_ENCODER_SMOKE=1 is set and downloads phikon-v2 (about 1.2 GB).
"""
from __future__ import annotations

from dataclasses import replace
import hashlib
import os
from pathlib import Path
import re
import tempfile
import time
import unittest
from unittest import mock

import httpx
import numpy as np
import torch
from huggingface_hub.utils import HfHubHTTPError

from phase2.production.s05 import encoder_panel as ep

TOKEN = "hf_TESTONLY_7d3c91a0b5e24f68_do_not_leak"
HEX40 = re.compile(r"[0-9a-f]{40}")
HEX64 = re.compile(r"[0-9a-f]{64}")
GATED_NAMES = ("uni2-h", "conch-v1.5", "h-optimus-1", "virchow2", "prov-gigapath")
EXPECTED_NAMES = {
    "midnight-12k",
    "phikon-v2",
    "uni2-h",
    "conch-v1.5",
    "h-optimus-1",
    "virchow2",
    "prov-gigapath",
    "imagenet-vit-b16-control",
}


def _http_error(status: int, message: str) -> HfHubHTTPError:
    request = httpx.Request("HEAD", "https://huggingface.co/unit-test")
    response = httpx.Response(status, request=request)
    return HfHubHTTPError(message, response=response)


class TestRegistry(unittest.TestCase):
    def test_all_expected_encoders_registered(self) -> None:
        self.assertEqual(set(ep.ENCODER_PANEL), EXPECTED_NAMES)

    def test_every_spec_has_every_field_and_name_matches_key(self) -> None:
        for key, spec in ep.ENCODER_PANEL.items():
            self.assertEqual(spec.name, key)
            for field_name in ep.ALL_SPEC_FIELDS:
                self.assertTrue(hasattr(spec, field_name), f"{key} missing {field_name}")
                self.assertIsNotNone(getattr(spec, field_name), f"{key}.{field_name} is None")

    def test_roles_are_primary_secondary_or_negative_control(self) -> None:
        roles = {key: spec.role for key, spec in ep.ENCODER_PANEL.items()}
        self.assertEqual(roles["midnight-12k"], ep.PRIMARY)
        self.assertEqual(sum(r == ep.PRIMARY for r in roles.values()), 1)
        self.assertEqual(sum(r == ep.NEGATIVE_CONTROL for r in roles.values()), 1)
        self.assertTrue(set(roles.values()) <= {ep.PRIMARY, ep.SECONDARY, ep.NEGATIVE_CONTROL})

    def test_revisions_are_commit_hashes_or_explicitly_unpinned(self) -> None:
        for key, spec in ep.ENCODER_PANEL.items():
            self.assertTrue(
                HEX40.fullmatch(spec.revision) or spec.revision == ep.UNPINNED,
                f"{key} revision must be a 40-hex commit or 'unpinned', got {spec.revision!r}",
            )

    def test_checkpoint_sha256_is_hex_or_unverified(self) -> None:
        for key, spec in ep.ENCODER_PANEL.items():
            self.assertTrue(
                HEX64.fullmatch(spec.checkpoint_sha256) or spec.checkpoint_sha256 == ep.UNVERIFIED,
                key,
            )

    def test_unverified_values_are_only_the_sentinel(self) -> None:
        # No guessed values: a field is either a concrete card value or the literal sentinel.
        for key, spec in ep.ENCODER_PANEL.items():
            for field_name, status in ep.field_status(spec).items():
                self.assertIn(status, {"verified", ep.UNVERIFIED, ep.UNPINNED}, f"{key}.{field_name}")

    def test_card_values_for_known_models(self) -> None:
        midnight = ep.get_spec("midnight-12k")
        self.assertEqual(midnight.hf_repo, "kaiko-ai/midnight")
        self.assertEqual(midnight.license, "MIT")
        self.assertFalse(midnight.gated)
        self.assertEqual(midnight.embed_dim, 3072)
        self.assertEqual(midnight.normalize_mean, (0.5, 0.5, 0.5))
        self.assertEqual(midnight.pooling_mode, ep.POOLING_CLS_MEAN_PATCH)

        virchow = ep.get_spec("virchow2")
        self.assertEqual(virchow.embed_dim, 2560)
        self.assertEqual(virchow.pooling_mode, ep.POOLING_CLS_MEAN_PATCH_SKIP_4_REGISTERS)
        self.assertEqual(virchow.normalize_mean, ep.UNVERIFIED)

        phikon = ep.get_spec("phikon-v2")
        self.assertEqual(phikon.embed_dim, 1024)
        self.assertFalse(phikon.gated)

    def test_gated_flags(self) -> None:
        for name in GATED_NAMES:
            self.assertTrue(ep.get_spec(name).gated, name)
        self.assertFalse(ep.get_spec("phikon-v2").gated)
        self.assertFalse(ep.get_spec("imagenet-vit-b16-control").gated)

    def test_unknown_name_raises_with_registered_list(self) -> None:
        with self.assertRaises(KeyError) as ctx:
            ep.get_spec("no-such-encoder")
        self.assertIn("midnight-12k", str(ctx.exception))

    def test_unverified_required_field_blocks_loading(self) -> None:
        with self.assertRaises(ep.UnverifiedSpecError):
            ep.assert_loadable(ep.get_spec("conch-v1.5"))
        # Virchow2 has a verified pooling but an unverified normalisation: still blocked.
        with self.assertRaises(ep.UnverifiedSpecError):
            ep.assert_loadable(ep.get_spec("virchow2"))
        ep.assert_loadable(ep.get_spec("phikon-v2"))
        ep.assert_loadable(ep.get_spec("midnight-12k"))


class TestGatedAccess(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory()
        self.token_path = Path(self._tmp.name) / "hf_token.txt"
        self.token_path.write_text(TOKEN + "\n", encoding="utf-8")

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_gated_without_access_fails_as_access_pending(self) -> None:
        for name in GATED_NAMES:
            with self.subTest(name=name):
                err = _http_error(403, "403 Forbidden: access request pending")
                with mock.patch("huggingface_hub.get_hf_file_metadata", side_effect=err), mock.patch(
                    "huggingface_hub.hf_hub_download"
                ) as download:
                    with self.assertRaises(ep.EncoderAccessPendingError) as ctx:
                        ep.load_encoder(name, token_file=self.token_path)
                    self.assertIn("access pending", str(ctx.exception))
                    self.assertIn("403", str(ctx.exception))
                    download.assert_not_called()  # no weights are fetched without access

    def test_unauthenticated_gated_response_is_also_reported_as_access_pending(self) -> None:
        err = _http_error(401, "401 Unauthorized")
        with mock.patch("huggingface_hub.get_hf_file_metadata", side_effect=err):
            with self.assertRaises(ep.EncoderAccessPendingError) as ctx:
                ep.load_encoder("uni2-h", token_file=self.token_path)
        self.assertIn("access pending", str(ctx.exception))

    def test_gated_without_token_file_is_refused_before_any_request(self) -> None:
        with mock.patch("huggingface_hub.get_hf_file_metadata") as meta:
            with self.assertRaises(ep.EncoderAccessError):
                ep.load_encoder("uni2-h", token_file=None)
            meta.assert_not_called()

    def test_empty_token_file_is_refused(self) -> None:
        empty = Path(self._tmp.name) / "empty.txt"
        empty.write_text("  \n", encoding="utf-8")
        with self.assertRaises(ep.EncoderAccessError) as ctx:
            ep.load_encoder("uni2-h", token_file=empty)
        self.assertIn("empty", str(ctx.exception))

    def test_ungated_model_does_not_probe_or_need_token(self) -> None:
        # phikon-v2 is ungated: the access probe must not run. The download is patched to fail.
        with mock.patch("huggingface_hub.get_hf_file_metadata") as meta, mock.patch(
            "huggingface_hub.hf_hub_download", side_effect=RuntimeError("stop here")
        ):
            with self.assertRaises(RuntimeError):
                ep.load_encoder("phikon-v2", token_file=None)
            meta.assert_not_called()

    def test_checkpoint_sha_mismatch_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as d:
            blob = Path(d) / "model.safetensors"
            blob.write_bytes(b"not the real checkpoint")
            spec = ep.get_spec("phikon-v2")
            with self.assertRaises(ep.CheckpointIntegrityError):
                ep.verify_checkpoint(blob, spec)
            good = replace(spec, checkpoint_sha256=hashlib.sha256(blob.read_bytes()).hexdigest())
            self.assertEqual(ep.verify_checkpoint(blob, good), good.checkpoint_sha256)


class _TinyViT(torch.nn.Module):
    """Stand-in for a ViT: returns [B, 1 + N, D] tokens from ``forward_features``."""

    def __init__(self, dim: int = 8, n_patches: int = 4) -> None:
        super().__init__()
        self.proj = torch.nn.Linear(3, dim)
        self.n_patches = n_patches

    def forward_features(self, x: torch.Tensor) -> torch.Tensor:
        pooled = torch.nn.functional.adaptive_avg_pool2d(x, (2, 2)).flatten(2).transpose(1, 2)  # [B, 4, 3]
        tokens = self.proj(pooled)  # [B, 4, D]
        cls = tokens.mean(dim=1, keepdim=True)
        return torch.cat([cls, tokens], dim=1)


class TestProtocolConformance(unittest.TestCase):
    def _fake_encoder(self, pooling_mode: str, dim: int) -> ep.LoadedEncoder:
        spec = replace(ep.get_spec("midnight-12k"), loader="timm", embed_dim=dim, pooling_mode=pooling_mode)
        model = _TinyViT(dim=8)
        model.eval()
        return ep.LoadedEncoder(spec, model, "cpu")

    def test_attributes_and_encode_batch_shape(self) -> None:
        enc = self._fake_encoder(ep.POOLING_CLS_MEAN_PATCH, dim=16)
        self.assertEqual(enc.encoder_id, "midnight-12k")
        self.assertEqual(enc.checkpoint_sha256, ep.get_spec("midnight-12k").checkpoint_sha256)
        self.assertEqual(enc.embed_dim, 16)
        rng = np.random.default_rng(0)
        rgb = rng.integers(0, 256, size=(3, 256, 256, 3), dtype=np.uint8)
        pixels = enc.preprocess(rgb)
        self.assertEqual(pixels.shape, (3, 224, 224, 3))
        self.assertEqual(pixels.dtype, np.float32)
        out = enc.encode_batch(pixels)
        self.assertEqual(out.shape, (3, 16))
        self.assertEqual(out.dtype, np.float32)
        self.assertTrue(np.isfinite(out).all())

    def test_batch_size_invariance(self) -> None:
        enc = self._fake_encoder(ep.POOLING_CLS, dim=8)
        rng = np.random.default_rng(1)
        pixels = enc.preprocess(rng.integers(0, 256, size=(4, 256, 256, 3), dtype=np.uint8))
        full = enc.encode_batch(pixels)
        single = np.concatenate([enc.encode_batch(pixels[i : i + 1]) for i in range(4)], axis=0)
        np.testing.assert_allclose(full, single, rtol=1e-5, atol=1e-6)

    def test_wrong_output_width_is_an_error(self) -> None:
        enc = self._fake_encoder(ep.POOLING_CLS, dim=5)  # model returns 8, spec says 5
        pixels = np.zeros((2, 224, 224, 3), dtype=np.float32)
        with self.assertRaises(RuntimeError):
            enc.encode_batch(pixels)

    def test_rejects_wrong_input_geometry(self) -> None:
        enc = self._fake_encoder(ep.POOLING_CLS, dim=8)
        with self.assertRaises(ValueError):
            enc.encode_batch(np.zeros((2, 256, 256, 3), dtype=np.float32))
        with self.assertRaises(ValueError):
            enc.encode_batch(np.full((1, 224, 224, 3), np.nan, dtype=np.float32))


class TestTokenNonLeakage(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory()
        self.token_path = Path(self._tmp.name) / "hf_token.txt"
        self.token_path.write_text(TOKEN, encoding="utf-8")

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_token_absent_from_gated_access_errors(self) -> None:
        # The upstream error text here deliberately contains the token. The panel error must not.
        leaky = _http_error(403, f"403 Forbidden echoing {TOKEN}")
        with mock.patch("huggingface_hub.get_hf_file_metadata", side_effect=leaky):
            with self.assertRaises(ep.EncoderAccessPendingError) as ctx:
                ep.load_encoder("virchow2", token_file=self.token_path)
        self.assertNotIn(TOKEN, str(ctx.exception))
        self.assertNotIn(TOKEN, repr(ctx.exception))
        self.assertIsNone(ctx.exception.__cause__)
        self.assertTrue(ctx.exception.__suppress_context__)

    def test_token_absent_from_unreadable_token_file_error(self) -> None:
        missing = Path(self._tmp.name) / "missing.txt"
        with self.assertRaises(ep.EncoderAccessError) as ctx:
            ep.load_encoder("uni2-h", token_file=missing)
        self.assertNotIn(TOKEN, str(ctx.exception))

    def test_token_absent_from_loaded_encoder_repr_and_state(self) -> None:
        spec = replace(ep.get_spec("midnight-12k"), loader="timm", embed_dim=8, pooling_mode=ep.POOLING_CLS)
        enc = ep.LoadedEncoder(spec, _TinyViT(dim=8), "cpu")
        self.assertNotIn(TOKEN, repr(enc))
        self.assertNotIn(TOKEN, str(enc.__dict__))
        for value in vars(enc).values():
            self.assertNotIn(TOKEN, str(value))

    def test_token_not_in_registry_or_module_source(self) -> None:
        for spec in ep.ENCODER_PANEL.values():
            self.assertNotIn(TOKEN, repr(spec))
        source = Path(ep.__file__).read_text(encoding="utf-8")
        self.assertNotIn(TOKEN, source)

    def test_token_is_passed_to_hub_only(self) -> None:
        err = _http_error(403, "403")
        with mock.patch("huggingface_hub.get_hf_file_metadata", side_effect=err) as meta:
            with self.assertRaises(ep.EncoderAccessPendingError):
                ep.load_encoder("uni2-h", token_file=self.token_path)
        self.assertEqual(meta.call_args.kwargs.get("token"), TOKEN)


@unittest.skipUnless(os.environ.get("MORPHOT_ENCODER_SMOKE") == "1", "set MORPHOT_ENCODER_SMOKE=1 to run")
class TestPhikonV2Smoke(unittest.TestCase):
    def test_load_phikon_v2_on_cpu_and_embed_four_synthetic_tiles(self) -> None:
        t0 = time.perf_counter()
        enc = ep.load_encoder("phikon-v2", device="cpu")
        load_s = time.perf_counter() - t0
        rng = np.random.default_rng(20261220)
        rgb = rng.integers(0, 256, size=(4, 256, 256, 3), dtype=np.uint8)
        pixels = enc.preprocess(rgb)
        t1 = time.perf_counter()
        with torch.inference_mode():
            out = enc.encode_batch(pixels)
        embed_s = time.perf_counter() - t1
        print(
            f"\n[smoke] phikon-v2 embed_dim={out.shape[1]} rows={out.shape[0]} "
            f"load_s={load_s:.1f} embed_s={embed_s:.2f} (cpu)"
        )
        self.assertEqual(out.shape, (4, 1024))
        self.assertTrue(np.isfinite(out).all())


if __name__ == "__main__":
    unittest.main()
