# Encoder Qualification and GCP Pilot Preparation (`encoder-pilot-s04`)

- **Status:** `partial` (Wave 1 offline qualification complete; real-weight Midnight-12k download & pilot deferred for Wave 2 authorization).
- **Headline:** Implemented `midnight_pilot.py` covering pinned MIT metadata verification, environment validation, `MidnightFrozenEncoder` (`eval()`, `inference_mode()`, frozen params, `256->224` FOV-preserving resize, `[CLS, mean]` `3,072-d`), `TinyPyTorchFrozenEncoder` smoke test, resumable qualification benchmark, cost projections across CPU/GPU SKUs, and an outcome-free real-image pilot manifest covering all four B1 TMAs (`64` deterministic tiles, `15/24` ready samples).
- **Local checkpoint:** Partial (`259,911,680 / 4,546,005,432` bytes, `5.72%`, SHA-256 mismatch); no `4.55 GB` download executed in Wave 1.
- **Tests:** `20/20` passed under `-W error` (`11` existing `s03` + `9` new `s04`).
- **Remaining limitations:** No real-weight forward pass ran; GPU throughput estimates are assumptions pending pilot; `tifffile` is absent locally; `transformers 5.20.2` vs `config.json` `4.43.4` requires Wave 2 load-parity verification.
- **Next dependency:** Coordinator/user authorization for Wave 2 download of `kaiko-ai/midnight` (MIT, ungated) and real-image-only cross-TMA pilot before full `28,517` / `56,707`-tile extraction.
