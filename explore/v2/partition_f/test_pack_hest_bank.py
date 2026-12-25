"""Offline HEST archive tests."""
import hashlib
import json
import zipfile

import numpy as np
import pytest

import pack_hest_bank as pack


@pytest.fixture
def bank(tmp_path):
    prefix = pack.PREFIX
    marker = dict(id="INT1")
    cfg = dict(cache=prefix, rows=[dict(id="INT1", metadata_sha256=pack.digest(marker))])
    raw = {prefix + "sections/INT1/" + k: k.encode() + bytes(range(256))
           for k in ("meta.json", "features.npz", "units.npz", "INT1.h5ad")}
    inputs = {k: hashlib.sha256(v).hexdigest() for k, v in raw.items()}
    raw[prefix + "done/INT1.json"] = json.dumps(marker).encode()
    return cfg, inputs, tmp_path / "hest_bank", raw


def test_roundtrip_and_restart(bank):
    cfg, inputs, out, raw = bank
    pack.pack_bank(cfg, inputs, out, raw.__getitem__)
    file = out / "INT1.npz"
    with np.load(file) as z:
        assert set(z.files) == set(inputs.values())
        for k, h in inputs.items():
            assert z[h].dtype == np.uint8 and z[h].ndim == 1 and z[h].tobytes() == raw[k]
    pack.pack_bank(cfg, inputs, out, raw.__getitem__)
    with zipfile.ZipFile(file, "a") as z, pytest.warns(UserWarning):
        z.writestr(z.namelist()[0], b"duplicate")
    with pytest.raises(ValueError, match="duplicate"):
        pack.pack_bank(cfg, inputs, out, raw.__getitem__)


@pytest.mark.parametrize("index", range(5))
@pytest.mark.parametrize("missing", [True, False])
def test_missing_or_changed(bank, index, missing):
    cfg, inputs, out, raw = bank
    key = list(raw)[index]
    if missing:
        del raw[key]
    else:
        raw[key] = b"{}"
    with pytest.raises((KeyError, ValueError)):
        pack.pack_bank(cfg, inputs, out, raw.__getitem__)
    assert not (out / "INT1.npz").exists()


@pytest.mark.parametrize("folder", ["partition_f", "staging_f", "F1", "F2", "GSE250346", "features"])
def test_paths(bank, folder):
    cfg, inputs, out, _ = bank
    with pytest.raises(ValueError):
        pack.pack_bank(cfg, inputs, out.parent / folder / "hest_bank", pytest.fail)
    with pytest.raises(ValueError):
        pack.pack_bank(dict(cfg, cache=folder), inputs, out, pytest.fail)
