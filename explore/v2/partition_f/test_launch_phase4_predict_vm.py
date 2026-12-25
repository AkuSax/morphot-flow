"""Offline launch and supervision tests. Never contact a cloud service."""
import base64
import hashlib
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import tarfile
from functools import partial
from types import SimpleNamespace

import pytest

import launch_phase4_predict_vm as vm
import phase4_eval as ev
import test_phase4_eval as signing
from test_phase4_eval import keys  # noqa: F401  (session fixture: throwaway signing keys)


@pytest.fixture(autouse=True)
def openssl_path(monkeypatch):
    if os.name == "nt" and not shutil.which("openssl"):
        monkeypatch.setenv("PATH", r"C:\Program Files\Git\usr\bin" + os.pathsep + os.environ["PATH"])


def write_statement(folder):
    raw = (json.dumps(vm.statement(), indent=2) + "\n").encode()
    (folder / vm.STATEMENT).write_bytes(raw)
    return hashlib.sha256(raw).hexdigest()


@pytest.fixture(scope="module")
def ready(tmp_path_factory, keys):  # noqa: F811
    """A release after the catalogs and the extraction: signed Milestone 1, assays, panels and units."""
    private, pem = keys[0]
    base = tmp_path_factory.mktemp("ready")
    root = base / "release"
    root.mkdir()
    (base / "key.pem").write_bytes(pem)
    with pytest.MonkeyPatch.context() as m:
        if os.name == "nt" and not shutil.which("openssl"):
            m.setenv("PATH", r"C:\Program Files\Git\usr\bin" + os.pathsep + os.environ["PATH"])
        m.setattr(signing, "approve_amendment_v2",
                  partial(signing.approve_amendment_v2, text_sha256=write_statement(root)))
        signing.write_catalog_release_v2(root, private, pem)
    for cohort, grids in ev.expected_grids().items():
        files = [f"{g}/{n}" for g in grids for n in ("units.npz", "embeddings.npz", "meta.json")]
        files += [ev.RECONCILIATION] * (cohort == "F2")
        signing.dump(root / f"units_{cohort}.json", dict(
            members=[dict(path=f, sha256="1" * 64) for f in files], zero_rna_count_access=True,
            rna_files_touched=[], encoder_weights_sha256={"uni2h": {"w": "2" * 64}, "gigapath": {"w": "3" * 64}}))
    return root, private, base / "key.pem"


def write_auth(ready, folder, **changes):
    """A signed predict_auth.json for the release in ready. changes edit it before the signature."""
    root, private, key = ready
    _, pem, sha, changed = vm.verify_milestone1(root / vm.MILESTONE1, key, root / vm.STATEMENT)
    obj = dict(vm.authorization(sha, vm.release_pins(root, pem)[0], "1" * 64, changed),
               signer="offline-test", utc_ts="2026-12-25T11:30:00Z")
    obj.update(changes)
    obj["signature"] = signing.signature(private, ev.authorization_message(obj), folder)
    file = folder / "predict_auth.json"
    file.write_text(json.dumps(obj))
    return file


def test_code_list_is_complete():
    """The VM needs every frozen static file. Each path exists, so the sha256sum list is complete."""
    import phase4_release as release
    static, code = release.static_files(), vm.bundle_code()
    assert set(ev.CODE) <= set(static) and all(p.is_file() for p in code.values())
    assert {"phase4_release.py", "pack_hest_bank.py", "launch_phase4_predict_vm.py", "vm_phase4_predict_startup.sh",
            "test_phase4_v2_integration.py", "phase3_shootout/vm_heartbeat.sh"} <= set(static)
    tests = {t.split("::")[0] for group in release.EVIDENCE_TESTS.values() for t in group}
    assert tests == {n for n in vm.CODE if n.startswith("test_")}
    lines = vm.code_checks().splitlines()
    assert len(lines) == len(code) and all(ev.HEX.fullmatch(x[:64]) and x[64:71] == "  code/" for x in lines)


def test_bundle(ready, tmp_path):
    root, _, key = ready
    # The largest real payload: a full signed authorization.
    script = vm.startup(vm.verify_prediction_auth(write_auth(ready, tmp_path), key, root)).encode()
    print(f"startup script: {len(script)} bytes")
    assert len(script) < 262144 and b"\r" not in script and b"staging_f" not in script
    blob = script.split(b"<<'PAYLOAD' | tar xz\n")[1].split(b"\nPAYLOAD")[0]
    with tarfile.open(fileobj=io.BytesIO(base64.b64decode(blob))) as archive:
        for item in archive:
            data = archive.extractfile(item).read()
            assert b"staging_f" not in data
            assert b"\r" not in data
        startup = archive.extractfile("vm_phase4_predict_startup.sh").read()
        assert all(k in startup for k in (b"verify_gpu_parity", b"attention_parity", b"1e-5",
                   b"vm_heartbeat.sh", b"exit_status.json", b"shutdown -h", b"pack_hest_bank.py",
                   b"--v2", b"PYTEST_DISABLE_PLUGIN_AUTOLOAD=1", b"PHASE4_ON_VM=1",
                   b"verify_prediction_auth", b"code.sha256"))
        assert b"milestone1.json" not in startup and "predict_auth.json" in archive.getnames()
        # The release is complete and verified before the machine stops.
        text = startup.decode()
        order = ["verify_prediction_auth(", "evidence --folder code/partition_f", " stage --release release",
                 "verify_gpu_parity", " external --release release", "pack_hest_bank.py --source",
                 "p.main()", "evidence --folder release --output release/evidence", " assemble --release release"]
        assert [text.count(k) for k in order] == [1] * len(order)
        assert [text.index(k) for k in order] == sorted(text.index(k) for k in order)
    bash = r"C:\Program Files\Git\bin\bash.exe" if os.name == "nt" else "bash"
    if shutil.which(bash):
        for text in (script, startup):
            subprocess.run([bash, "-n"], input=text, check=True)


def test_guard(monkeypatch, capsys):
    monkeypatch.setattr(vm.subprocess, "run", lambda *a, **kw: pytest.fail("cloud command"))
    with pytest.raises(ValueError, match="predict_auth.json"):
        vm.main(["--launch"])
    with pytest.raises(SystemExit):
        vm.main(["--launch", "--supervise", "123"])
    with pytest.raises(SystemExit):
        vm.main(["--zone", "us-east1-c"])
    assert vm.main([]) == 0
    out = capsys.readouterr().out
    assert "a2-ultragpu-1g" in out and "provisioning-model=STANDARD" in out and vm.SERVICE_ACCOUNT in out


def test_milestone1_precedes_every_catalog(tmp_path, keys):  # noqa: F811
    """Milestone 1 is valid with no catalog, panel, grid or bundle. It never grants counts or a launch."""
    (private, pem), key = keys[0], tmp_path / "key.pem"
    key.write_bytes(pem)
    sha, file = write_statement(tmp_path), tmp_path / "amendment.json"

    def write(**changes):
        file.write_text(json.dumps(signing.approve_amendment_v2(private, tmp_path, **{"text_sha256": sha, **changes})))

    write()
    obj, _, amendment_sha, changed = vm.verify_milestone1(file, key, tmp_path / vm.STATEMENT)
    assert obj["catalog_access_authorized"] is True and changed == []
    assert obj["count_release_authorized"] is False and obj["unseal_authorized"] is False
    assert amendment_sha == ev._digest(obj) and not any("panel" in k or "image" in k for k in obj)
    assert sorted(p.name for p in tmp_path.iterdir() if p.suffix == ".json") == ["amendment.json", vm.STATEMENT]
    with pytest.raises((ValueError, OSError)):  # It cannot launch: nothing it would pin exists.
        vm.verify_prediction_auth(file, key, tmp_path)
    for changes in (dict(count_release_authorized=True), dict(unseal_authorized=True), dict(verified_panels=True),
                    dict(catalog_access_authorized=False), dict(prior_access_record=None)):
        write(**changes)
        with pytest.raises(ev.FreezeError):
            vm.verify_milestone1(file, key)
    write(text_sha256="b" * 64)
    vm.verify_milestone1(file, key)
    with pytest.raises(ValueError, match="did not sign this statement"):
        vm.verify_milestone1(file, key, tmp_path / vm.STATEMENT)
    file.write_text(json.dumps(signing.approve_amendment(private, tmp_path)))
    with pytest.raises(ValueError, match="V2 catalog amendment"):
        vm.verify_milestone1(file, key)
    file.write_text(json.dumps(signing.approve_amendment_v2(keys[1][0], tmp_path)))
    with pytest.raises(ev.FreezeError, match="Invalid signature"):
        vm.verify_milestone1(file, key)
    with pytest.raises(ValueError, match="independent public key"):
        vm.verify_milestone1(file, None)


def test_prediction_authorization(ready, tmp_path, monkeypatch):
    root, _, key = ready
    auth = write_auth(ready, tmp_path)
    obj, _ = vm.verify_prediction_auth(auth, key, root)
    assert obj["authorized_prediction"] is True and obj["count_access_authorized"] is False
    assert obj["service_account"] == vm.SERVICE_ACCOUNT and set(obj["release_sha256"]) == set(vm.PINS)
    assert obj["milestone1_amendment_sha256"] == ev._digest(json.loads((root / vm.MILESTONE1).read_bytes()))
    auth.write_text(json.dumps(dict(obj, grids=50)))
    with pytest.raises(ev.FreezeError, match="signature"):
        vm.verify_prediction_auth(auth, key, root)
    pins = obj["release_sha256"]
    found = vm.release_pins(root, key.read_bytes())  # The bytes stay the same. Only the signed fields change.
    monkeypatch.setattr(vm, "release_pins", lambda *_: found)
    for changes, message in [
        (dict(count_access_authorized=True), "count_access_authorized"),
        (dict(authorized_prediction=False), "authorized_prediction"), (dict(grids=49.0), "grids"),
        (dict(service_account="other"), "service_account"), (dict(code_sha256="0" * 64), "code_sha256"),
        (dict(milestone1_amendment_sha256="0" * 64), "milestone1_amendment_sha256"),
        (dict(release_sha256=dict(pins, **{"panel_F1.json": "0" * 64})), "release_sha256"),
        (dict(release_sha256={k: v for k, v in pins.items() if k != "units_F2.json"}), "release_sha256"),
        (dict(code_changed_since_milestone1=["partition_f/phase4_predict.py"]), "code_changed"),
        (dict(note="x"), "other fields"), (dict(signer=" "), "signer"), (dict(bundle_sha256="x"), "bundle digest"),
        # After Milestone 1 at 10:00, but before the last catalog read at 11:00.
        (dict(utc_ts="2026-12-25T10:30:00Z"), "before its inputs existed"),
    ]:
        with pytest.raises(ValueError, match=message):
            vm.verify_prediction_auth(write_auth(ready, tmp_path, **changes), key, root)


@pytest.mark.parametrize("name,change,message", [
    ("units_F1.json", lambda o: o["members"].pop(), "incomplete"),
    ("units_F2.json", lambda o: o.update(rna_files_touched=["x"]), "incomplete"),
    ("units_F2.json", lambda o: o.update(encoder_weights_sha256={"uni2h": {}}), "different encoder"),
    ("units_F1.json", lambda o: o["members"][0].update(sha256="4" * 64), "release_sha256"),
    ("panel_F2.json", lambda o: o["symbols"].pop(), "reconstructed panel"),
    ("assay_F1.json", lambda o: o.update(count_matrices_opened=["x"]), "count access"),
    (vm.MILESTONE1, lambda o: o.update(signer="other"), "Invalid signature"),
    (vm.STATEMENT, lambda o: o["code"].popitem(), "did not sign"),
])
def test_launch_checks_the_exact_release(ready, tmp_path, name, change, message):
    root, _, key = ready
    auth, original = write_auth(ready, tmp_path), (root / name).read_bytes()
    try:
        signing.edit(root, name, change)
        with pytest.raises(ValueError, match=message):
            vm.verify_prediction_auth(auth, key, root)
    finally:
        (root / name).write_bytes(original)


def test_changed_code_needs_a_signed_disclosure(ready, tmp_path, monkeypatch):
    """Code fixed after Milestone 1 stays possible, but only if the coordinator signs the exact list."""
    root, _, key = ready
    old, digests = write_auth(ready, tmp_path), vm.code_digests()
    name = "partition_f/phase4_predict.py"
    monkeypatch.setattr(vm, "code_digests", lambda: dict(digests, **{name: "0" * 64}))
    with pytest.raises(ValueError, match="code_changed_since_milestone1"):
        vm.verify_prediction_auth(old, key, root)
    obj, _ = vm.verify_prediction_auth(write_auth(ready, tmp_path), key, root)
    assert obj["code_changed_since_milestone1"] == [name]


@pytest.mark.parametrize("vm_id,rc,expected", [("123", 0, 0), ("123", 74, 74), ("124", 0, 70),
                                               ("123", False, 70), ("123", 256, 1)])
def test_supervision(vm_id, rc, expected, monkeypatch):
    monkeypatch.setattr(vm.time, "sleep", lambda _: None)
    calls = []
    def fake(cmd, **kwargs):
        calls.append(cmd)
        answer = "123 TERMINATED" if "describe" in cmd else json.dumps(dict(vm_id=vm_id, rc=rc))
        return SimpleNamespace(returncode=0, stdout=answer, stderr="")
    monkeypatch.setattr(vm.subprocess, "run", fake)
    assert vm.main(["--supervise", "123"]) == expected
    assert "delete" in calls[1] and "cat" in calls[2]


@pytest.mark.parametrize("status,stderr", [("124 TERMINATED", ""), ("", "invalid_grant"), ("", "offline")])
def test_ownership_and_failures(status, stderr, monkeypatch):
    monkeypatch.setattr(vm.time, "sleep", lambda _: None)
    def fake(cmd, **kwargs):
        assert "describe" in cmd and "delete" not in cmd
        return SimpleNamespace(returncode=int(bool(stderr)), stdout=status, stderr=stderr)
    monkeypatch.setattr(vm.subprocess, "run", fake)
    if status:
        with pytest.raises(RuntimeError, match="ownership"):
            vm.main(["--supervise", "123"])
    else:
        assert vm.main(["--supervise", "123"]) == (77 if stderr == "invalid_grant" else 75)
