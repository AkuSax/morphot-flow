"""Offline catalog tests. Every catalog is synthetic text. No real or staged file is opened."""

import copy
import gzip
import hashlib
import json
import os
import re

import pytest

import phase4_catalogs as pc
import phase4_eval as ev
import test_phase4_eval as base
from test_phase4_eval import keys  # noqa: F401  (session fixture: throwaway signing keys)

HERE = pc.HERE
MANIFEST = base.phase3_manifest()
PANEL, ENSEMBL = MANIFEST["panel"], MANIFEST["ensembl"]
VOCAB = {m: dict(vocabulary=PANEL, vocabulary_file_sha256="1" * 64) for m in ev.EXTERNAL}


def tsv(rows):
    return "".join("\t".join(r) + "\n" for r in rows).encode()


def catalog_rows(ids, symbols):
    return [(i, s, "Gene Expression") for i, s in zip(ids, symbols)]


GOOD = catalog_rows([f"ENSG{i:011d}" for i in range(1, 6)], ["A1BG", "HLA-DRB1", "AC012345.1", "7SK", "Y_RNA"])


def pack(raw):
    return gzip.compress(raw, mtime=0)


def entry_for(raw, gsm="GSM9824666"):
    real = next(v[gsm] for v in REAL.values() if gsm in v)
    return dict(real, size_bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest())


REAL = ev.catalog_allowlist()


@pytest.fixture
def allow(monkeypatch):
    """Put the identity of synthetic bytes on a synthetic allowlist and parse them."""

    def parse(raw):
        entry = entry_for(raw)
        monkeypatch.setattr(ev, "catalog_allowlist", lambda: {"F1": {entry["gsm"]: entry}})
        return pc.parse_catalog_gzip_bytes(raw, entry)

    return parse


# ---------------------------------------------------------------- draft amendment


def test_draft_files_match_the_design_and_grant_nothing(keys):  # noqa: F811
    text = (HERE / pc.DRAFT_TEXT).read_bytes()
    draft = json.loads((HERE / pc.DRAFT).read_bytes())
    assert draft == pc.draft_amendment(hashlib.sha256(text).hexdigest())
    assert pc.UNSIGNED in text.decode("utf-8") and draft["status"] == pc.UNSIGNED
    for key in ("signed", "authorized", "catalog_access_authorized", "count_release_authorized",
                "unseal_authorized", "v1_files_modified"):
        assert draft[key] is False
    assert draft["signature"] is None and draft["signer"] is None
    with pytest.raises(ev.FreezeError, match="unsigned draft"):
        ev.check_catalog_amendment(draft, keys[0][1])
    for e in draft["allowlist"]:
        row = f"| {e['accession']} | {e['gsm']} | [{e['filename']}]({e['source_url']}) | {e['size_bytes']} | `{e['sha256']}` |"
        assert row in text.decode("utf-8")
    assert len(re.findall(r"^\| GSE", text.decode("utf-8"), re.M)) == 39


def test_allowlist_is_exact():
    draft = json.loads((HERE / pc.DRAFT).read_bytes())
    rows = draft["allowlist"]
    assert [sum(r["cohort"] == c for r in rows) for c in ("F1", "F2")] == [16, 23]
    assert len({r["gsm"] for r in rows}) == 39 and len({r["source_url"] for r in rows}) == 39
    excluded = {"GSM8283916", "GSM8283918", "GSM8348695", "GSM9701483", "GSM9701484",
                *(f"GSM86934{i}" for i in range(73, 84))}
    assert set(draft["excluded_gsm"]) == excluded and not excluded & {r["gsm"] for r in rows}
    files = {}
    for name in ev.MANIFESTS.values():
        for f in json.loads((HERE / name).read_bytes())["files"]:
            files[f["gsm"], f["filename"]] = f
    for r in rows:
        f = files[r["gsm"], r["filename"]]
        assert all(f[k] == r[k] for k in ("source_url", "size_bytes", "sha256")) and f["opaque_rna_file"]
    # Audit section 3: 1 + 17 of the larger F2 group and 6 of the smaller one are distinct by GSM only.
    sizes = [r["size_bytes"] for r in rows]
    assert [sizes.count(n) for n in (156435, 270573, 315353)] == [16, 6, 17]


def test_v1_files_are_unchanged():
    assert hashlib.sha256((HERE / "PHASE4_PROTOCOL.md").read_bytes()).hexdigest() == ev.TEXT
    raw = (HERE / "phase4_protocol.json").read_bytes()
    protocol = json.loads(raw)
    if protocol["winners"] == base.UNBOUND:
        assert hashlib.sha256(raw).hexdigest() == ev.UNBOUND_PROTOCOL


def test_amendment_must_be_complete_and_signed(keys, tmp_path):  # noqa: F811
    (private, pem), (attacker, _) = keys
    good = base.approve_amendment(private, tmp_path)
    assert ev.check_catalog_amendment(good, pem) == ev._digest(good)
    fake = dict(F1=dict(expression_selected=False, reference="x", sha256="a" * 64))
    for changes, message in [
        (dict(status=pc.UNSIGNED), "unsigned draft"), (dict(signed=False), "unsigned draft"),
        (dict(authorized=1), "unsigned draft"), (dict(catalog_access_authorized=False), "unsigned draft"),
        (dict(count_release_authorized=True), "locked design"), (dict(allowlist=good["allowlist"][:-1]), "locked design"),
        (dict(excluded_gsm=[]), "locked design"), (dict(note=1), "unexpected fields"),
        (dict(custodian=" "), "custodian"), (dict(text_sha256=None), "text digest"),
        (dict(provenance_evidence=None), "provenance"), (dict(provenance_evidence=fake), "provenance"),
        (dict(utc_ts="2026-12-25T10:00:00"), "not UTC"), (dict(utc_ts="2999-01-01T00:00:00Z"), "future"),
    ]:
        with pytest.raises(ev.FreezeError, match=message):  # Even with a valid signature.
            ev.check_catalog_amendment(base.approve_amendment(private, tmp_path, **changes), pem)
    for bad in (base.approve_amendment(attacker, tmp_path), dict(good, custodian="other"),
                dict(good, signature=None)):
        with pytest.raises(ev.FreezeError, match="signature"):
            ev.check_catalog_amendment(bad, pem)
    for key in (None, b"junk"):
        with pytest.raises(ev.FreezeError, match="trusted"):
            ev.check_catalog_amendment(good, key)


# ---------------------------------------------------------------- strict parser


def test_parser_accepts_a_clean_catalog(allow):
    ids, names = allow(pack(tsv(GOOD)))
    assert (ids, names) == ([r[0] for r in GOOD], [r[1] for r in GOOD])
    assert allow(pack(tsv(GOOD)[:-1])) == (ids, names)  # No final newline.
    prefixed = [("GRCh38_" + i + ".12", "GRCh38_" + s, t) for i, s, t in GOOD]
    assert allow(pack(tsv(prefixed)))[0][0] == "GRCh38_ENSG00000000001.12"


def test_identity_is_checked_before_decompression(monkeypatch):
    raw = pack(tsv(GOOD))
    entry = entry_for(raw)
    monkeypatch.setattr(pc, "_inflate", lambda _: pytest.fail("decompressed"))
    with pytest.raises(pc.CatalogError, match="allowlist"):  # Not on the real allowlist.
        pc.parse_catalog_gzip_bytes(raw, entry)
    real = REAL["F1"]["GSM9824666"]
    with pytest.raises(pc.CatalogError, match="size"):
        pc.parse_catalog_gzip_bytes(raw, real)
    with pytest.raises(pc.CatalogError, match="digest"):
        pc.parse_catalog_gzip_bytes(bytes(real["size_bytes"]), real)
    for change in (dict(gsm="GSM8283916"), dict(filename="x"), dict(source_url="x"), dict(accession="x")):
        with pytest.raises(pc.CatalogError, match="allowlist"):
            pc.parse_catalog_gzip_bytes(raw, dict(real, **change))
    # An excluded section with the exact bytes of an included one.
    twin = dict(REAL["F2"]["GSM8283897"], gsm="GSM8283916", filename="GSM8283916_P5469_features.tsv.gz")
    with pytest.raises(pc.CatalogError, match="allowlist"):
        pc.parse_catalog_gzip_bytes(raw, twin)


def test_parser_rejects_bad_streams(allow, monkeypatch):
    raw = pack(tsv(GOOD))
    corrupt = bytearray(raw)
    corrupt[-6] ^= 1  # Checksum.
    for bad, message in [
        (raw + raw, "Extra gzip member"), (raw + b"\0", "trailing"), (raw + b"junk", "trailing"),
        (raw[:-4], "Truncated"), (bytes(corrupt), "Invalid gzip"), (tsv(GOOD), "Invalid gzip"),
        (pack(tsv(GOOD) + b"\xff\n"), "UTF-8"), (pack(tsv(GOOD).decode().encode("utf-16")), "UTF-8"),
        (pack(bytes(pc.MAX_BYTES + 1)), "Oversize"), (pack(b""), "number of catalog rows"),
    ]:
        with pytest.raises(pc.CatalogError, match=message):
            allow(bad)
    monkeypatch.setattr(pc, "MAX_ROWS", 4)
    with pytest.raises(pc.CatalogError, match="number of catalog rows"):
        allow(raw)


@pytest.mark.parametrize("line, message", [
    ("id\tname\tfeature_type", "feature type"),
    ("ENSG00000000009\tTP53", "three nonempty"),
    ("ENSG00000000009\tTP53\tGene Expression\t5", "three nonempty"),
    ("ENSG00000000009\t\tGene Expression", "three nonempty"),
    ("ENSG00000000009\t TP53\tGene Expression", "three nonempty"),
    ("ENSG00000000009\tTP53\tGene Expression\r", "three nonempty"),
    ("", "three nonempty"),
    ("ENSG00000000009\tTP53\tAntibody Capture", "feature type"),
    ("ENSG00000000009\tTP53\tgene expression", "feature type"),
    ("3\t0\t12", "feature type"),
    ("3\t0\tGene Expression", "numeric"),
    ("ENSG00000000009\t17\tGene Expression", "numeric"),
    ("ENSG00000000009\t1.5e3\tGene Expression", "numeric"),
    ("AAACCCAAGAAACACT-1\tTP53\tGene Expression", "barcode"),
    ("ENSG00000000009\tAAACCCAAGAAACACT\tGene Expression", "barcode"),
    ("ENSG00000000009\ts_016um_00001_00002-1\tGene Expression", "barcode"),
    ("ERCC-00002\tERCC-00002\tGene Expression", "control"),
    ("ENSG00000000009\tNegControlProbe_1\tGene Expression", "control"),
    ("ENSMUSG00000000009\tTrp53\tGene Expression", "not approved"),
    ("ENSG0000000009\tTP53\tGene Expression", "not approved"),
    ("TP53\tTP53\tGene Expression", "not approved"),
    ("ENSG00000000009\tTP 53\tGene Expression", "invalid symbol"),
    ("ENSG00000000009\tENSG00000000010\tGene Expression", "ambiguous identity"),
    ("ENSG00000000001\tTP53\tGene Expression", "duplicate gene ID"),
    ("ENSG00000000001.2\tTP53\tGene Expression", "duplicate gene ID"),
    ("ENSG00000000009\tA1BG\tGene Expression", "duplicate symbol"),
    ("ENSG00000000009\tGRCh38_A1BG\tGene Expression", "duplicate symbol"),
])
def test_parser_rejects_bad_rows(allow, line, message):
    with pytest.raises(ev.FreezeError, match="row 6") as error:
        allow(pack(tsv(GOOD) + line.encode() + b"\n"))
    assert message in str(error.value)
    # The message must not carry catalog content to the prediction team.
    assert not any(f and f in str(error.value) for f in line.split("\t") if len(f) > 4 and f != "Gene Expression")


def test_real_gene_names_resembling_controls_pass():
    names = ["ERCC1", "ERCC6L2", "NEGR1", "CAT", "TAC1", "ACTA2", "TTTY14"]
    ev.check_catalog_rows([f"ENSG{i:011d}" for i in range(len(names))], names)
    ev.check_catalog_rows(list(ENSEMBL.values()), list(ENSEMBL))


# ---------------------------------------------------------------- authorized read


@pytest.fixture
def custodian(tmp_path, monkeypatch, keys):  # noqa: F811
    """39 synthetic catalogs under the authorized file names, with a synthetic allowlist."""
    source = tmp_path / "custodian"
    source.mkdir()
    allowed, data = copy.deepcopy(REAL), base.synthetic_catalogs()
    for cohort, sections in allowed.items():
        for gsm, entry in sections.items():
            raw = pack(tsv(catalog_rows(*data[cohort][gsm])))
            (source / entry["filename"]).write_bytes(raw)
            entry.update(size_bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest())
    monkeypatch.setattr(ev, "catalog_allowlist", lambda: allowed)
    (tmp_path / "release").mkdir()
    return source, tmp_path / "release", base.approve_amendment(keys[0][0], tmp_path), tmp_path


def test_nothing_is_opened_without_a_valid_signature(custodian, keys):  # noqa: F811
    source, release, good, tmp = custodian
    draft = dict(pc.draft_amendment("0" * 64))
    for bad in (draft, dict(draft, signed=True, authorized=True, catalog_access_authorized=True, status="SIGNED"),
                base.approve_amendment(keys[1][0], tmp), dict(good, custodian="x"), {}, None):
        with base.no_reads("custodian"), pytest.raises(ev.FreezeError):
            pc.read_catalogs(source, bad, keys[0][1], tmp / "access.jsonl", release)
        assert not (tmp / "access.jsonl").exists()


def test_read_write_and_rebuild(custodian, keys):  # noqa: F811
    source, release, amendment, tmp = custodian
    pem = keys[0][1]
    result = pc.read_catalogs(source, amendment, pem, tmp / "access.jsonl", release)
    log = [json.loads(x) for x in (tmp / "access.jsonl").read_bytes().splitlines()]
    assert log == result["F1"]["log"] + result["F2"]["log"] and len(log) == 78
    assert all(set(e) == set(ev.LOG_FIELDS) and e["operator"] == "custodian" for e in log)
    assays = pc.write_assays(release, result, amendment, pem)
    for cohort, n in (("F1", 16), ("F2", 23)):
        a = assays[cohort]
        assert a["count_matrices_opened"] == a["barcodes_opened"] == []
        assert a["catalog_objects_opened"] == n and "rna_files_touched" not in a
    # The STPath vocabulary is the ordered union of both panels, known before either is written.
    union = pc.panel_union(release, pem)
    assert union == [PANEL[i] for i in base.KEPT] and not (release / "panels").exists()
    panels = pc.write_panels(release, pem, dict(VOCAB, stpath=dict(VOCAB["stpath"], vocabulary=union)))
    for cohort in ("F1", "F2"):
        p = panels[cohort]
        assert p["panel_indices"] == base.KEPT and p["programs"] == base.PROGRAMS
        assert len(p["omissions"]) == 1321 - base.GENES
        gap = next(o for o in p["omissions"] if o["phase3_index"] == 7)
        assert gap["missing_sections"] and gap["missing_sections"] != p["sections"]
        columns = json.loads((release / f"panels/{cohort}_column_map.json").read_bytes())
        for gsm, section in columns["sections"].items():
            rows = result[cohort]["catalogs"][gsm]
            assert [ev._strip(rows["symbols"][c]) for c in section["columns"]] == p["symbols"]
            assert set(section["matched_by"]) == {"gene_ids"}
    names = ev._scan(release)  # Every path passes the freeze name rules.
    assert len(names) == 39 + 1 + 2 + 2 + 4 and not any(n.endswith(".gz") for n in names)
    raw = {hashlib.sha256((source / n).read_bytes()).hexdigest() for n in os.listdir(source)}
    assert not raw & {hashlib.sha256((release / n).read_bytes()).hexdigest() for n in names}
    # Nothing is replaced, and a log belongs to one attempt.
    with pytest.raises(FileExistsError):
        pc.write_assays(release, result, amendment, pem)
    with pytest.raises(FileExistsError):
        pc.read_catalogs(source, amendment, pem, tmp / "access.jsonl", release)
    # A changed catalog is caught before a panel is built from it.
    path = release / "catalogs/F1/GSM9824666.json"
    path.write_bytes(path.read_bytes().replace(b"OFFPANEL1", b"OFFPANEL2"))
    with pytest.raises(ev.FreezeError, match="Digest mismatch"):
        pc.write_panels(release, pem, VOCAB)


def test_source_folder_must_be_exact(custodian, keys):  # noqa: F811
    source, release, amendment, tmp = custodian
    pem = keys[0][1]

    def refused(message, folder=source, log=tmp / "access.jsonl"):
        with base.no_reads("custodian"), pytest.raises((ev.FreezeError, OSError), match=message):
            pc.read_catalogs(folder, amendment, pem, log, release)

    for name in ("GSM9824666_x_matrix.mtx.gz", "GSM9824666_x_barcodes.tsv.gz", "x.h5", "x.h5ad",
                 "GSE250346_features.tsv.gz"):
        (source / name).write_bytes(b"x")
        refused("denied object")
        (source / name).unlink()
    twin = source / "GSM8283916_P5469_features.tsv.gz"
    twin.write_bytes(b"x")
    refused("exactly the authorized")
    twin.unlink()
    refused("denied name", folder=tmp / "staging_f")
    refused("outside the source", log=source / "access.jsonl")
    refused("apart", log=release / "access.jsonl")
    first = source / REAL["F1"]["GSM9824666"]["filename"]
    first.rename(tmp / "moved")
    refused("exactly the authorized")
    os.link(tmp / "moved", first)
    refused("Hard link")


def test_first_anomaly_stops_and_is_logged(custodian, keys):  # noqa: F811
    source, release, amendment, tmp = custodian
    second = source / REAL["F1"]["GSM9824667"]["filename"]
    raw = bytearray(second.read_bytes())
    raw[-1] ^= 1
    second.write_bytes(raw)
    with pytest.raises(pc.CatalogError, match="digest mismatch"):
        pc.read_catalogs(source, amendment, keys[0][1], tmp / "access.jsonl", release)
    log = [json.loads(x) for x in (tmp / "access.jsonl").read_bytes().splitlines()]
    assert [(e["gsm"], e["outcome"]) for e in log] == [
        ("GSM9824666", "ATTEMPT"), ("GSM9824666", "ACCEPTED"),
        ("GSM9824667", "ATTEMPT"), ("GSM9824667", "REJECTED")]
    assert not os.listdir(release)


def test_frozen_release_is_refused(custodian, keys):  # noqa: F811
    _, release, amendment, _ = custodian
    (release / "FREEZE.sha256").write_bytes(b"")
    with pytest.raises(pc.CatalogError, match="Frozen"):
        pc.write_assays(release, {}, amendment, keys[0][1])


# ---------------------------------------------------------------- panel rules


def cohort_catalogs(cohort="F1"):
    return {g: dict(gene_ids=list(i), symbols=list(s)) for g, (i, s) in base.synthetic_catalogs()[cohort].items()}


def test_match_priority_and_conflicts():
    panel, ens = ["AAA", "BBB"], {"AAA": "ENSG00000000001", "BBB": "ENSG00000000002"}

    def match(rows):
        return ev.match_panel([r[0] for r in rows], [r[1] for r in rows], panel, ens)

    # Gene ID first, even for a renamed gene. Then the symbol. Then an Ensembl feature name.
    assert match([("ENSG00000000002.7", "OLD"), ("GRCh38_ENSG00000000001", "GRCh38__AAA")]) == {
        "AAA": (1, "gene_ids"), "BBB": (0, "gene_ids")}
    assert match([("custom1", "AAA"), ("custom2", "ENSG00000000002.4")]) == {
        "AAA": (0, "symbol"), "BBB": (1, "var_names")}
    assert match([("ENSG00000000001", "AAA")]) == {"AAA": (0, "gene_ids")}
    for rows, message in [
        ([("ENSG00000000009", "AAA")], "Conflicting"),
        ([("ENSG00000000001", "OLD"), ("ENSG00000000009", "AAA")], "Ambiguous"),
        ([("ENSG00000000001", "BBB"), ("ENSG00000000002", "AAA")], "Ambiguous"),
        ([("ENSG00000000001", "X"), ("ENSG00000000001.2", "Y")], "Duplicate"),
        ([("a", "AAA"), ("b", "GRCh38_AAA")], "Duplicate"),
    ]:
        with pytest.raises(ev.FreezeError, match=message):
            match(rows)
    with pytest.raises(ev.FreezeError, match="reuse"):
        ev.match_panel(["ENSG00000000001"], ["X"], panel, dict.fromkeys(panel, "ENSG00000000001"))


def test_matching_agrees_with_phase3_rules():
    """Compare with the lookup in Phase 3 run.py on catalogs that both accept."""
    for cohort in ("F1", "F2"):
        for c in cohort_catalogs(cohort).values():
            ids = [re.sub(r"^GRCh38_+", "", i).split(".")[0] for i in c["gene_ids"]]
            expected = {g: ids.index(ENSEMBL[g]) for g in PANEL if ENSEMBL[g] in ids}
            found = ev.match_panel(c["gene_ids"], c["symbols"], PANEL, ENSEMBL)
            assert {g: col for g, (col, _) in found.items()} == expected


def test_panel_needs_every_section():
    catalogs = cohort_catalogs()
    panel, _ = pc.build_cohort_panel("F1", catalogs, VOCAB)
    assert panel["symbols"] == [PANEL[i] for i in base.KEPT] and panel["imputed_genes"] == 0
    assert len(ev.cohort_support("F1")) == 10 and len(panel["sections"]) == 16  # Sensitivities count.
    sensitivity = next(g for g in catalogs if g not in ev.cohort_support("F1"))
    for bad in ({k: v for k, v in catalogs.items() if k != sensitivity}, dict(catalogs, GSM8283916=catalogs[sensitivity])):
        with pytest.raises(ev.FreezeError, match="exactly its included sections"):
            pc.reconstruct_cohort_panel("F1", bad, MANIFEST)

    def without(index):
        c = copy.deepcopy(catalogs)
        i = [ev._stable(x) for x in c[sensitivity]["gene_ids"]].index(ENSEMBL[PANEL[index]])
        for column in c[sensitivity].values():
            column.pop(i)
        return c

    # A gap in one sensitivity section removes a free gene and is logged. A program gene stops.
    smaller, _ = pc.build_cohort_panel("F1", without(5), VOCAB)
    assert smaller["panel_indices"] == [i for i in base.KEPT if i != 5]
    assert next(o for o in smaller["omissions"] if o["phase3_index"] == 5)["missing_sections"] == [sensitivity]
    for index in sorted(base.NEEDED)[:3]:
        with pytest.raises(ValueError, match="lacks required gene"):
            pc.build_cohort_panel("F1", without(index), VOCAB)
    assert len(base.NEEDED) == 32


def test_reordered_catalog_changes_columns_not_the_panel():
    catalogs = cohort_catalogs()
    panel, columns = pc.reconstruct_cohort_panel("F1", catalogs, MANIFEST)
    first = next(iter(catalogs))
    catalogs[first] = {k: v[::-1] for k, v in catalogs[first].items()}
    again, moved = pc.reconstruct_cohort_panel("F1", catalogs, MANIFEST)
    assert again == panel and moved["sections"][first] != columns["sections"][first]


def test_model_gap_never_prunes_the_panel():
    catalogs = cohort_catalogs()
    gene = PANEL[5]
    for model in ev.EXTERNAL:
        gap = dict(VOCAB, **{model: dict(VOCAB[model], vocabulary=[g for g in PANEL if g != gene])})
        with pytest.raises(ev.FreezeError, match=f"{model} lacks panel genes.*{gene}.*Never prune"):
            pc.build_cohort_panel("F1", catalogs, gap)
    for bad in ({}, {"molf": VOCAB["molf"]}, dict(VOCAB, molf=dict(VOCAB["molf"], vocabulary=PANEL + PANEL[:1])),
                dict(VOCAB, molf=dict(VOCAB["molf"], vocabulary_file_sha256="x"))):
        with pytest.raises(ev.FreezeError):
            pc.build_cohort_panel("F1", catalogs, bad)


def test_command_line_refuses_the_draft(tmp_path, keys):  # noqa: F811
    (tmp_path / "key.pem").write_bytes(keys[0][1])
    with base.no_reads("nowhere"), pytest.raises(ev.FreezeError, match="unsigned draft"):
        pc.main(["read", "--source", str(tmp_path / "nowhere"), "--release", str(tmp_path / "release"),
                 "--amendment", str(HERE / pc.DRAFT), "--public-key", str(tmp_path / "key.pem"),
                 "--log", str(tmp_path / "log.jsonl")])
    assert not (tmp_path / "log.jsonl").exists()


# ---------------------------------------------------------------- V2 amendment and Space Ranger rules


approve_v2 = base.approve_amendment_v2


def test_v2_amendment_must_be_complete_and_signed(keys, tmp_path):  # noqa: F811
    (private, pem), (attacker, _) = keys
    good = approve_v2(private, tmp_path)
    assert ev.check_catalog_amendment(good, pem) == ev._digest(good)
    draft = pc.draft_amendment_v2()
    assert draft["status"] == pc.UNSIGNED and draft["amends"]["phase4_protocol_v2_design"] == ev.DESIGN_V2
    assert draft["amends"]["phase4_protocol.json"] == ev.UNBOUND_PROTOCOL
    evidence, prior = good["provenance_evidence"], good["prior_access_record"]
    changes = [
        (dict(status=pc.UNSIGNED), "unsigned draft"), (dict(catalog_access_authorized=False), "unsigned draft"),
        (dict(count_release_authorized=True), "locked design"), (dict(allowlist=good["allowlist"][1:]), "locked design"),
        (dict(parser=dict(good["parser"], header=True)), "locked design"), (dict(version="1.1"), "fields"),
        (dict(version="3.0"), "fields"), (dict(provenance_evidence=None), "provenance"),
        (dict(provenance_evidence=dict(evidence, F2=dict(evidence["F2"], reference=" "))), "provenance"),
        (dict(provenance_evidence=dict(evidence, F2=dict(evidence["F2"], expression_selected=True))), "provenance"),
        (dict(provenance_evidence=dict(evidence, F2=dict(evidence["F2"], sha256="0" * 64))), "GEO records"),
        (dict(provenance_evidence=dict(evidence, F1=dict(evidence["F1"], reference="GSE1"))), "GEO records"),
        (dict(prior_access_record=None), "zero prior access"),
        (dict(prior_access_record=dict(prior, zero_count_access=False)), "zero prior access"),
        (dict(custodian=""), "custodian"), (dict(utc_ts="2999-01-01T00:00:00Z"), "future"),
    ]
    for change, message in changes:  # Even with a valid signature.
        with pytest.raises(ev.FreezeError, match=message):
            ev.check_catalog_amendment(approve_v2(private, tmp_path, **change), pem)
    with pytest.raises(ev.FreezeError, match="unsigned draft"):
        ev.check_catalog_amendment(draft, pem)
    for bad in (approve_v2(attacker, tmp_path), dict(good, custodian="other"), dict(good, signature=None)):
        with pytest.raises(ev.FreezeError, match="signature"):
            ev.check_catalog_amendment(bad, pem)


def check_v2(rows, cohort="F2"):
    return ev.check_catalog_rows_v2([r[0] for r in rows], [r[1] for r in rows], cohort, MANIFEST)


VIRAL = [("HPV16_E6", "HPV16_E6"), ("hpv18-E7.1", "E7"), ("HPV31", "HPV31"), ("HPV33_E1_E4", "E1^E4"),
         ("HPV35_L1", "E7")]
CLEAN = [(r[0], r[1]) for r in GOOD]


def test_v2_accepts_and_logs_declared_viral_rows():
    notes = check_v2(CLEAN + VIRAL)
    assert notes["non_human_viral_rows"] == [
        dict(row=i, gene_id=g, symbol=s) for i, (g, s) in enumerate(VIRAL, 6)]
    assert notes["non_panel_duplicate_symbols"] == [
        dict(symbol="E7", rows=[7, 10], gene_ids=["hpv18-E7.1", "HPV35_L1"])]
    for row in VIRAL:  # F1 declares no viral genome.
        with pytest.raises(ev.FreezeError, match="row 6: gene ID is not approved"):
            check_v2(CLEAN + [row], "F1")


@pytest.mark.parametrize("row, message", [
    (("HPV52_E6", "E6"), "not approved"), (("HPV160_E6", "E6"), "not approved"), (("HPV1", "E6"), "not approved"),
    (("xHPV16", "E6"), "not approved"), (("HPV16 E6", "E6"), "not approved"), (("HPV16\u0660", "E6"), "not approved"),
    (("EBV_LMP1", "LMP1"), "not approved"), (("gene1", "TP53"), "not approved"),
    (("ENSMUSG00000000009", "Trp53"), "not approved"),
    (("ERCC-00002", "ERCC-00002"), "control"), (("DEPRECATED_ENSG00000000009", "X"), "control"),
    (("GRCh38_ERCC-00002", "X"), "control"), (("HPV16_E6", "NegControl_1"), "control"),
    (("AAACCCAAGAAACACT-1", "TP53"), "barcode"), (("HPV16_E6", "AAACCCAAGAAACACT"), "barcode"),
    (("3", "0"), "numeric"), (("HPV16_E6", "12"), "numeric"),
    (("ENSG00000000001.9", "TP53"), "duplicate gene ID"), (("GRCh38_ENSG00000000001", "TP53"), "duplicate gene ID"),
    (("ENSG00000000009", "HPV16_E6"), "ambiguous identity"), (("HPV16_E6", "ENSG00000000009"), "ambiguous identity"),
    (("ENSG00000000009", "ENSG00000000010"), "ambiguous identity"),
    (("HPV16_E6", PANEL[0]), "panel symbol"), (("HPV16_E6", PANEL[0].lower()), "panel symbol"),
])
def test_v2_rejects_bad_rows(row, message):
    with pytest.raises(ev.FreezeError, match="row 6: .*" + message):
        check_v2(CLEAN + [row])


def test_v2_viral_ids_are_unique():
    with pytest.raises(ev.FreezeError, match="row 7: duplicate gene ID"):
        check_v2(CLEAN + [("HPV16_E6", "a"), ("hpv16_e6", "b")])


def test_v2_duplicate_symbols_only_off_the_panel():
    extra = [("ENSG00000284770", "TBCE"), ("ENSG00000285053", "TBCE"), ("ENSG00000015479", "MATR3"),
             ("ENSG00000280987", "GRCh38_MATR3")]
    assert not {"TBCE", "MATR3"} & set(PANEL)
    for cohort in ("F1", "F2"):
        notes = check_v2(CLEAN + extra, cohort)
        assert notes["non_human_viral_rows"] == []
        assert [(d["symbol"], d["rows"]) for d in notes["non_panel_duplicate_symbols"]] == [
            ("TBCE", [6, 7]), ("MATR3", [8, 9])]
    symbol = PANEL[5]
    for pair in [
        [(ENSEMBL[symbol], symbol), ("ENSG00000999999", symbol)],  # A panel symbol twice.
        [("ENSG00000999998", symbol), ("ENSG00000999999", symbol)],  # Neither ID is the panel gene.
        [(ENSEMBL[symbol], "RENAMED"), ("ENSG00000999999", "RENAMED")],  # A renamed panel gene.
    ]:
        for rows in (pair, pair[::-1]):
            with pytest.raises(ev.FreezeError, match="row 7: duplicate symbol affects a panel gene"):
                check_v2(CLEAN + rows)
    with pytest.raises(ev.FreezeError, match="duplicate gene ID"):
        check_v2(CLEAN + [(ENSEMBL[symbol], symbol), (ENSEMBL[symbol] + ".4", "OTHER")])


@pytest.mark.parametrize("line, message", [
    ("id\tname\tfeature_type", "feature type"), ("ENSG00000000009\tTP53\tGene Expression\t5", "three nonempty"),
    ("HPV16_E6\tE6\tAntibody Capture", "feature type"), ("3\t0\t12", "feature type"),
    ("HPV52_E6\tE6\tGene Expression", "not approved"),
])
def test_v2_parser_uses_the_section_cohort(monkeypatch, line, message):
    def parse(raw, cohort, gsm, version):
        entry = entry_for(raw, gsm)
        monkeypatch.setattr(ev, "catalog_allowlist", lambda: {cohort: {gsm: entry}})
        return pc.parse_catalog_gzip_bytes(raw, entry, version)

    good = pack(tsv(GOOD + catalog_rows(*zip(*VIRAL))))
    assert parse(good, "F2", "GSM8283897", "2.0")[0][-1] == "HPV35_L1"
    for cohort, gsm, version in (("F1", "GSM9824666", "2.0"), ("F2", "GSM8283897", "1.1")):
        with pytest.raises(ev.FreezeError, match="not approved"):
            parse(good, cohort, gsm, version)
    with pytest.raises(ev.FreezeError, match="Unknown amendment"):
        parse(good, "F2", "GSM8283897", "9")
    with pytest.raises(ev.FreezeError, match="row 6.*" + message):
        parse(pack(tsv(GOOD) + line.encode() + b"\n"), "F2", "GSM8283897", "2.0")


def v2_catalogs():
    """The V1 synthetic catalogs plus shared off-panel symbols and, in F2, viral rows."""
    out = base.synthetic_catalogs()
    shared = [("ENSG00000284770", "TBCE"), ("ENSG00000285053", "TBCE")]
    return {c: {g: tuple(a + list(b) for a, b in zip(rows, zip(*(VIRAL * (c == "F2") + shared))))
                for g, rows in v.items()} for c, v in out.items()}


def test_v2_read_write_and_rebuild(tmp_path, monkeypatch, keys):  # noqa: F811
    private, pem = keys[0]
    source, release = tmp_path / "custodian", tmp_path / "release"
    source.mkdir(), release.mkdir()
    allowed, data = copy.deepcopy(REAL), v2_catalogs()
    for cohort, sections in allowed.items():
        for gsm, entry in sections.items():
            raw = pack(tsv(catalog_rows(*data[cohort][gsm])))
            (source / entry["filename"]).write_bytes(raw)
            entry.update(size_bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest())
    monkeypatch.setattr(ev, "catalog_allowlist", lambda: allowed)
    amendment = approve_v2(private, tmp_path)
    for bad in (pc.draft_amendment_v2(), approve_v2(keys[1][0], tmp_path)):
        with base.no_reads("custodian"), pytest.raises(ev.FreezeError):
            pc.read_catalogs(source, bad, pem, tmp_path / "access.jsonl", release)
    # The V1.1 rules still stop on the first shared symbol.
    with pytest.raises(ev.FreezeError, match="duplicate symbol"):
        pc.read_catalogs(source, base.approve_amendment(private, tmp_path), pem, tmp_path / "v1.jsonl", release)
    result = pc.read_catalogs(source, amendment, pem, tmp_path / "access.jsonl", release)
    pc.write_assays(release, result, amendment, pem)
    assert (release / ev.AMENDMENT_V2).exists() and not (release / ev.AMENDMENT).exists()
    for cohort, n in (("F1", 0), ("F2", len(VIRAL))):
        for path in (release / "catalogs" / cohort).iterdir():
            notes = json.loads(path.read_bytes())["reference_rows"]
            assert len(notes["non_human_viral_rows"]) == n
            assert "TBCE" in [d["symbol"] for d in notes["non_panel_duplicate_symbols"]]
    panels = pc.write_panels(release, pem, VOCAB)
    for cohort in ("F1", "F2"):
        assert panels[cohort]["panel_indices"] == base.KEPT
        columns = json.loads((release / f"panels/{cohort}_column_map.json").read_bytes())
        for gsm, section in columns["sections"].items():
            c = result[cohort]["catalogs"][gsm]
            assert [ev._stable(c["gene_ids"][i]) for i in section["columns"]] == [
                ENSEMBL[g] for g in panels[cohort]["symbols"]]


def test_v2_panel_never_uses_a_viral_or_shared_row():
    rows = [("HPV16_E6", "E6"), ("ENSG00000284770", "TBCE"), (ENSEMBL[PANEL[0]], "RENAMED"),
            ("ENSG00000285053", "TBCE"), ("ENSG00000999999", "X")]
    ids, names = map(list, zip(*rows))
    found = ev.match_panel_v2(ids, names, PANEL, ENSEMBL, check_v2(rows))
    assert found == {PANEL[0]: (2, "gene_ids")}
    # A panel symbol under another gene ID stops, also when it appears once.
    rows[-1] = ("ENSG00000999999", PANEL[1])
    ids, names = map(list, zip(*rows))
    with pytest.raises(ev.FreezeError, match="Conflicting"):
        ev.match_panel_v2(ids, names, PANEL, ENSEMBL, check_v2(rows))


def test_v2_catalogs_must_disclose_their_rows():
    def catalogs():
        return {g: dict(gene_ids=i, symbols=s, reference_rows=ev.check_catalog_rows_v2(i, s, "F2", MANIFEST))
                for g, (i, s) in v2_catalogs()["F2"].items()}

    good = catalogs()
    panel, _ = pc.build_cohort_panel("F2", good, VOCAB)
    assert panel["panel_indices"] == base.KEPT
    first = min(good)
    good[first]["reference_rows"]["non_human_viral_rows"].pop()
    with pytest.raises(ev.FreezeError, match="does not disclose"):
        pc.build_cohort_panel("F2", good, VOCAB)
    good = catalogs()
    del good[first]["reference_rows"]
    with pytest.raises(ev.FreezeError, match="two amendments"):
        pc.build_cohort_panel("F2", good, VOCAB)
