# Phase 4 Catalog-Read Amendment V1.1 (Option B)

**DRAFT — UNSIGNED — GRANTS NO READ ACCESS**

Drafted 2026-12-25. Nobody may open a catalog on the strength of this file.
The machine-readable draft is [catalog_amendment_v1_1_draft.json](catalog_amendment_v1_1_draft.json).
It records `signed: false`, `authorized: false`, `catalog_access_authorized: false` and
`count_release_authorized: false`.

## 1. What this amends

Protocol V1 §2 requires a count-free feature list for every included section. V1 also marks each
staged list as opaque, so the panels cannot be built under V1. This amendment adds one exception to
§§2 and 5: a custodian may read 39 named gene catalogs. Everything else in V1 stays in force.

V1 is not edited. These digests must stay unchanged.

| V1 item | SHA-256 |
|---|---|
| PHASE4_PROTOCOL.md | `5c5732f8ce6e8b9cf8b2cd4e61926c36324183cb7c85dea8c60e7c5d22734a9f` |
| phase4_protocol.json, winners unbound | `af22a65951c6face7fe951ebf88426771665bef91f6eaf0f441927d16da25fd9` |
| Machine design digest | `38f7696f0ca7e44a97c8c62c5d20ce5d89a100c648acbf48db2e8182568e8231` |

## 2. What stays sealed

- Count release remains unauthorized. This amendment never changes `count_release_authorized: false`.
- Deny any name containing `matrix`, `barcodes`, `.h5`, `.h5ad`, `.hdf5`, `.mtx`, `.loom` or `GSE250346`.
- Deny the staged tree. Use independent read-only copies from the exact GEO URLs in §6.
- Deny redirects outside the allowlist and archives of mixed content.
- Deny GSM8283916, GSM8283918, GSM8348695, GSM9701483, GSM9701484 and the scRNA-seq libraries
  GSM8693473–GSM8693483.

GSM8283916 and GSM8283918 have the same catalog bytes as included F2 sections. A digest therefore
cannot identify a section. Require the accession, GSM, filename, URL, size and digest together.

## 3. Reader rules

Use only `phase4_catalogs.py`. It checks the coordinator's Ed25519 signature before it touches a path.

1. Match the compressed size and SHA-256 before decompression.
2. Accept one complete gzip member. Reject extra members, trailing bytes and oversize output.
3. Require strict UTF-8 TSV without a header. Require three nonempty fields: ID, symbol, feature type.
4. Require the literal `Gene Expression` and an `ENSG` identifier in every row.
5. Reject numeric values, barcodes, controls, spike-ins, duplicates and ambiguous identities.
6. Stop at the first anomaly. Quarantine the object and review the possible exposure.

**Decide before signature: duplicate symbols.** V1 rejects nonunique feature names, and the reader does
the same. Some whole-transcriptome references give one symbol to two Ensembl IDs. If a real catalog
does so, the reader stops and no panel is built. Changing this rule after a read would not be
prospective. Confirm the rule or amend it before signing.

## 4. Provenance requirement

Syntax cannot show how the exporter chose the genes. Before signature, record independent evidence for
each cohort that the exporter did not select genes by observed expression. The signed file must hold a
reference and a digest for each cohort. Without both, the reader refuses to start.

## 5. Records

- Keep a catalog access log separate from any count access record. Use a new log for each attempt.
- Log the UTC time, operator, code digest, amendment digest, source identity and outcome. Log each
  attempt before the object is opened. Keep the logs of failed attempts.
- Preserve every historical `zero_rna_count_access` record unchanged. Catalog access is not count
  access. Never claim that the custodian opened zero opaque objects.
- Write only normalized metadata under `catalogs/F1/<GSM>.json` and `catalogs/F2/<GSM>.json`.
  Never copy or rename a raw catalog into the release root.
- Build both panels from those members under the V1 §2 rules. The freeze verifier rebuilds them.
  Never impute a gene, and never prune a panel to fit a model.

## 6. Exact allowlist: 39 sections

All identities come from the two staging inventories. No catalog byte was read to write this table.

| Inventory | SHA-256 |
|---|---|
| manifests/gse335979.json | `1284dbddc998d99f809649d60d69612f8401e109fff774e397d403bbf4b13633` |
| manifests/gse268014.json | `bb7e00df6cb29ac2024f98e944d12e0f592ccf743735b8ad7b4e4aac9cfc2216` |

### F1, GSE335979: 16 sections

| Accession | GSM | Filename and source URL | Bytes | SHA-256 |
|---|---|---|---:|---|
| GSE335979 | GSM9824666 | [GSM9824666_1013Y_A6_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9824nnn/GSM9824666/suppl/GSM9824666_1013Y_A6_features.tsv.gz) | 156435 | `700dcde422fea82db52fc483e1b7aa1335607444e998c377ec43be6600b9f557` |
| GSE335979 | GSM9824667 | [GSM9824667_1385_A7_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9824nnn/GSM9824667/suppl/GSM9824667_1385_A7_features.tsv.gz) | 156435 | `fc7f9457bece19512c6d022cfb0d808015a8b80a051072bfdc9a074df06fef06` |
| GSE335979 | GSM9824668 | [GSM9824668_1512_D8_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9824nnn/GSM9824668/suppl/GSM9824668_1512_D8_features.tsv.gz) | 156435 | `5a62934073c59ab5eb627b9edb302c3ab05a78a93387cdddfa64079608f15b1f` |
| GSE335979 | GSM9824669 | [GSM9824669_1756_D1_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9824nnn/GSM9824669/suppl/GSM9824669_1756_D1_features.tsv.gz) | 156435 | `4adf3a057d8a371743d5ed169e1be5434606af2cfe1c2855271c742972117d1f` |
| GSE335979 | GSM9824670 | [GSM9824670_2721_D7_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9824nnn/GSM9824670/suppl/GSM9824670_2721_D7_features.tsv.gz) | 156435 | `36bcd3fdb4a1c3d92daadbef0e8c4ee996334a20be9837b0026253f56979803c` |
| GSE335979 | GSM9824671 | [GSM9824671_3192Y_D2_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9824nnn/GSM9824671/suppl/GSM9824671_3192Y_D2_features.tsv.gz) | 156435 | `c80486d07f6da381df5904bbc314c6f7b03ce0a15bb6987ece49509c109dd27d` |
| GSE335979 | GSM9824672 | [GSM9824672_5893_A8_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9824nnn/GSM9824672/suppl/GSM9824672_5893_A8_features.tsv.gz) | 156435 | `edf873e21b13432808f485efdf218bdf11359bd29c23002dadade2c9a73774a3` |
| GSE335979 | GSM9824673 | [GSM9824673_845Y_A2_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9824nnn/GSM9824673/suppl/GSM9824673_845Y_A2_features.tsv.gz) | 156435 | `7b482ed85eab258dfac6caf490b886cf33857fafb0c5920516fa96341c08a60b` |
| GSE335979 | GSM9824674 | [GSM9824674_BEB19014A053_A1_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9824nnn/GSM9824674/suppl/GSM9824674_BEB19014A053_A1_features.tsv.gz) | 156435 | `9a43845f776418c0f1fdff36b28d1de9d4c1e2bb95134b4acc348736b7d29b02` |
| GSE335979 | GSM9824675 | [GSM9824675_BEB19070A062_D3_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9824nnn/GSM9824675/suppl/GSM9824675_BEB19070A062_D3_features.tsv.gz) | 156435 | `086825f5388281d62ce2023b2274c467e4959aa1cb17303b52a019753cc8aacc` |
| GSE335979 | GSM9824676 | [GSM9824676_BEB19137A041_D6_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9824nnn/GSM9824676/suppl/GSM9824676_BEB19137A041_D6_features.tsv.gz) | 156435 | `5799e47a3713056b06c788863509e3d1623ab20d6c9a21f2d3a992a9efad3b7d` |
| GSE335979 | GSM9824677 | [GSM9824677_BEB21171A008_A3_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9824nnn/GSM9824677/suppl/GSM9824677_BEB21171A008_A3_features.tsv.gz) | 156435 | `09433b27ee647486a25b7ea290edc4552216feb4e20beaa1c42a5ba865e8016d` |
| GSE335979 | GSM9824678 | [GSM9824678_Hct15HAAA038_D5_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9824nnn/GSM9824678/suppl/GSM9824678_Hct15HAAA038_D5_features.tsv.gz) | 156435 | `eb4fb7f7150850423ec884b554b9a87728ed81a63215cb73c2b2a586be571e3e` |
| GSE335979 | GSM9824679 | [GSM9824679_Hct15HABA021_A5_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9824nnn/GSM9824679/suppl/GSM9824679_Hct15HABA021_A5_features.tsv.gz) | 156435 | `51498ae48d04365b7def1c592338e547917469257a902ee33f486d13d62363ad` |
| GSE335979 | GSM9824680 | [GSM9824680_HCT17HFKA030_A4_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9824nnn/GSM9824680/suppl/GSM9824680_HCT17HFKA030_A4_features.tsv.gz) | 156435 | `26201f4d4e4049b4098b95442b733df4130e91c7c87a39381ac1320c404571df` |
| GSE335979 | GSM9824681 | [GSM9824681_HCTZZVA029_D4_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9824nnn/GSM9824681/suppl/GSM9824681_HCTZZVA029_D4_features.tsv.gz) | 156435 | `a20d19725fd37129cd5d2834c90301ffd1a8f14d06dc5f510e39926a0e9254e0` |

### F2, GSE268014: 23 sections

| Accession | GSM | Filename and source URL | Bytes | SHA-256 |
|---|---|---|---:|---|
| GSE268014 | GSM8283897 | [GSM8283897_P5909_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8283nnn/GSM8283897/suppl/GSM8283897_P5909_features.tsv.gz) | 315353 | `37f8a88a1fe340e9209bdff01a07c94910640b8ed8dd6c79269e1602a2eec15c` |
| GSE268014 | GSM8283898 | [GSM8283898_P5903_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8283nnn/GSM8283898/suppl/GSM8283898_P5903_features.tsv.gz) | 315353 | `37f8a88a1fe340e9209bdff01a07c94910640b8ed8dd6c79269e1602a2eec15c` |
| GSE268014 | GSM8283899 | [GSM8283899_P5767_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8283nnn/GSM8283899/suppl/GSM8283899_P5767_features.tsv.gz) | 315353 | `37f8a88a1fe340e9209bdff01a07c94910640b8ed8dd6c79269e1602a2eec15c` |
| GSE268014 | GSM8283900 | [GSM8283900_P5766_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8283nnn/GSM8283900/suppl/GSM8283900_P5766_features.tsv.gz) | 315353 | `37f8a88a1fe340e9209bdff01a07c94910640b8ed8dd6c79269e1602a2eec15c` |
| GSE268014 | GSM8283901 | [GSM8283901_P5764_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8283nnn/GSM8283901/suppl/GSM8283901_P5764_features.tsv.gz) | 315353 | `37f8a88a1fe340e9209bdff01a07c94910640b8ed8dd6c79269e1602a2eec15c` |
| GSE268014 | GSM8283902 | [GSM8283902_P5756_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8283nnn/GSM8283902/suppl/GSM8283902_P5756_features.tsv.gz) | 315353 | `37f8a88a1fe340e9209bdff01a07c94910640b8ed8dd6c79269e1602a2eec15c` |
| GSE268014 | GSM8283903 | [GSM8283903_P5751_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8283nnn/GSM8283903/suppl/GSM8283903_P5751_features.tsv.gz) | 315353 | `37f8a88a1fe340e9209bdff01a07c94910640b8ed8dd6c79269e1602a2eec15c` |
| GSE268014 | GSM8283904 | [GSM8283904_P5736_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8283nnn/GSM8283904/suppl/GSM8283904_P5736_features.tsv.gz) | 315353 | `37f8a88a1fe340e9209bdff01a07c94910640b8ed8dd6c79269e1602a2eec15c` |
| GSE268014 | GSM8283905 | [GSM8283905_P5735_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8283nnn/GSM8283905/suppl/GSM8283905_P5735_features.tsv.gz) | 315353 | `37f8a88a1fe340e9209bdff01a07c94910640b8ed8dd6c79269e1602a2eec15c` |
| GSE268014 | GSM8283906 | [GSM8283906_P5710_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8283nnn/GSM8283906/suppl/GSM8283906_P5710_features.tsv.gz) | 315353 | `37f8a88a1fe340e9209bdff01a07c94910640b8ed8dd6c79269e1602a2eec15c` |
| GSE268014 | GSM8283907 | [GSM8283907_P5709_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8283nnn/GSM8283907/suppl/GSM8283907_P5709_features.tsv.gz) | 315353 | `37f8a88a1fe340e9209bdff01a07c94910640b8ed8dd6c79269e1602a2eec15c` |
| GSE268014 | GSM8283908 | [GSM8283908_P5707_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8283nnn/GSM8283908/suppl/GSM8283908_P5707_features.tsv.gz) | 315353 | `37f8a88a1fe340e9209bdff01a07c94910640b8ed8dd6c79269e1602a2eec15c` |
| GSE268014 | GSM8283909 | [GSM8283909_P5692_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8283nnn/GSM8283909/suppl/GSM8283909_P5692_features.tsv.gz) | 315353 | `37f8a88a1fe340e9209bdff01a07c94910640b8ed8dd6c79269e1602a2eec15c` |
| GSE268014 | GSM8283910 | [GSM8283910_P5684_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8283nnn/GSM8283910/suppl/GSM8283910_P5684_features.tsv.gz) | 270573 | `266736585c20d4b131656e3b21ebc9c31051d1b53d854e10676d957d4bd79b69` |
| GSE268014 | GSM8283911 | [GSM8283911_P5666_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8283nnn/GSM8283911/suppl/GSM8283911_P5666_features.tsv.gz) | 315353 | `37f8a88a1fe340e9209bdff01a07c94910640b8ed8dd6c79269e1602a2eec15c` |
| GSE268014 | GSM8283912 | [GSM8283912_P5659_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8283nnn/GSM8283912/suppl/GSM8283912_P5659_features.tsv.gz) | 315353 | `37f8a88a1fe340e9209bdff01a07c94910640b8ed8dd6c79269e1602a2eec15c` |
| GSE268014 | GSM8283913 | [GSM8283913_P5636_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8283nnn/GSM8283913/suppl/GSM8283913_P5636_features.tsv.gz) | 315353 | `37f8a88a1fe340e9209bdff01a07c94910640b8ed8dd6c79269e1602a2eec15c` |
| GSE268014 | GSM8283914 | [GSM8283914_P5624_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8283nnn/GSM8283914/suppl/GSM8283914_P5624_features.tsv.gz) | 270573 | `266736585c20d4b131656e3b21ebc9c31051d1b53d854e10676d957d4bd79b69` |
| GSE268014 | GSM8283915 | [GSM8283915_P5612_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8283nnn/GSM8283915/suppl/GSM8283915_P5612_features.tsv.gz) | 315353 | `37f8a88a1fe340e9209bdff01a07c94910640b8ed8dd6c79269e1602a2eec15c` |
| GSE268014 | GSM8283917 | [GSM8283917_P5456_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8283nnn/GSM8283917/suppl/GSM8283917_P5456_features.tsv.gz) | 270573 | `266736585c20d4b131656e3b21ebc9c31051d1b53d854e10676d957d4bd79b69` |
| GSE268014 | GSM8283919 | [GSM8283919_P5418_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8283nnn/GSM8283919/suppl/GSM8283919_P5418_features.tsv.gz) | 270573 | `266736585c20d4b131656e3b21ebc9c31051d1b53d854e10676d957d4bd79b69` |
| GSE268014 | GSM8283920 | [GSM8283920_P5219_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8283nnn/GSM8283920/suppl/GSM8283920_P5219_features.tsv.gz) | 270573 | `266736585c20d4b131656e3b21ebc9c31051d1b53d854e10676d957d4bd79b69` |
| GSE268014 | GSM8283921 | [GSM8283921_P5217_features.tsv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8283nnn/GSM8283921/suppl/GSM8283921_P5217_features.tsv.gz) | 270573 | `266736585c20d4b131656e3b21ebc9c31051d1b53d854e10676d957d4bd79b69` |

## 7. Adoption

The coordinator, not the prediction team, takes these steps.

1. Settle §3 on duplicate symbols and §4 on provenance.
2. Name the custodian. Issue a final text without the draft marking, and record its SHA-256.
3. Fill in the open fields of the JSON. Set `status` to `SIGNED` and the three approval flags to true.
   Leave every other field unchanged.
4. Add the UTC time and sign the canonical JSON, without its `signature` field, with Ed25519.
5. Give the custodian the signed file and the public key. Keep the private key away from this checkout.

Signer: ____________________  UTC time: ____________________  Status: **NOT SIGNED**
