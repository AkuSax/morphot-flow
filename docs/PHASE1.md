# Phase 1 and early Phase 2 notes

The previous top-level README, kept for reference. Run commands from the repository root.


Start Phase 2 with [the coordinator prompt](../START.md). See [current state](../phase2/STATE.md), [interfaces](../phase2/CONTRACT.md) and [audit](../phase2/AUDIT.md). Run `.\run.ps1 python -m tools.suite phase2` and `.\run.ps1 python -m tools.handoff status`. The legacy commands below cover Phase 1 only. Use the tag `phase1-feasibility-audit` for the original workflow.

## Archived Phase 1 feasibility lab

Can a frozen pathology encoder improve cross-study spatial RNA prediction beyond a model using just five predicted nuclear class fractions at two scales?

## Start locally

Open this folder as the project root. In PowerShell run these commands.

```powershell
.\run.ps1 status
.\run.ps1 doctor
.\run.ps1 test
.\run.ps1 replay
```

The launcher uses the existing cpgpt environment. Set MORPH_PYTHON to a different interpreter if needed. Python 3.12 and requirements.txt cover the local starter. GPU packages and encoder weights are separate. The direct Python command is python -m tools.project replay. On this laptop local/paths.json already points to the original cache. On another machine copy config/paths.example.json to local/paths.json and set both paths, or export the two environment variables.

MORPH_HEST contains HEST_v1_3_0.csv and gatekeeper_option_a/{st,patches,cellvit_seg}. MORPH_DERIVED contains genes.npy and the 12 cached morphology/variance .npz files. Both are read-only inputs. The replay checks fingerprints, barcodes, coordinates, counts, panels and all 12 fraction scores. It reuses cached segmentation summaries. The original pilot/audit_bowel.py is archived for independent re-extraction in a new scratch directory. See pilot/README_bowel.md. Newly generated archives can have different byte hashes. Verify numerical equivalence before updating any pins.

## Agent workflow

The Phase 1 tag contains the original START.md and COORDINATE.md. Its six roles use docs/PROTOCOL.md and docs/CONTRACT.md.

## Scope

The initial commit contains runnable pilot checks, a benchmark contract, prior evidence and work assignments. The next investigation must establish the value of frozen embeddings. No encoder, UOT, spatial flow or GCP job is assumed to have run. The portable archive omits datasets, local configuration, model weights and Git history.
