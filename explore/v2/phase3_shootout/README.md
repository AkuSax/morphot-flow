# Phase 3 development shootout

## Run locally

Use Python 3.11 with PyTorch, NumPy, SciPy, anndata and pytest.
Install gcsfs for the two modes that read the development cache.

```sh
python -B -m pytest -p no:dash -v test_phase3_shootout.py
python -B run.py --mode pilot --out pilot
python -B launch_phase3_vm.py --zone us-central1-a
```

The pilot uses CPU data from a deterministic generator. It runs 34 arms, six components and two seeds.
The launcher prints a dry run by default. Wait for review before launch.

## Check the lock

The V1 lock covers all 389 approved human Visium sections. It excludes no approved ID.
The builder uses HEST v1.1.0 metadata, the clean ledger, the cache inventory and the 389 completion records.
It uses only symbol keys from gene_strata.json. It gets Ensembl IDs from the local STPath dictionary.
The 32 genes, nine programs and three control pairs are design choices.
The pairs have related functions. No test establishes identical expression.
The manifest fixes the multinomial head with a separate mass head before scoring.
No performance result determined the challenger.

Run the lock test to rebuild the manifest in memory. The SHA-256 input is canonical JSON without the sha256 field.
Running manifest.py writes a new file. The runner rejects a changed digest until review and a new pin.
The cache has no explicit build version. V1 pins the inventory, each metadata record and each ordered gene hash.
The runner checks the completion marker, barcodes, both index arrays, counts, totals and FP16 features.
It checks all panel symbols and checks Ensembl IDs when the assay supplies them.
Local metadata cannot prove panel coverage. Any discrepancy stops the run before training.
Never remove a section or gene during scoring. Review a new lock if coverage fails.

## Production modes

```sh
python -B run.py --mode shootout --out out
python -B run.py --mode select --out out
python -B run.py --mode curves --out curves
```

The shootout writes 170 atomic checkpoints under done and one selection.json.
Each checkpoint contains all three seeds and every section for one fold and arm.
Each audit lists source components in code order. Inner validation lists indices into that array.
The input register stores SHA-256 hashes for the four files per section.
Resume checks code, inputs, manifest, checksum and complete record keys.
Select reads the local input register and checkpoints. It needs no cache access.

The split merges COLON MAP. The ledger supplies study-local patient labels.
V1 adds no unsupported cross-study links. LINKS accepts overrides by section before component construction.
Unknown donors share a group within study. Use component IDs for all curve study arguments.
Folds 0–2 use 302 sections from 19 components for development.
Folds 3–4 reserve 87 sections from 12 components for independent comparison.
No development fit or curve uses a reserved component.

## Scores and decisions

Each run uses 2,000 steps and seeds 0, 1 and 2.
Each outer fit uses a pooled source reference with 0.5 molecule per gene.
Three grouped calibration splits repeat ridge tuning inside each training split.
The runner averages section and seed scores within each component. It weights components equally.
The lowest exponent wins exact ties. The runner applies the 0.001 rate floor before normalization.
Temperature rescales log rates and preserves predicted mass. The shuffle uses the same exponent.
G_T1 and equal_T1 report original scores. G and equal report calibrated scores.
G_const uses the mean predicted composition on valid spots. The constant field checks the source reference.
Full CP uses a panel-share ridge estimate. No arm predicts off-panel genes.
D_source_binned_linear uses source expression bins and a linear tissue and hematoxylin projector.
This endpoint differs from the Phase 2 matched residual.

The source-offset arm replaces the redundant plain challenge. The subtracted arm uses query means.
Selection excludes that transductive arm, controls, normalized and conditional Poisson.
Rule A maximizes uncalibrated raw_r. Rule B maximizes calibrated G among eligible candidates.
Require gains of 0.001 in G and 0.005 in panel correlation over A.
For each program and the pair set, require no increase in summed absolute covariance and contrast errors.
Use lexical ties. Fall back to A if no candidate qualifies. Abort on missing results.
Average paired seeds, sections within donor, donors within component and then components.
Only the reserved comparison can advance B. Repeat the gain and program checks there.
Require both two-sided sign-flip tests to pass at 0.05 after Bonferroni correction across all endpoints.
The percentile intervals use 10,000 bootstrap draws. The selection results give no confirmation.

## Learning curves and pseudo-bulk

Curves runs donor, study and gene coverage designs with ten repeats on fixed development queries.
The study design fixes three donors and caps each at 64 spots. The donor design uses four or eight donors.
Coverage hides labels and removes hidden genes from the training denominator.
Inspect identifiable and gene_components before interpreting relative masses.
Use addition with matched chemistry, donor counts and spot budgets. Save the exposure dictionary.
Use gate with disjoint base, bag and query groups. Save the donor permutation audit.
Supply paired component means to passes_gate in base, true, shuffled and spatial order.
Supply G, panel, seed and program_ok for both prespecified organs.
Require the same three or more distinct seeds. Require both gains, program checks and positive spatial controls.
The addition and bag experiments require separate chemistry and donor metadata through the Python API.

## VM operation

After approval, add --launch to the launcher command. The default machine is a2-highgpu-1g.
Use --machine a2-ultragpu-1g for the 80 GB model.
The startup script uses systemd and setsid nohup. It requires no SSH connection.
The VM restores done files and syncs results every 60 seconds.
A separate systemd unit syncs logs and heartbeat.json every 30 seconds.
The output prefix is gs://agrosbio-morphot-data/experiments/phase3_shootout/.
The dashboard template stays disabled until launch.
The VM requests shutdown after the final sync. Keep the local launcher active to delete the stopped VM and its disks.
The launcher checks the instance ID before deletion. Compute Engine enforces a 24-hour DELETE limit on a running VM.
An early shutdown cancels that timer. If the local supervisor fails, check for a stopped VM and retained disks.
The launcher returns the exit code of the run. It returns 0 only after the VM reports success.
Code 70 means no result was reported. Code 75 means gcloud failed for 10 minutes. Code 77 means the login expired.
After code 75 or 77, log in if needed and add --supervise with the printed instance ID to resume.
Run tools/ops_dashboard/watchdog.py --jobs phase3_shootout beside the launcher.
The local memory test checks full fold shapes and estimated budgets. It does not measure GPU peak use.
