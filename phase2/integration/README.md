# Offline benchmark

Run these commands from the repository root. Use a new experiment ID for each attempt.
The [package list](../requirements.txt) records the tested environment.

~~~powershell
.\run.ps1 python -m tools.suite phase2
.\run.ps1 python -m phase2.integration exp-smoke --seed 42 --draws 5
.\run.ps1 python -m phase2.integration exp-smoke --verify
.\run.ps1 python -m phase2.integration exp-replay --seed 42 --draws 5
~~~

The fixture generates 160 patches from 20 samples and 18 synthetic patients.
It reserves two patients for validation and four for testing.
It uses no validation labels.
Five distinct draws use 1, 2, 4 and 8 patients from the remaining 12.
Each draw uses nested sets.
The full set needs one fit per method.
At zero patients, all three supervised methods and the shuffled control lack training labels.
The benchmark records the empty selection and skips these fits.
It records the training group for each single-patient draw.

The benchmark fits a mean, ridge and MLP on log1p counts.
The control permutes the training RNA rows for ridge.
The benchmark uses the same test patients for all 84 fits.
The synthetic scores test software only.

## Replay

Keep the entire experiment directory under ignored local/phase2/.
Use manifest.json to find the source revision, package versions and replay command.
Use a clean checkout of that revision and the same environment.
Change only the experiment ID.
Compare the metrics and the artifact hashes in both manifests.
The verification command checks the record and files without fitting models.
It cannot authenticate a malicious rewrite.
A failed run retains its ID. A hard interruption can leave status running.

The patch digest covers changes under phase2 and tools, requirements.txt and run.ps1.
It includes untracked files in this scope.
A digest cannot recover an uncommitted edit.
Use a clean committed revision before any real training.
Pin the data revision and verify access to immutable files and their checksums.
The current command only supports synthetic data.

## Private metadata check

Run this check only with authorized local exports.
Use a single canonical gene ID system.
Resolve aliases and ambiguous genes before the check.
List genes in assay order.
List all expected samples independently of the mapping.
Use a verified common donor registry for linkage.
Record the source of this crosswalk in the evidence field.
Never infer independence from different study IDs.

Save private inputs under local/phase2/metadata.json.
This example uses fictional identifiers.

~~~json
{
  "spatial": {
    "revision": "fixture-v1", "genes": ["B","A"], "samples": ["s1","s2"],
    "sample_to_donor": {"s1":"p","s2":"p"}
  },
  "atlas": {
    "revision": "fixture-v2", "genes": ["A","B"], "samples": ["s3"],
    "sample_to_donor": {"s3":"q"}
  },
  "linkage": {
    "evidence": "fixture registry v1", "spatial": {"p":"a"}, "atlas": {"q":"b"}
  }
}
~~~

~~~powershell
.\run.ps1 python -m phase2.integration.linkage
~~~

The check reports counts and hashes only.
It preserves spatial gene order in the shared panel digest.
Omit linkage if no crosswalk exists.
The command returns a failure for unknown linkage, overlapping donors or no shared genes.
Review registry coverage, patient aliases, provenance and assay compatibility separately.
The check cannot verify the supplied registry.
