# GPU runbook

Used on 22 and 23 December 2026 in project `agrosbio`: about 45 GPU hours and one 64-core CPU machine for most of a day. All costs are estimates and not read from billing. The user's 17 other VMs are off limits. Name every machine and disk `morphot-*`, so a filter finds them all.

## Steps

1. **CPU machine** (crops and counts): `n2d-standard-64`, 4 local SSDs, a 600 GB `pd-ssd` attached as `morphot-data`, startup script `cpu_start.sh`. Copy `prep.py`, `prep_all.sh` and the ID list (`local/explore/ids.txt`) to `/tmp`. The Hugging Face token goes to `/raw/.t`, chmod 600. Not to `/dev/shm`, which is wiped at logout, and never into metadata, logs or chat. Run `prep_all.sh`. 60 sections took under 50 minutes.
2. **Weights** into `/data/hf/hub` on that machine, then `tar cf /data/hf.tar hf`. Serve `/data` with `python -m http.server 8000`. The firewall allows this port only inside the network.
3. **Main GPU machine**, startup script `gpu_start.sh`, then `gpu_setup.sh INTERNAL_IP` streams sections as they finish:

```
gcloud compute instances create morphot-gpu --project=agrosbio --zone=us-central1-c --machine-type=a2-ultragpu-1g --maintenance-policy=TERMINATE \
 --image-family=pytorch-2-9-cu129-ubuntu-2204-nvidia-580 --image-project=deeplearning-platform-release --boot-disk-size=120GB --boot-disk-type=pd-balanced \
 --metadata=install-nvidia-driver=True --metadata-from-file=startup-script=gpu_start.sh
```

4. **Extra encoders** on spot `a2-highgpu-1g` machines: add `--provisioning-model=SPOT --instance-termination-action=DELETE --local-ssd=interface=NVME` and metadata `src=MAIN_IP`, `jobs=hopt1:56 dinov2l:56`, startup script `spot_start.sh`. Run `mirror.sh HOSTS` on the main machine, so a lost machine costs one section.
5. `python3 embed.py /ssd/x /ssd/f uni2h:56 ...`, `qc.py`, then `ladder.py`, `gap.py`, `patch.py`, `scaling.py`, `skeptic.py`. Real run and `--sham`. `summary.py DIR` prints one table.
6. `export.py` shrinks features for home. Copy, compare checksums, delete every machine and disk, and list what is left.

## The method (CPU only)

On `n2d-standard-64`, with `explore/` and `local/explore/` in one folder, features of all sections and `OMP_NUM_THREADS=2`. PART runs from 0 to N-1, all in parallel.

```
python shift.py halves HALVES PART 30;  python shift.py learn HALVES LEARNED/uK.npz UNIT        one file per unit; NEW/new.npz with "none"
python shift.py run hest LEARNED OUT PART 30;  python shift.py test LEARNED OUT TENX111 NCBI886;  python shift.py report OUT NEW_OUT/scales.json
python region.py ...;  python sibling.py ...        same order: run hest, test, report, freeze the card, run new, test, verdict
python other_encoders.py ...;  python pooling.py ...
```

About 15 minutes per script and encoder. Panels of 5,000 genes need 5 to 10 GB per process in `sibling.py`: at most 12 at once.

## The fine-tuned model and the image-only regions (H24, grid)

1. CPU machine: `recrop.py` cuts the 56 um crops again from the public images, `grid.py tiles` the tissue tiles.
2. GPU: `deep_all.py` (one encoder on all 60 HEST sections, 2.1 hours on an A100 40 GB; features of 99 sections, one hour), then `grid.py embed`.
3. CPU machine: `finetuned.py sums`, `digest`, freeze the card, `run`, `test`, `verdict`; `grid.py run`, `test`, `report`. Ten minutes each with 20 processes.
4. Exploratory: `followup.py` after H23, `scales.py` after H24. Panels of 5,000 genes take 14 minutes per section in `scales.py`.

## Good to know

- Quota: one on-demand A100 40 GB, one 80 GB, 16 spot 40 GB. On 22 December only us-central1-c had any.
- Crops per second on an A100: UNI2-h 400, Phikon 2,900, Virchow2 365. Compiling does not help.
- Half precision: Virchow2 and DINOv2 need fp16. `embed.py` checks and stops.
- At most two analysis jobs on 80 GB. Each needs up to 33 GB. Set `PYTORCH_ALLOC_CONF=expandable_segments:True`.
- Always set `shutdown -h` in the startup script.
- From Windows, `gcloud compute scp` takes one remote file at a time. `pkill -f NAME` over SSH kills its own shell if the command line contains NAME, so put it in a script file.
- `prep.py` refuses the sealed lung study.
- **Do not restart the CPU machine without reading `cpu_start.sh`.** An older version formatted the data disk at every start. Copy results home before a stop.
- `gcloud` asks for a new login after some hours, and only the user can give it. Then no machine can be created, started or deleted. SSH with `~/.ssh/google_compute_engine` still works on running machines, and through the CPU machine (`ssh -W`) also to internal addresses. Stop a machine from inside with `sudo shutdown -h now`; its disks still cost money until they are deleted.
- `newsec.py` reads its third argument as a temporary file suffix. Scripts that import it must set `sys.argv`.
- `http.server` marks symbolic links with "@" in its listing, so a list of files read from it can miss them.
- Two processes that convert the same image write the same temporary file. Convert first, then start the rest.
