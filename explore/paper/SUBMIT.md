# What only you can do | ICML 2027

Dates are from icml.cc, read on 22 December 2026. All deadlines are 11:59 PM AoE. Check the page again before you submit.

| By | What | Note |
|---|---|---|
| 31 December | OpenReview account for every author | A profile without an institutional address can take two weeks to be approved |
| 8 January | The site opens. Decide: submit or not | My recommendation is in [DECISION.md](DECISION.md) |
| 14 January | Abstract, title, author list | Check on the site whether authors can still be added after this date |
| 22 January | Paper PDF and supplement zip | `tex/main.pdf` and `supplement.zip` in this folder |
| 28 January | $20 fee | No fee means desk rejection |

## Decisions that are yours

1. **Authors and order.** An AI cannot be an author. If a mentor or colleague joins, they must read the paper and answer for it.
2. **Your own check of the paper.** The disclosure says that the authors are responsible for all content. Before you sign that, read the paper, Appendix A (the fourteen frozen tests, seven of them failed) and `H19.json` and `H21.json` to `H24.json` in `../results/`. Be ready to explain the method (Section 6) in your own words: reviewers will ask.
3. **AI disclosure.** The text says what I did. Correct it if you change the paper by hand or with other tools. ICML asks for a true account, and a false one is a reason for rejection.
4. **Contribution type.** I suggest "Application-driven". "General" also fits now that there is a method, but it invites comparison with theory and large-scale methods papers.
5. **Reciprocal reviewer.** Each submission names one author with at least one accepted paper at a listed venue. If nobody qualifies, you may submit this one paper without a reviewer.
6. **Code licence.** None is set. MIT is common. HEST is CC BY-NC-SA 4.0, so the package holds no HEST images, counts or features. The one image in Figure 3 is from Zenodo 17508360 (CC BY 4.0).
7. **Preprint.** Allowed by ICML. Do not mention the submission in it.
8. **Conflicts and funding.** To enter in OpenReview. Name the funding only in the camera-ready version.
9. **Literature.** I repeat the search in the week of 14 January if you ask me. ICLR 2027 submissions on OpenReview were behind a browser check and are unread.

10. **Cloud clean-up.** See the end of this page.

Nothing has left this machine except downloads and work on your own cloud project. The branch `limits-paper` is local.

## Cloud clean-up

Both machines are switched off, but the Google login on this PC expired in the night, so I could not delete them. Their disks cost about $4 a day until then. After `gcloud auth login`, run these lines, or tell me and I do it:

```
gcloud compute instances delete morphot-cpu --project=agrosbio --zone=us-central1-c
gcloud compute instances delete morphot-h24 --project=agrosbio --zone=us-central1-b
gcloud compute disks delete morphot-data --project=agrosbio --zone=us-central1-c
gcloud compute instances list --project=agrosbio --filter="name~morphot"
gcloud compute disks list --project=agrosbio --filter="name~morphot"
```

The last two lines must list nothing. Your 17 other machines are not touched by any of this. All results are at home in `local/explore/runs23dec/`, compared file by file.
