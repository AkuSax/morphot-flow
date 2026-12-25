# ICML 2027 first, then the journal | plan of 23 December 2026

Conference and journal rules were read on their own pages on 23 December (links at the end). Read them again on 8 January and before any journal submission. Protocol: [PROTOCOL_V2.md](PROTOCOL_V2.md). Power: [power.json](power.json).

## 1. The paper in five sentences

A pathology lab has a public model that predicts RNA from H&E, and a slide the model has never seen. The model loses a fifth to a third of the accuracy that the slide itself would allow. SlideCal reads the H&E image, marks four small windows to profile, and corrects the public model with the RNA from those windows. We test it with physical windows, all cells inside them, and whole studies held out. We show which tissue compartments and gene programs the correction recovers, and where it does not help.

Three changes to the story:

1. **The tool leads and the audit supports it.** The transfer gap becomes the motivation in half a page. The fourteen cards go to Appendix A.
2. **V-optimal design is credited to its authors.** With Γ = I the rule is classical. New are its use on a virtual-ST problem, the image-only physical windows, the calibration that tunes itself on the labeled windows, and the held-out test. The learned Γ is an ablation: it added 0.0006 on the external studies.
3. **S2-omics is a serious rival.** Our margin over its score is about 7 points in simulation, against 20 over random windows. The paper leads with random and reports S2-omics as measured.

## 2. What must exist by 14 January

The abstract can be edited until 22 January, but a placeholder that is rewritten can be removed. **The author list closes on 14 January.** So the abstract of 14 January must already be true, and results that have not landed are not hinted at.

| Item | Needed for | Latest | If it is missing |
|---|---|---|---|
| Physical windows with all cells, on partition E | Any version | 28 Dec | No SlideCal paper. Submit the present paper with the text fixes |
| Fold-clean calibrator, one default | Any version | 28 Dec | Fixed ridge, which is simpler and holds on fine-tuned features |
| S2-omics from released code | Any version | 31 Dec | Say that only its balance term was compared |
| Biology on E, by written rules | Any version | 2 Jan | Shorter Section 5.4, details in the appendix |
| Freeze of Phase B | Fresh claim | 3 Jan | Each day of delay takes a day from the run |
| Fresh Visium, 12 studies after quality control | P1 and P2 | Run by 9 Jan | See the scopes below |
| Fresh Xenium, 3 studies after quality control | "On fresh Xenium", in words | Run by 9 Jan | Drop the phrase |
| Claims locked | Abstract | 11 Jan | None |

**Three scopes. Choose on 11 January.**

| Scope | Condition | The paper claims |
|---|---|---|
| Full | 15 or more fresh studies, P1 passes | SlideCal beats random windows on untouched studies of two platforms. P2 as it falls |
| Core | 6 to 14 fresh studies, or P1 fails | The frozen simulated test of H22, physical windows on the same studies as exploratory, and the fresh result as it is, with its interval |
| Floor | No fresh run | Existing 39 sections only, physical windows and biology marked exploratory, one assay |

A failed P1 is still reported in the abstract. It is the result of a locked test.

My recommendation is to spend the fresh effort on Visium. The local HEST v1.3 table lists 30 untouched academic studies, 20 of them with adequate pixels. For Xenium the scout found one or two, and a gate change could admit up to three more. Five Xenium studies cannot carry a study-level test.

## 3. Schedule

Owner: **U** is the user, **C** the coordinating agent, **W** a worker. Compute rows need the user's yes on cloud spend and a new `gcloud auth login`.

| Dates | Work | Owner | Done when |
|---|---|---|---|
| 23–24 Dec | Phase A: data list, windows, calibrator, biology, rivals, protocol | W | Reports in `explore/v2/` |
| 24–26 Dec | List of Visium studies from the local HEST table: donors, overlap, pixels. File lists of the Xenium deposits. **Decision: gate change for the three excluded studies** | W, U | FX and FV candidates with reasons |
| 26–28 Dec | Gates A2 and A3 on E. S2-omics from released code. Download starts | C | `gate.json` |
| 29 Dec | **Go or no-go for Phase B.** Measured factor for physical windows, K per platform | U, C | Row of table 5.1 chosen |
| by 31 Dec | OpenReview account for each author. Without an institutional address approval can take two weeks | U | Accounts active |
| 29 Dec – 2 Jan | Features for the fresh studies. Quality control without scores. Biology on E. Dry run on E | W | K after quality control |
| 3 Jan | **Freeze.** Commit, tag, timestamp | C, U | `freeze.json` |
| 4–8 Jan | One run on FX and FV. Second implementation on two sections | C | Verdict from the script |
| 8 Jan | OpenReview site opens. Literature repeated: ICLR 2027 submissions, RSC supplement, RECON | U, W | List of new neighbors |
| 9–10 Jan | Figures 1 to 4 from result files. Outline with one sentence per paragraph | C | `make_v2.py` runs clean |
| 11 Jan | **Claims locked.** Scope chosen. Title and abstract | U | One page of claims with sources |
| 12–13 Jan | The user writes or rewrites the abstract. Author list closes | U | Text and names final |
| **14 Jan** | **Abstract, title, authors, contribution type** (11:59 PM AoE) | U | Confirmation saved. Submit a day early |
| 14–17 Jan | Sections 3 to 5, then 1, 2, 6. Appendix A from the cards | U, C | Full draft in 8 pages |
| 18 Jan | Two hostile readings, one by a pathologist or computational pathologist if possible | U, W | List of defects |
| 19 Jan | Corrections of fact. **No new experiments from here** | C | All must-fix items closed |
| 20 Jan | The user reads aloud and edits every sentence. Number check. Anonymity check of PDF and zip | U, C | Signed checklist |
| 21 Jan | Upload of PDF and supplement | U | Files opened again from OpenReview |
| **22 Jan** | **Deadline** (11:59 PM AoE), used as reserve | U | None |
| by 28 Jan | $20 fee. No fee means desk rejection | U | Receipt |

The tight stretch is 24 December to 3 January, over the holidays. Cut in this order if it slips: Visium HD, second budget, fine-tuned encoder on fresh studies, STPath or DeepSpot-M, fresh Xenium. Never cut the freeze, S2-omics from released code, or the user's reading.

Two more points for the calendar. ICML 2027 uses a two-stage review, and a first-stage rejection arrives by 23 February. Each paper also names a reciprocal reviewer with an accepted paper at a listed venue. An author may appear on one submission in which nobody qualifies.

## 4. Eight pages

Contribution type: **Application-driven**. The page describes it as work in which the use case shapes the problem, method, data and evaluation, and that is the case here.

| Section | Content | Text, pages |
|---|---|---|
| Title and abstract | Up to 170 words, at most four numbers | 0.35 |
| 1 Introduction | The lab with a new slide, what fails today, what SlideCal does, three contributions | 0.70 |
| 2 Related work | Virtual ST and transfer; ROI choice (S2-omics, RECON, active spots); transfer in linear models and optimal design. RSC named as the closest measurement | 0.40 |
| 3 The transfer gap | Setup, score, two models on the same cells, the gap on E in one paragraph, what does not close it | 0.90 |
| 4 SlideCal | 4.1 windows from the image, 4.2 choice of windows, 4.3 calibration that tunes itself, algorithm box | 1.35 |
| 5 Experiments | | |
| 5.1 Protocol | Partitions, mask, budget, tests, in ten lines | 0.35 |
| 5.2 Where to measure | Physical windows against random, S2-omics, mix | 0.60 |
| 5.3 How to calibrate | Against ridge, frozen and fine-tuned features | 0.35 |
| 5.4 What comes back | Compartments, programs, spatial domains | 0.50 |
| 5.5 Untouched studies | P1, P2, each platform | 0.50 |
| 6 Limits and conclusion | Four limits, one paragraph on use | 0.35 |
| Text | | **6.35** |
| Figures 1 to 4 with captions | 0.38, 0.38, 0.37 and 0.37 | **1.50** |
| Reserve | | **0.15** |
| **Total** | | **8.00** |

No table in the main body. Impact statement, AI disclosure and references do not count toward the eight pages. Reviewers need not open the appendix, so everything that decides the paper is in the body. An accepted paper gets a ninth page, for a table of all studies.

### The four figures

All are full width, 2.3 to 2.5 inches high, with captions of up to 60 words that begin with the finding. Text in figures is at least 7 pt at print size. One color per arm in every figure. Exploratory values have open markers. No panel repeats a number from another.

| Figure | Panels | Question it answers |
|---|---|---|
| **1. The problem and the tool** | (a) one real slide: H&E, candidate windows, four chosen windows, calibrated map. (b) in-section against public score, one point per study, E beside FX and FV. (c) two genes at the evaluation side: measured, public, calibrated | What goes in, what comes out, and why it is needed |
| **2. Where to measure** | (a) expected error over the slide with the windows of V-optimal, S2-omics and random. (b) difference to random and to S2-omics, one dot per study, mean and interval. (c) score against mm² profiled. (d) time to choose windows against slide size | Is the choice better at equal area? |
| **3. Untouched studies** | (a) all fresh studies as paired lines from random to V-optimal, grouped by platform, with organ and donors. (b) P1 and P2 with interval and exact p. (c) calibrator on frozen and fine-tuned features | Does it hold on data nobody tuned on? |
| **4. What biology comes back** | (a) recovery by compartment and program, public to calibrated to in-section. (b) one slide with a tertiary lymphoid structure or a tumor border: H&E, measured, public, calibrated. (c) genes or programs that stay lost, with their coverage. (d) domain agreement against the count-noise ceiling | What does a pathologist gain, and what not? |

The slides in Figures 1 and 4 follow a written rule, such as the study with the median gain, and the caption states it. If the rule picks an ugly slide, the ugly slide is shown. Lymphoid structures appear only if the rule leads there.

### What leaves the main body

| Now in the body | Goes to |
|---|---|
| "Frozen tests", counts of passed and failed cards, H numbers | **Appendix A**: one table H11 to H24 with claim, threshold, result and verdict, then half a page on the H11 scoring error and H24. One sentence in Section 5.1 gives the count, seven of fourteen failed, and points there |
| Ladder, alignment and stain tests, coverage bins, distance | Appendix B. One sentence each in Section 3 |
| H21 and the parts of the prior | Appendix C, as ablation |
| H23, labels from another section | Appendix D. Not in the abstract |
| H17 and H20, theory | Appendix E, short |
| Simulated discs of H22 | Appendix F, with the frozen verdict. One sentence in 5.2 says that this test came first |
| Exclusions, donors, slides, manifests | Appendix G |

Two things stay in the body although they are inconvenient: the count of failed tests, and that partition E had been seen before the physical windows were designed.

## 5. Style: how the text should read

The aim is a paper written by someone who works on tissue: concrete, uneven in a natural way, confident where the data are strong. **This guide improves the prose. It does not hide who wrote it.** Section 6 covers the disclosure.

### Rules

1. **Start with tissue or with the decision of a lab.** Not with "attractive proposals" or "questions that arise".
2. **One claim per paragraph, in its first sentence, with a named subject.** "Four windows recover 0.02 in correlation", not "What matters is that".
3. **Report results in past tense, define methods in present tense.** No diary: no "we then froze", "we also noticed", "after the test we let".
4. **At most two numbers per sentence and six per paragraph.** The rest is in the figure.
5. **No rhetorical questions, and no short punchline after a long sentence.** No "It does not." and no "Labels do help."
6. **Do not define things by what they are not.** Delete "and not X" unless a reader would assume X. At most three in the paper.
7. **No matched pairs and triads for rhythm.** Lists have as many items as there are things.
8. **State a limit once, where it matters, and again only in Section 6.** Do not hedge each sentence. Words such as "exploratory" go into markers and captions.
9. **Name things.** "S2-omics", "fibroblast genes", "kidney biopsies". Not "the published rule", "several of them", "this kind of label".
10. **Verbs of work:** measure, stain, cut, profile, fit, choose, lose, recover. Avoid "leverage", "delve", "unlock", "robust", "comprehensive", "crucial", "underscore", "landscape", "notably", "importantly", "in summary".
11. **No em dashes, no bold lead-ins in running text, no colon before an ordinary clause.** Paragraph headings only in Sections 4 and 5, with nouns.
12. **Related work says what others did and found,** with a verb and a result per paper. No "however, these works do not".
13. **Captions start with the finding,** then say what is plotted, with n.
14. **Vary length because content varies.** A definition may take 40 words. Read it aloud. If three sentences in a row have the same shape, rewrite one.
15. **One idea from pathology per page that a pure ML paper would not have:** why a section is destroyed, what a core costs, why necrosis fools a cluster rule.

### Current sentences and rewrites

| In the draft | Problem | Rewrite |
|---|---|---|
| "Two explanations of the gap that come to mind first do not hold up." | Announces a reveal | "Neither feature alignment nor stain normalization narrowed the gap." |
| "The gap does depend on the gene." | Punchline | "Genes on one or two public panels lose the most." |
| "A value of 100% is what the in-section model reaches with all its cells, and it is not an upper limit." | Lawyer's hedge | "The in-section model defines 100%; a calibrated model can exceed it." |
| "What matters is that regions are judged by the expected error on the tissue to be predicted and not by the clusters that they cover." | Not X but Y | "The rule scores a window by the prediction error it removes on the rest of the slide. S2-omics scores the clusters inside the window." |
| "This has led to an attractive proposal: train a model on tissue for which both are available, and predict expression wherever there is only an image" | Vague subject, staged colon | "Several groups now train networks on paired H&E and spatial transcriptomics and use them to predict expression in archival slides." |

A pattern for the opening, to be rewritten by the user with sources:

> A Xenium run consumes a section and measures a few square centimeters. A pathology archive holds thousands of H&E slides per year. Models trained on public pairs of the two promise expression maps for the archive, and on slides from the laboratories that produced the training data they often look convincing. On slides from eight other studies, the same linear model lost 0.08 in correlation compared with one trained on the slide itself.

### Editing order

1. The coordinator supplies the outline: one plain sentence per paragraph, and the source of each number.
2. **The user writes the abstract, the introduction and Section 6 from the outline, in their own words.** These pages set the voice.
3. The other sections are drafted from the outline and rewritten by the user with the rules above.
4. Search for the words in rule 10, for "not", "we then", "also", colons and em dashes.
5. Someone who did not work on the paper reads page 1 and says what the tool does. If they cannot, page 1 is rewritten.

## 6. Disclosure for ICML

ICML requires an AI Disclosure Statement in every submission, outside the page limit. It must cover ideas, method, code, analysis, figures, literature and drafting. A materially false account can lead to desk rejection. The present statement in `paper/tex/disclosure.tex` is honest and stays the basis.

- Update it for Phase A to C: which systems, which tasks, how outputs were checked, which errors were found.
- Describe the prose as it is. If the user rewrites a section, say so. **Do not call the paper human-written if a model drafted it**, and do not use the style guide as a reason to weaken the statement.
- Checks that no human did are described as machine checks. "The authors verified" is true only for what the user has verified.
- Before submission the user can explain, without notes, the expected-error rule, the calibrator, the sign-flip test and the reason why S2-omics is close.
- The policy says that AI use should not count for or against a paper. The statement belongs at the end, in plain words.

## 7. From the ICML paper to the journal paper

### Rules on publication

| Rule | Consequence |
|---|---|
| ICML forbids papers that are identical or substantially similar to work published, accepted or **submitted in parallel** to a conference or a journal | From 22 January to the ICML decision, or a withdrawal, no journal submission of overlapping work. To be safe, hold back presubmission inquiries about the same work too (our reading, not a quoted rule) |
| Nature Portfolio requires material that is not published or **concurrently submitted** elsewhere | The same from the other side |
| Nature Portfolio considers work that extends a proceedings paper if results, method, analysis or conclusions are **substantially extended**. The editors decide | Cite the ICML paper, attach it, and explain the difference in the cover letter. Get permission for reused figures and rewrite the text |
| Nature Portfolio calls it duplicate publication if only a small amount of new data is added | More organs with the same analysis are not enough |
| Preprints are allowed by both. ICML forbids advertising a paper as an ICML submission during review, and the submission must not refer to a non-anonymous version | A preprint is possible. It does not name ICML |
| Springer Nature lists as not permitted: AI-generated hypotheses or conclusions presented as human work, and core research reasoning by a language model without disclosure | The journal paper needs the same full disclosure, and more human work on the question and its interpretation |

### Dates

| When | Event | Journal track |
|---|---|---|
| 22 Jan | ICML submission | Data collection and collaboration only |
| by 23 Feb | First-stage decision | **If rejected:** the journal route is open at once. Submit when the extension is done, not the next day |
| spring | Reviews and response (see the ICML calendar) | Reviewer comments become the list for the extension |
| 3 May | Final decision | **If accepted:** ICML camera-ready first, then the journal version that cites it. **If rejected:** full journal paper without proceedings overlap |
| 31 Jul – 6 Aug | ICML in Rio de Janeiro | Journal submission realistic between August and October, if new measurements exist |

### Two papers, two questions

| | ICML 2027 | Journal |
|---|---|---|
| Question | Which windows should be measured, and how should the model be calibrated, so that accuracy on a new slide rises most? | What biology can a lab trust on its own slides after measuring four windows, and what does the experiment save? |
| Reader | ML, computational pathology | Pathologists, spatial biologists |
| Evidence | Public studies, computed windows | **New measurements:** windows chosen before the assay, on serial sections or TMA cores, by at least one partner laboratory |
| Data | FX and FV of January | Studies deposited after the freeze of 3 January, as a new locked cohort. The ICML cohorts are described as earlier results |
| Platforms | Xenium, Visium | Also Visium HD with several donors, CosMx or MERSCOPE |
| Biology | Compartments and programs by fixed rules | Findings that change with calibration: niches, borders, lymphoid structures, scored blind by two pathologists |
| Software | Anonymous code | `slidecal` package with SpatialData input, window export for the instrument, tutorials, tests, archived release |
| Method | Expected-error rule, calibrator | Several slides at once, budget per cohort, warnings when calibration should not be trusted |

**Without new measurements chosen in advance, the extension is thin.** This is the most valuable item and takes longest. Contact a wet-lab partner in January. A conversation is no dual submission.

S2-omics allows only non-profit research use, so its code cannot ship inside `slidecal`. HEST is CC BY-NC-SA. Both affect the licence of the package.

### Which journal

| | Nature Communications | Nature Methods |
|---|---|---|
| Fits if | The biology on several cohorts is the news | The tool is general, tested by outside users, and changes how windows are picked |
| Main text | About 5,000 words, abstract up to 200 | 3,000 words, up to 5,000 with the editor, abstract up to 150 |
| Figures and tables | Up to 10 | Up to 6 |
| Present distance | New measurements and pathologist scoring | The same, plus independent users and a wide comparison of rivals |

Aim for Nature Communications, and for Nature Methods only if prospective windows work in two laboratories. *npj Digital Medicine*, *Communications Medicine* and *Medical Image Analysis* are realistic alternatives, and their rules have to be checked.

### Bridge in the ICML paper

- Section 6 says in one sentence that windows were computed after the assay and that prospective use is untested. That is the opening question of the journal paper.
- Keep these out of the ICML paper so that they remain unpublished: prospective measurements, blind pathologist scores, cost per cohort, several slides at once.
- Do not hold back a result that weakens an ICML claim. Withholding it is not a publication strategy.
- Keep a table from now on with each figure, dataset and paragraph and the paper that used it. The cover letter is written from it.

## 8. Decisions for the user

1. **Cloud spend** for features and full-density data, with a limit, and a new Google login. The disks of the old machines still cost money (`paper/SUBMIT.md`).
2. **The three excluded Xenium studies:** change the gate before the freeze, or leave them out.
3. **Authors by 14 January.** After that nobody can be added. A pathologist who helps with Section 5.4 or with the journal paper must be asked in the first week of January.
4. **Reciprocal reviewer**, or the one submission without one.
5. **Time:** about two days for the abstract, introduction and Section 6, and one day on 20 January to read everything.
6. **On 29 December and 11 January:** go or no-go, and the scope.

## Sources

- ICML 2027: [call for papers](https://icml.cc/Conferences/2027/CallForPapers), [author instructions](https://icml.cc/Conferences/2027/AuthorInstructions), [AI use by authors](https://icml.cc/Conferences/2027/UseOfGenerativeAIByAuthors), [contribution types](https://icml.cc/Conferences/2027/ContributionTypes), [review FAQ](https://icml.cc/Conferences/2027/PeerReviewFAQ)
- Nature Portfolio: [duplicate publication](https://www.nature.com/nature-portfolio/editorial-policies/plagiarism), [preprints and conference proceedings](https://www.nature.com/nature-portfolio/editorial-policies/preprints-conference-proceedings), [AI](https://www.nature.com/nature-portfolio/editorial-policies/ai), [Nature Communications articles](https://www.nature.com/ncomms/submit/article), [Nature Methods content types](https://www.nature.com/nmeth/content)
- Not checked: the ICML author response dates, the copyright form of PMLR, and the rules of the alternative journals
