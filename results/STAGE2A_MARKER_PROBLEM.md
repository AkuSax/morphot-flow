# Stage 2a · the protein classes cannot be called as locked · 2026-12-17

**A substantive problem, raised before any CellViT output was joined.** Image inference is running and is unaffected; nothing has been scored, so the choice below is being made blind to the endpoint.

## What the locked rule does on the real tables

Protocol v4 calls a marker positive from a two-component Gaussian mixture, and **refuses** the fit when the fitted density has no valley between the components. That guard was written against synthetic data. Real Orion marker intensities are a background with a long positive tail, not two humps, so the guard fires constantly.

| | Locked rule (mixture + valley) | Otsu on log intensity |
|---|---|---|
| Usable patients | **7 of 12** | 10 of 12 |
| Median markers refused, of 11 | **5** | 0 |
| Median Stromal share | 0.018 | 0.083 |
| Worst failure | whole panels lost: CRC37 and CRC39 lose 6 and 8 markers | **ambiguous reaches 0.74 and 0.79** in CRC37 and CRC39: Otsu splits a unimodal channel and calls most cells positive for both panels |

Neither rule is fit for purpose across all eleven markers. SMA is accepted in 3 patients of 12 and CD31 in 8, so **Stromal is near-unreachable either way**: under the locked rule it would be dropped for everyone by the "lost in more than three patients" clause.

## What does work

Restricting to the two best-behaved markers, Pan-CK for epithelium and CD45 for immune cells:

| Rule | Patients usable | Median ambiguous | Median unassigned |
|---|---|---|---|
| Mixture + valley | 8 of 12 | 0.09 | 0.18 |
| **Otsu** | **12 of 12** | **0.03** | 0.35 |

Epithelial shares run 0.07 to 0.57 and immune 0.11 to 0.43, which are plausible for colorectal tumour regions. Two patients stand out: CRC39 has 0.50 of cells positive for both, and CRC37 leaves 0.73 unassigned.

## Proposed amendment (v5), for approval

1. **Two protein classes, not three:** Epithelial (Pan-CK) and Immune (CD45), thresholded by **Otsu on log intensity**, which is deterministic and always defined. Compared against CellViT's Neoplastic plus Epithelial, and Inflammatory.
2. **Stromal is dropped** under the clause already locked for a class lost in more than three patients, and the loss is reported. We therefore validate CellViT's epithelial-immune separation, **not** its stromal class.
3. **Unassigned cells stay visible.** A median of 0.35 of cells carry neither marker, largely the stromal and endothelial cells the dropped class would have held. They are excluded from fractions and their share is reported per patient.
4. **Patients flagged and excluded** when ambiguous exceeds 0.25 or unassigned exceeds 0.60: CRC39 and CRC37 on present numbers. Results are reported with and without them.
5. The mixture-plus-valley rule is kept as a **prespecified sensitivity** on the 8 patients where it works.

## Not pursued, and why

- **Autofluorescence correction.** Orion carries an AF1 channel that is the standard background reference for these data. Our streamed tables did not keep it; adding it means re-streaming 11.5 GB, about 20 minutes, and would give a better-founded threshold. Worth doing if the user prefers it to Otsu.
- **Published cell types.** The public bucket holds images, masks, marker lists and the per-cell quantification only. No cell-type assignment is distributed with it.
