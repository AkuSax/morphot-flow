# Data worker

Implement make_batch and tests. Validate stable row keys, sample-to-patient mapping, gene order, counts, embedding dimensions and duplicate rows. Accept spot_gexp as [G] or [1,G]. Reject empty or unknown patient IDs. Test that changes to labels leave X unchanged.

Add a separate, optional metadata probe for theislab/CAMEO-Lung and GSE136831. The user has NYU access. Use an existing authorized session only. Check revision, feature provenance, file availability and donor linkage from metadata. Keep authentication local. Do not read patient outcomes, download full datasets or request access. If metadata access fails, keep the adapter usable and report partial.

Document how to recover row IDs, ordered gene names and patient IDs. Verify donor independence and label compatibility where possible. Record unresolved overlap or unavailable mappings as blockers to real experiments. Sample name alone cannot establish a patient ID. Verify the encoder from the pinned release. The public card labels img_embed as UNI. Check for overlap of cells across patch boundaries before any cell-level experiment.

Sources include [CAMEO-Lung](https://huggingface.co/datasets/theislab/CAMEO-Lung), [Vannan et al.](https://www.nature.com/articles/s41588-025-02080-x) and [IPF Cell Atlas](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136831).
