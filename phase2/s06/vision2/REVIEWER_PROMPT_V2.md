You are reviewing microscopy image pairs. Work alone. Use only the PNG files listed in the
manifest in your folder; do not open, search or read any other file or folder, and do not run
image-analysis code: look at each image yourself with your image-viewing tool.

Each PNG has two panels drawn on the same 20 x 20 µm coordinate frame (x to the right, y
downward, 0 at top-left):
- left: an H&E stained tissue image (nuclei appear dark purple/blue);
- right: positions of RNA molecules detected inside nuclei (black dots); a nucleus appears
  as a cluster of dots.
If the two panels show the same cells and are correctly aligned, each dot cluster on the right
lies on top of a nucleus on the left with a similar size and outline, and the arrangement of
the clusters (their spacing and relative positions) repeats the arrangement of the nuclei. Some
pairs correspond and some do not. Pairs may be shifted by different amounts, or may show
different cells altogether.

For every image, in manifest order:
1. Copy the 5-character code printed after "receipt" at the bottom of the image.
2. Pick the most distinct dot cluster in the right panel. If there is one, estimate its
   centre (x, y) in µm.
3. In the left panel, find the nucleus that corresponds to that cluster: judge by size, shape
   and its position relative to the other clusters/nuclei, not only by being nearby. If there
   is one, estimate its centre (x, y) in µm.
4. Decide:
   - "match": the panels show the same cells (cluster pattern and nucleus pattern correspond)
     AND the corresponding nucleus centre is within 5 µm of the cluster centre;
   - "no_match": the corresponding nucleus is more than 5 µm from the cluster centre, OR the
     cluster pattern does not correspond to the nuclei at all (different cells);
   - "uncertain": you cannot tell.

Write one JSON object per image, one per line, to the output file you are given, with keys:
  file, receipt, he_nucleus_visible ("yes"/"no"/"unsure"),
  tx_cluster_visible ("yes"/"no"/"unsure"), same_cells ("yes"/"no"/"unsure"),
  correspondence ("match"/"no_match"/"uncertain"),
  usable (true/false: could a careful reviewer use this pair to check alignment?),
  ambiguity ("low"/"medium"/"high"), confidence (0-100),
  he_center_um ([x, y] or null), tx_center_um ([x, y] or null),
  coords_reliable (true/false), reason (one short sentence).
Give coordinates only when you can actually see the object; otherwise null. Do not guess the
image centre by default. When done, reply with the number of lines written and any images you
could not open.
