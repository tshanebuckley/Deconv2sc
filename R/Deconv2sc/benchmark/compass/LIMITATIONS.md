# Limitations for the methods section (COMPASS benchmark, tree signature)

Numbers are from the STAD and HNSC 10x runs (December 2026); files under
`census_run/results/` on the analysis machine.

1. **Absolute cell counts depend on bulk depth.** COMPASS returns
   abundances in units of the reference's per-cell expression, so a count is
   only right when the bulk's per-cell depth matches the reference. The
   pipeline fits in count space with no bulk conversion (`convert_bulk:
   "none"`, `count_space: true`, as cellGeometry's vignette advises: one or the
   other) and keeps these counts (`est_cells`) beside the proportions it scores.
   Real bulk has no per-cell depth, so read `est_cells` as relative abundance
   on the reference's scale, comparable within a bulk kind, not as true cell
   numbers. An earlier setting, quantile mapping (`qqmap`), moved proportion R2
   by -0.07 to +0.07 against no conversion (calibration_qqmap.csv) and put
   totals on the reference's per-cell scale (about 1e-4 of the true cells).
2. **Counts are inflated even at matched depth.** On pseudo-bulk built from the
   same TCM cells as the signature (depth factor 1), estimated/true cells was
   1.15-1.66. The pseudo-bulk truth is right: `simulate_bulk(times = 3)` draws
   3 cells per sampled count, and truth is scored as count x 3.
3. **Query depth differs from the reference.** Mean UMIs per cell over the
   signature genes, CELLxGENE / TCM, were 0.52-0.62 (STAD) and 1.22-1.46
   (HNSC) (depth_calibration.csv). Dividing counts by this factor helped HNSC
   and hurt STAD, so depth explains only part of the count error.
4. **Leakage onto absent states.** Raw depth1/depth2 signatures put 43-65% of
   the estimate on states absent from a sample; the tree signature 0-17%.
   Zeroing estimates whose 95% CI reaches 0 removed absent and present cells
   at similar rates for the tree (13% vs 12%), so it is not used.
5. **Tree search is optimistic.** TCM is both the signature reference and the
   pseudo-bulk the search scores against (no held-out cells, by design), so
   its R2 is optimistic.
6. **Different test sets per signature.** Each signature relabels CELLxGENE
   cells onto its own states (ProjecTILs, confidence >= 0.5) and draws its own
   pseudo-bulk, so signatures are not scored on identical samples. The tree is
   compared with raw depth1 after mapping each node to its majority TCM depth1
   label; the tree's own-node R2 is lower because similar sibling nodes trade
   cells.
7. **Scoring choices.** Truth is padded with zeros for signature states absent
   from a sample, and R2 is pooled over state x sample.
8. **HNSC reference without integration.** STACAS found no anchors between
   HNSC's two TCM batches at the tree's states, so that ProjecTILs reference
   was built without batch integration; 7,067 of 15,000 HNSC cells passed
   confidence 0.5 (STAD 10,542).
9. **Not yet tested.** qqmap on depth2 signatures (runtime: 15-25 min per fit);
   cancers beyond STAD and HNSC; real bulk (Gide).
