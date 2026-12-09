# Prototypes — open items

## TODO: decide what keeps a merge or split in the automatic resolution search

**Status:** tabled (2026-12-04).

### The design we agreed on

Resolution discovery built into the deconvolution:

1. Deconvolve the real bulk at every resolution level of the cell-flow graph
   (`compute_tree_edges()` / `add_resolved_hierarchy_columns()`, or
   `depth1_label` → `depth2_label`) and pick the starting resolution from those
   results.
2. Tune that resolution into a mixed one by merging and splitting along the
   graph: the graph says which siblings a merge absorbs and what a split
   separates. Angles between signature columns set the **order** in which
   merges and splits are tried. cellGeometry deconvolution is cheap, so each
   candidate can be deconvolved.

### What is still open: the value that decides

Something from the deconvolution result has to say whether a candidate is
kept, and choose the starting level. Findings so far (real TCellMap depth1
markers, real merged pseudo-bulk; synthetic atlases with a known design):

| decision value | result |
|---|---|
| sum of off-diagonal cosine similarity, keep if lower | degenerate: every one of 24 greedy merges lowered it, down to 2 types; it accepts every merge and rejects every split |
| mean off-diagonal cosine similarity | nearly so: fell in 17 of 24 merges, minimum at 3 types |
| `cos_similarity()` of a fit, in general | reads only the signature (`deconv$mk`); the bulk affects it only through which genes survive the sync |
| cellGeometry relative SE, `var.e` | rank correlation −0.59 with true per-type R² across 26 types, but misses the worst one (CD4 naive, R² −2.77, relative SE 0.18 vs 0.175 for well-estimated CD4 Tisg) |
| relative SE, OLS / HC0 / HC3 | weaker: −0.31 / −0.46 / −0.32 |
| per-type R² on held-out pseudo-bulk from atlas cells (`auto_resolution_dc()`, implemented) | known design, ~400 cells per subtype, `r2_min` 0.5: 13/13 genuine splits kept, 13/13 fake folded back; ~60 cells: 10/13, 11/13. Without holding cells out, 14/26 fake subtypes passed |
| bootstrap stability on the bulk (tested, then dropped by choice) | at threshold 0.2: 13/13 genuine, 11/13 fake |

Options left on the table:

1. `var.e` relative SE from each real deconvolution — fully on real data,
   moderate signal.
2. Held-out pseudo-bulk built from the atlas (truth at every level) —
   most accurate in tests; decision not made on the real bulk.
3. Both: pseudo-bulk decides; the real-bulk deconvolution (SEs, fit) is
   reported alongside as a check.

Leaning: 3.

### Other loose ends

- `marker_pipeline()`'s co-expression trim + Otsu cut drops 10 of 26 depth1
  types on real markers (~43% of pseudo-bulk cells), mostly CD4/CD8 twin
  states whose shared markers are removed. `marker_pipeline_angle.R` (25°)
  keeps 25 types; adopting it into `markers.R` is undecided.
- No depth2 simulation exists, so depth2 can be checked only by summing to
  depth1 parents (`depth2_angle_check.R`).
