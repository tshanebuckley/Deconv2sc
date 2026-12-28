# Gene sets for pathway covariance

Put the MSigDB Hallmark collection here as `h.all.symbols.gmt` (human gene
symbols). MSigDB needs a free login: download "h.all.v<version>.Hs.symbols.gmt"
from https://www.gsea-msigdb.org/gsea/msigdb/human/collections.jsp#H and rename
it, or point `realism.gene_sets.file` in study.yml at the file you downloaded.
Record the version you used in the thesis methods.

Any GMT works (name, description, genes; tab-separated), e.g. your own sets of
homeostatic-microglia or disease-associated-microglia genes; add them to the same
file or point another test at another file.

## Cortex: DLPFC subpopulation markers

The cortex sampling test also reads `green2024_dlpfc_states.gmt`: one gene set per
cell-type subpopulation from Green et al. 2024 (doi:10.1038/s41586-024-07871-6),
Supplementary Table 2 (1.65 million DLPFC nuclei, 437 ROSMAP participants). Download that
table from the paper's page and put it in this folder; the GMT is built from it (name each
set after its subpopulation, e.g. `GREEN2024_MIC.12`). Pathway covariance for cortex is
computed within each cell type (`pathway_within: true`), so these sets measure state
structure inside a cell type rather than differences between cell types.

## iMGL: what is scored

The iMGL tests score 8 Hallmark sets (listed in study.yml) and the Tirosh 2016 S-phase and
G2/M lists, which come from Seurat (`builtin: [seurat_cc_2019]`) and need no file.
