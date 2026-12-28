# Gene sets for pathway covariance

Put the MSigDB Hallmark collection here as `h.all.symbols.gmt` (human gene
symbols). MSigDB needs a free login: download "h.all.v<version>.Hs.symbols.gmt"
from https://www.gsea-msigdb.org/gsea/msigdb/human/collections.jsp#H and rename
it, or point `realism.gene_sets.file` in study.yml at the file you downloaded.
Record the version you used in the thesis methods.

Any GMT works (name, description, genes; tab-separated), e.g. your own sets of
homeostatic-microglia or disease-associated-microglia genes; add them to the same
file or point another test at another file.
