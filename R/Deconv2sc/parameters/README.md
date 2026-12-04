# Usage

At this point, running this should be minimal.

The setup.R file should mostly remain unchanges unless someone else wants to run this in the future. The main changes are if you want to run this for another resolution. In this case, just change "resolution" in setup.R.

As cellGeometry is a geometric method, we need to account for as much context as possible, which means that we at least need to merge the CD4 and CD8 references into one signature matrix before running deconvolution. It also means that extra cell types may lose real signal. More importantly, with too few cell types defined, we will get other cell type's signal captured as noise into our deconvolution targets. Therefore, we run these scripts to test the assertion that with addition of context and extra cell types capture background will improve deconvolution (tested on pseudo-bulk).

Running this code generates the processed signature matrices for 3 different conditions from TCM:

1. TCM: CD4 + CD8
2. TCM with context: filtered by tissue and cancer type
3. TCM with TME: context plus a representative TME set

1. Run script 01 to generate the signature matrices 
2. Run script 02 to run the actual deconvolution
3. Run script 03 to generate the cosine similarity figures
