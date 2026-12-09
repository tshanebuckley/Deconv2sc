library(tidyverse)
library(ggplot2)
library(Seurat)
library(cellGeometry)
library(ComplexHeatmap)
library(circlize)
source("../R/utils.R")
source("../R/deconv.R")
source("../R/markers.R")

# variables that should NOT change
proj.dir = "/ix/hpark/bulk2SC"
bulk.type = "skcm"
data.dir = paste0(proj.dir, "/data")
out.dir = paste0(proj.dir, "/outputs")
params.dir = paste0(proj.dir, "/params")
bulk.dir = paste0(data.dir, "/bulk/", bulk.type)
atlas.dir = paste0(data.dir, "/atlas")
atlas.suffix = "_with_depth2.rds"
tme.dir = paste0(data.dir, "/tme")

# variables to set
resolution = "depth2_label" # depth1_label or depth2_label
bulk.data = "Gide"
tme.target = "jerby_arnon"
context.dir = "skcm"
context.yaml = "skcm_primary_tumor.yaml" # file in the params dir
seed = 123 # any integer

# some code to set the full paths for running the data
CD4.file = paste0(atlas.dir, "/CD4", atlas.suffix)
CD8.file = paste0(atlas.dir, "/CD8", atlas.suffix)
bulk.dir = paste0(bulk.dir, "/", bulk.data)
context.file = paste0(params.dir, "/", context.yaml)
tme.dir = paste0(tme.dir, "/", tme.target)
out.dir = paste0(out.dir, "/", resolution)
markers.dir = paste0(out.dir, "/markers")