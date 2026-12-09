source("setup.R")

# CD4 w/context
tcm.cd4.context = build_cell_markers(
  CD4.file,
  label = resolution,
  filters.file = context.file
)
# CD8 w/context
tcm.cd8.context = build_cell_markers(
  CD8.file,
  label = resolution,
  filters.file = context.file
)

# TME - currenlty hard-coded to Jerby-Arnon

# Convenience function to clean the raw Jerby-Arnon dataset, which is a combination
# of Tirosh data and new generated data. Processing includes converting TPM back to
# linear scale and Harmonization via Seurat's implementation via anchor-based integration:
# FindIntegrationAnchors + IntegrateData with reduction = "rpca"
clean_jerby.arnon = function(
    dir_jerby.arnon
) {
  
  # ---- Load the TPM and Metadata into a Seurat object correcting to the exprected scale ----
  tpm.data = read.csv(
    paste0(
      dir_jerby.arnon,
      "/tpm.csv"
    ),
    row.names = 1
  )
  tpm.data = convert_log2tpm10_to_cellgeometry_scale(tpm.data)
  meta.data = read.csv(
    paste0(
      dir_jerby.arnon,
      "/annotations.csv"
    ),
    row.names = 1
  )
  jerby_arnon_obj = Seurat::CreateSeuratObject(counts = tpm.data, meta.data = meta.data)
  
  ja.file = paste0(
    dir_jerby.arnon,
    "/seurat.rds"
  )
  
  saveRDS(
    jerby_arnon_obj,
    ja.file
  )
  
  return(
    list(
      file = ja.file,
      data = jerby_arnon_obj
    )
  )
  
}

clean = clean_jerby.arnon(tme.dir)

tme = build_cell_markers(
  clean$file,
  label = "cell.types"
)

tcm.context = cellGeometry::mergeMarkers(
  mk1 = tcm.cd4.context,
  mk2 = tcm.cd8.context,
  transform = "none"
)

# TCM w/TME ---------------------------------
tcm.tme = cellGeometry::mergeMarkers(
  mk1 = tcm.context,
  mk2 = tme,
  remove_subclass = c("?", "T.CD4", "T.CD8"),
  transform = "qq"
)

tcm.tme.out = marker_pipeline(
  tcm.tme,
  out_dir = paste0(
    markers.dir, "/tme"
  )
)

# single_marker_heatmap(
#   tcm.tme,
#   out_dir = markers.dir,
#   filename = fname("tme_heatmap")
# )

# save the markers
saveRDS(
  tcm.tme.out$mk_deconv,
  # tcm.tme,
  paste0(markers.dir, "/tme.rds")
)

# TCM w/TME ---------------------------------
