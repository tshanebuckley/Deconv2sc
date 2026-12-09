source("setup.R")# Load TCM with and without context or TME

# CD4
tcm.cd4 = build_cell_markers(
  CD4.file,
  label = resolution
)
# CD8
tcm.cd8 = build_cell_markers(
  CD8.file,
  label = resolution
)

# TCM ---------------------------------------
tcm = cellGeometry::mergeMarkers(
  mk1 = tcm.cd4,
  mk2 = tcm.cd8,
  transform = "none"
)

tcm.out = marker_pipeline(
  tcm,
  out_dir = paste0(
    markers.dir, "/tcm"
  )
)

# single_marker_heatmap(
#   tcm,
#   out_dir = markers.dir,
#   filename = fname("tcm_heatmap")
# )

# save the markers
saveRDS(
  tcm.out$mk_deconv,
  # tcm,
  paste0(markers.dir, "/tcm.rds")
)

# TCM ---------------------------------------