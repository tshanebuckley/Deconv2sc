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

# TCM w/context -----------------------------
tcm.context = cellGeometry::mergeMarkers(
  mk1 = tcm.cd4.context,
  mk2 = tcm.cd8.context,
  transform = "none"
)

tcm.context.out = marker_pipeline(
  tcm.context,
  out_dir = paste0(
    markers.dir, "/context"
  )
)

# single_marker_heatmap(
#   tcm.context,
#   out_dir = markers.dir,
#   filename = fname("context_heatmap")
# )

# save the markers
saveRDS(
  tcm.context.out$mk_deconv,
  # tcm.context,
  paste0(markers.dir, "/context.rds")
)

# TCM w/context -----------------------------
