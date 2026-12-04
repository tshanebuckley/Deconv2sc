source("setup.R")

# Vanilla TCM
tcm.deconv = deconvolve(
  cell_markers = paste0(
    markers.dir, "/tcm.rds"
  ),
  bulk_data_dir = bulk.dir,
  path = paste0(
    out.dir, "/tcm"
  )
)

# TCM with Context
context.deconv = deconvolve(
  cell_markers = paste0(
    markers.dir, "/context.rds"
  ),
  bulk_data_dir = bulk.dir,
  path = paste0(
    out.dir, "/context"
  )
)

# TCM with TME
tme.deconv = deconvolve(
  cell_markers = paste0(
    markers.dir, "/tme.rds"
  ),
  bulk_data_dir = bulk.dir,
  path = paste0(
    out.dir, "/tme"
  )
)
