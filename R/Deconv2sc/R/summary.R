get_tumor_counts_by_cancer <- function(tcm, title, out.dir) {
  file.suffix <- gsub(" ", "_", title)
  file.path <- paste0(
    out.dir,
    "/",
    file.suffix,
    ".html"
  )
  tcm.tumors <- filter_tcm_by_config(
    readRDS(tcm),
    "data/params/tumors.yaml"
  )
  total <- nrow(tcm.tumors)
  tumors <- tcm.tumors@meta.data[["CancerType"]] %>%
    as.data.frame() %>%
    rename(Cancer = 1) %>%
    group_by(Cancer) %>%
    summarise(n = n()) %>%
    mutate(prop = round(n / total, digits = 2)) %>%
    arrange(desc(n))
  total.row <- c(
    Cancer = "Total",
    n = total,
    prop = 1
  )
  tumors <- rbind(
    total.row,
    tumors
  )
  tumors %>%
    knitr::kable(format = "html", caption = title) %>%
    kableExtra::kable_styling(bootstrap_options = "none") %>%
    kableExtra::column_spec(seq_len(ncol(tumors)), extra_css = "border: 1px solid black;") %>%
    kableExtra::row_spec(0, extra_css = "border-top: 1px solid black; border-bottom: 1px solid black;") %>%
    kableExtra::save_kable(
      file = file.path
    )
  return(
    tumors
  )
}
