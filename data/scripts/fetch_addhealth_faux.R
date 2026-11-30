#!/usr/bin/env Rscript
# Export the four faux Add Health high-school networks (R package ergm)
# to CSV node and edge lists.
# Usage (from project root): Rscript data/scripts/fetch_addhealth_faux.R data/raw/addhealth_faux

args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else "data/raw/addhealth_faux"

if (!requireNamespace("ergm", quietly = TRUE))
  install.packages("ergm", repos = "https://cloud.r-project.org")
suppressMessages(library(ergm))  # also loads 'network'

dir.create(out, recursive = TRUE, showWarnings = FALSE)
nets <- c("faux.mesa.high", "faux.magnolia.high", "faux.dixon.high", "faux.desert.high")

for (nm in nets) {
  e <- new.env()
  data(list = nm, package = "ergm", envir = e)
  g <- get(nm, envir = e)

  nodes <- data.frame(id = seq_len(network.size(g)))
  for (a in list.vertex.attributes(g)) {
    if (a != "na") nodes[[a]] <- get.vertex.attribute(g, a)
  }
  el <- as.matrix(g, matrix.type = "edgelist")
  edges <- data.frame(source = el[, 1], target = el[, 2])

  stem <- gsub(".", "_", nm, fixed = TRUE)
  write.csv(nodes, file.path(out, paste0(stem, "_nodes.csv")), row.names = FALSE)
  write.csv(edges, file.path(out, paste0(stem, "_edges.csv")), row.names = FALSE)

  cat(sprintf("%s: n=%d, m=%d, directed=%s, attrs=%s\n",
              nm, nrow(nodes), nrow(edges), is.directed(g),
              paste(setdiff(names(nodes), "id"), collapse = ",")))
}
