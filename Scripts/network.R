# Portable analysis adapted from: core/rebuild_network_without_D17.R
suppressPackageStartupMessages({
  library(dplyr)
  library(igraph)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
})
project <- 'Data'
base <- "outputs/watertable_mags_vmags_diversity"
out <- output_dir('network')
dir.create(out, recursive = TRUE, showWarnings = FALSE)
vpath <- file.path(project, "virus/all_vmags_coverage_merged_ave_new.csv")
hpath <- file.path(project, "mags/high_medium_mags_coverage_merged_ave.csv")
v <- as.matrix(read.csv(vpath, row.names = 1, check.names = FALSE))
h <- as.matrix(read.csv(hpath, row.names = 1, check.names = FALSE))
ss <- intersect(colnames(v), colnames(h))
stopifnot(length(ss) == 90, "D17" %in% ss, all(is.finite(v)), all(is.finite(h)))
rebuild <- function(samples, name) {
  n <- length(samples)
  min_present <- ceiling(.2 * n)
  vv <- v[rowSums(v[, samples, drop = FALSE] > 0) >= min_present, samples, drop = FALSE]
  hh <- h[rowSums(h[, samples, drop = FALSE] > 0) >= min_present, samples, drop = FALSE]
  vv <- vv[apply(vv, 1, sd) > 0, , drop = FALSE]
  hh <- hh[apply(hh, 1, sd) > 0, , drop = FALSE]
  r <- cor(t(vv), t(hh), method = "pearson")
  r <- pmax(-1, pmin(1, r)) * 1
  dim(r) <- c(nrow(vv), nrow(hh))
  dimnames(r) <- list(rownames(vv), rownames(hh))
  tstat <- abs(r) * sqrt((n - 2) / pmax(0, 1 - r^2))
  pval <- 2 * pt(tstat, df = n - 2, lower.tail = FALSE)
  q <- matrix(p.adjust(as.vector(pval), method = "BH"), nrow = nrow(r), dimnames = dimnames(r))
  ix <- which(abs(r) >= .9 & pval < .05 & q < .05, arr.ind = TRUE)
  edges <- data.frame(from = rownames(r)[ix[, 1]], to = colnames(r)[ix[, 2]],
                      r = r[ix], p = pval[ix], q = q[ix])
  edges$sign <- ifelse(edges$r >= 0, "Positive", "Negative")
  g <- graph_from_data_frame(edges, directed = FALSE)
  V(g)$kind <- ifelse(V(g)$name %in% rownames(v), "Virus", "MAG")
  comp <- components(g)
  metrics <- data.frame(network = name, samples = n, minimum_prevalence_samples = min_present,
    candidate_vmags = nrow(vv), candidate_mags = nrow(hh), tests = length(r),
    vmags = sum(V(g)$kind == "Virus"), mags = sum(V(g)$kind == "MAG"),
    edges = ecount(g), positive_edges = sum(edges$r > 0), negative_edges = sum(edges$r < 0),
    components = comp$no, largest_component = max(comp$csize),
    max_MAG_degree = max(degree(g)[V(g)$kind == "MAG"]))
  write.csv(edges, file.path(out, paste0(name, "_edges.csv")), row.names = FALSE)
  list(edges = edges, graph = g, metrics = metrics)
}
before <- rebuild(ss, "all_90_samples")
after <- rebuild(setdiff(ss, "D17"), "without_D17_89_samples")
key <- function(e) paste(e$from, e$to, sep = "|")
edge_change <- full_join(before$edges %>% select(from, to, r_before = r, q_before = q),
                        after$edges %>% select(from, to, r_after = r, q_after = q), by = c("from", "to")) %>%
  mutate(status = case_when(is.na(r_before) ~ "Gained", is.na(r_after) ~ "Lost", TRUE ~ "Retained"))
write.csv(edge_change, file.path(out, "edge_changes.csv"), row.names = FALSE)
metrics <- bind_rows(before$metrics, after$metrics)
write.csv(metrics, file.path(out, "network_comparison_metrics.csv"), row.names = FALSE)
