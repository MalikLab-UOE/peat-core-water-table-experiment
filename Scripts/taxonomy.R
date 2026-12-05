# Portable analysis adapted from: core/rerun_deseq_restore_original_taxa.R + replot_host_taxa_trimmed_mean.R
options(contrasts=c('contr.treatment','contr.poly'))
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(RColorBrewer)
})

project <- 'Data'
root <- '.'
out <- output_dir('taxonomy')
dir.create(out, recursive = TRUE, showWarnings = FALSE)
read_project <- function(path, ...) read.csv(file.path(project, path), ...)
otu <- coverage_table('mags')
meta <- sample_metadata(TRUE)
selected <- read_project("mags/deseqmags.csv")[[1]]
tax <- bind_rows(read_project("mags/gtdbtk.ar53.summary.tsv", sep = "\t"),
                 read_project("mags/gtdbtk.bac120.summary.tsv", sep = "\t"))
parse_tax <- function(x) {
  pieces <- strsplit(x, ";", fixed = TRUE)
  t(vapply(pieces, function(p) {
    if (length(p) < 3 || anyNA(p[1:3]) || any(grepl("Unclassified", p[1:3], ignore.case = TRUE)))
      return(c(phylum_pure = "Unknown", taxa = "Unknown"))
    p <- sub("^[a-z]__", "", p[1:3])
    if (any(p == "")) return(c(phylum_pure = "Unknown", taxa = "Unknown"))
    c(phylum_pure = p[2], taxa = paste(substr(p[1], 1, 1), p[2], p[3], sep = ";"))
  }, character(2)))
}
tax <- bind_cols(tax, as.data.frame(parse_tax(tax$classification)))
stopifnot(!anyDuplicated(otu$Genome), !anyDuplicated(tax$user_genome),
          !anyDuplicated(meta$Sample_name), all(selected %in% otu$Genome))
host <- otu %>% filter(Genome %in% selected) %>%
  left_join(tax %>% select(user_genome, phylum_pure, taxa), by = c("Genome" = "user_genome"))
stopifnot(!anyNA(host$taxa))
samples <- setdiff(names(otu), "Genome")
stopifnot(length(samples) == 90, all(samples %in% meta$Sample_name))

# Reconstruct the original joint host/virus palette without using old abundance values.
pred <- read_project("hvlinks/Host_prediction_to_genome_m90.csv") %>%
  filter(!grepl("GB_GCA_|RS_GCF_", Host.genome))
pred <- bind_cols(pred, as.data.frame(parse_tax(pred$Host.taxonomy)))
mapping <- read_project("virus/vmags_singlegenom_map.tsv", sep = "\t", header = FALSE)
names(mapping) <- c("Genome", "Virus")
mapping$Genome <- gsub("\\./|\\.fasta", "", mapping$Genome)
virus_selected <- read_project("virus/deseq_vmags.csv")[[1]]
old_virus_ids <- read.csv("Data/virus/all_vmags_coverage_merged_ave_new.csv")[[1]]
virus_tax <- data.frame(Genome = intersect(virus_selected, old_virus_ids)) %>%
  left_join(mapping %>% inner_join(pred %>% select(Virus, taxa, phylum_pure) %>% distinct(), by = "Virus"), by = "Genome") %>%
  mutate(taxa = coalesce(taxa, "Unknown"), phylum_pure = coalesce(phylum_pure, "Unknown"))
palette_taxa <- bind_rows(host %>% select(taxa, phylum_pure), virus_tax %>% select(taxa, phylum_pure)) %>%
  distinct() %>% arrange(phylum_pure, taxa)
palette <- setNames(colorRampPalette(brewer.pal(12, "Paired"))(nrow(palette_taxa)), palette_taxa$taxa)
palette["Unknown"] <- "#7F7F7F"


suppressPackageStartupMessages(library(DESeq2))
comparisons <- list(NAT_vs_DAM = c("NAT", "DAM"), NAT_vs_RES = c("NAT", "RES"), DAM_vs_RES = c("DAM", "RES"))
selected_new <- list()
summary_rows <- list()
for (kind in c("mags", "vmags")) {
  message("Running DESeq2 for ", kind)
  cts <- coverage_matrix(kind,'read_count')
  stopifnot(all(is.finite(cts)), all(cts >= 0), all(cts == round(cts)), !anyDuplicated(rownames(cts)))
  md <- meta[match(colnames(cts), meta$Sample_name), ]
  stopifnot(identical(md$Sample_name, colnames(cts)))
  md$Sample <- factor(md$Sample, c("DAM", "NAT", "RES"))
  rownames(md) <- md$Sample_name
  cts <- cts[rowSums(cts) > 0, , drop = FALSE]
  dds <- DESeqDataSetFromMatrix(cts, md, ~ Sample)
  dds <- estimateSizeFactors(dds, type = "poscounts")
  dds <- DESeq(dds, minReplicatesForReplace = 3, quiet = FALSE)
  result_list <- lapply(names(comparisons), function(nm) {
    pair <- comparisons[[nm]]
    # Preserve original results() defaults, including alpha=0.1 for independent filtering.
    rr <- as.data.frame(results(dds, contrast = c("Sample", pair)))
    rr$Genome <- rownames(rr)
    rr$contrast <- nm
    rr$significant <- !is.na(rr$padj) & rr$padj < .05
    rr
  })
  rr <- bind_rows(result_list)
  ids <- unique(rr$Genome[rr$significant])
  selected_new[[kind]] <- ids
  norm <- counts(dds, normalized = TRUE)[ids, , drop = FALSE]
  means <- sapply(c("DAM", "RES", "NAT"), function(g) rowMeans(norm[, md$Sample == g, drop = FALSE]))
  grouped <- data.frame(MAG = ids, Group = colnames(means)[max.col(means, ties.method = "first")], means, row.names = ids)
  old_ids <- if (kind == "mags") selected else virus_selected
  audit <- data.frame(Genome = union(old_ids, ids)) %>%
    mutate(old_selected = Genome %in% old_ids, new_selected = Genome %in% ids)
  summary_rows[[kind]] <- data.frame(Type = kind, tested = nrow(dds), old_selected = length(old_ids),
    new_selected = length(ids), retained = length(intersect(ids, old_ids)),
    gained = length(setdiff(ids, old_ids)), lost = length(setdiff(old_ids, ids)))
  write.csv(rr, file.path(out, paste0(kind, "_DESeq2_all_contrasts.csv")), row.names = FALSE)
  write.csv(grouped, file.path(out, paste0(kind, "_DESeq2_selected.csv")))
  write.csv(audit, file.path(out, paste0(kind, "_selection_comparison.csv")), row.names = FALSE)
  write.csv(data.frame(Sample_name = colnames(dds), size_factor = sizeFactors(dds)), file.path(out, paste0(kind, "_size_factors.csv")), row.names = FALSE)
  saveRDS(dds, file.path(out, paste0(kind, "_DESeq2_fit.rds")))
  print(summary_rows[[kind]])
}
summary_table <- bind_rows(summary_rows)
write.csv(summary_table, file.path(out, "selection_summary.csv"), row.names = FALSE)

# Restore the original mapping multiplicity and mean-per-category calculation exactly.
host_new <- otu %>% filter(Genome %in% selected_new$mags) %>%
  left_join(tax %>% select(user_genome, taxa, phylum_pure), by = c("Genome" = "user_genome"))
votu <- coverage_table('vmags')
virus_info <- pred %>% select(Virus, taxa, phylum_pure) %>% distinct() %>%
  left_join(mapping, by = "Virus")
virus_new <- votu %>% filter(Genome %in% selected_new$vmags) %>%
  left_join(virus_info %>% select(Genome, taxa, phylum_pure), by = "Genome", relationship = "many-to-many") %>%
  mutate(taxa = coalesce(taxa, "Unknown"), phylum_pure = coalesce(phylum_pure, "Unknown"))
original_aggregate <- function(x, type) {
  x %>% select(taxa, phylum_pure, all_of(samples)) %>%
    pivot_longer(all_of(samples), names_to = "Sample_name", values_to = "Abundance") %>%
    left_join(meta %>% select(Sample_name, Sample, Depth), by = "Sample_name") %>%
    group_by(Sample, Depth, taxa, phylum_pure) %>%
    summarise(mean_abundance = mean(Abundance, na.rm = TRUE), .groups = "drop") %>%
    group_by(Sample, Depth) %>% mutate(relative_abundance = mean_abundance / sum(mean_abundance)) %>%
    ungroup() %>% mutate(Type = type)
}
fig <- bind_rows(original_aggregate(host_new, "Host"), original_aggregate(virus_new, "Virus"))
legend_map <- fig %>% distinct(taxa, phylum_pure) %>% arrange(phylum_pure, taxa)
new_palette <- setNames(colorRampPalette(brewer.pal(12, "Paired"))(nrow(legend_map)), legend_map$taxa)
new_palette["Unknown"] <- "#7F7F7F"
fig <- fig %>% mutate(Sample = factor(Sample, c("NAT", "RES", "DAM")),
  Depth = factor(sub(" cm", "", Depth), c("5", "20")), taxa = factor(taxa, rev(legend_map$taxa)))
check <- fig %>% group_by(Type, Sample, Depth) %>% summarise(total = sum(relative_abundance), .groups = "drop")
stopifnot(all(abs(check$total - 1) < 1e-10))

write.csv(fig,file.path(out,'plot_values_original_aggregation.csv'),row.names=FALSE)
write.csv(data.frame(taxa=names(new_palette),color=new_palette),file.path(out,'palette.csv'),row.names=FALSE)
