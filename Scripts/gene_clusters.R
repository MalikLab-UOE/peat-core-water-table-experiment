# Portable analysis adapted from: original_project/virus/geneclusteroverlap.R
suppressPackageStartupMessages({library(dplyr);library(tidyr);library(tibble)})


cluster_df <- read.delim(
  "Data/virus/wtexperiment_vmags_cluster.tsv",
  header = FALSE,
  sep = "\t",
  stringsAsFactors = FALSE
)

colnames(cluster_df) <- c("Cluster_Rep", "Member_Seq")

cluster_df <- cluster_df %>%
  mutate(vmag = stringr::str_extract(Member_Seq, "^.*(_bin_\\d+|\\.part_\\d+)"))

missing_vmag <- sum(is.na(cluster_df$vmag))

if (missing_vmag > 0) {
  warning(paste("警告：有", missing_vmag, "条序列未成功匹配到 vMAG，请检查命名格式！"))
}

cluster_to_vmag <- cluster_df %>%
  dplyr::select(Cluster_Rep, vmag) %>%
  tidyr::drop_na(vmag) %>%
  dplyr::distinct()

otu_matrix <- read.csv(
  "Data/virus/all_vmags_coverage_merged_ave_new.csv",
  row.names = 1,
  check.names = FALSE
)

colnames(otu_matrix)[is.na(colnames(otu_matrix))] <- paste0(
  "Unknown_Col_",
  which(is.na(colnames(otu_matrix)))
)

colnames(otu_matrix)[colnames(otu_matrix) == ""] <- paste0(
  "Empty_Col_",
  which(colnames(otu_matrix) == "")
)

metadata <- read.csv(
  "Data/samplelist_drought_new.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

colnames(metadata)[is.na(colnames(metadata))] <- paste0(
  "Unknown_Col_",
  which(is.na(colnames(metadata)))
)

colnames(metadata)[colnames(metadata) == ""] <- paste0(
  "Empty_Col_",
  which(colnames(metadata) == "")
)

metadata <- metadata %>%
  filter(Sample_name %in% colnames(otu_matrix))

otu_long <- otu_matrix %>%
  rownames_to_column("vmag") %>%
  pivot_longer(
    cols = -vmag,
    names_to = "Sample_name",
    values_to = "Coverage"
  )

vmag_in_groups_raw <- otu_long %>%
  inner_join(metadata, by = "Sample_name") %>%
  filter(Coverage > 0)

depth_order  <- c("5", "20")
sample_order <- c("NAT", "RES", "DAM")

desired_order <- c(
  "5 cm Near natural",
  "5 cm Restored",
  "5 cm Damaged",
  "20 cm Near natural",
  "20 cm Restored",
  "20 cm Damaged"
)

vmag_in_groups <- vmag_in_groups_raw %>%
  dplyr::mutate(
    Sample_label = dplyr::recode(
      Sample,
      "NAT" = "Near natural",
      "RES" = "Restored",
      "DAM" = "Damaged"
    ),
    Group = paste0(Depth, " cm ", Sample_label)
  ) %>%
  dplyr::filter(Group %in% desired_order) %>%
  dplyr::mutate(Group = factor(Group, levels = desired_order)) %>%
  dplyr::select(vmag, Group) %>%
  dplyr::distinct()

cluster_in_groups <- cluster_to_vmag %>%
  dplyr::inner_join(vmag_in_groups, by = "vmag") %>%
  dplyr::select(Cluster_Rep, Group) %>%
  dplyr::distinct()

upset_input <- cluster_in_groups %>%
  mutate(Present = 1) %>%
  pivot_wider(
    names_from = Group,
    values_from = Present,
    values_fill = 0
  ) %>%
  column_to_rownames("Cluster_Rep")

all_groups <- desired_order[desired_order %in% colnames(upset_input)]

all_groups_reversed <- rev(all_groups)

print("期望从上到下的顺序为：")
print(all_groups)

print("实际喂给 UpSetR 的反转顺序（从下到上绘制）为：")
print(all_groups_reversed)


out <- output_dir('gene_clusters');dir.create(out,recursive=TRUE,showWarnings=FALSE)
write.csv(upset_input,file.path(out,'cluster_presence_by_group.csv'))
patterns <- as.data.frame(table(apply(upset_input,1,paste0,collapse='')),stringsAsFactors=FALSE)
patterns <- patterns[order(-patterns$Freq),]
names(patterns) <- c('membership_pattern','clusters')
write.csv(patterns,file.path(out,'intersection_counts.csv'),row.names=FALSE)
stopifnot(identical(as.integer(head(patterns$clusters,4)),c(9695L,7779L,2698L,2358L)))
