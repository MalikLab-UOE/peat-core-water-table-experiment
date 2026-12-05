library(DESeq2)
library(SummarizedExperiment)
library(rlang)
library(dplyr)
library(reshape2)
library(ggplot2)

# 创建 DESeq2 对象
otutable <- read.csv("Data/virus/all_vmags_coverage_merged_ave_new.csv", row.names = 1)
otutable <- as.data.frame(lapply(otutable, function(x) as.numeric(as.character(x))),
                          row.names = rownames(otutable))
otutable <- as.data.frame(otutable)  # 如果你后续需要 data.frame 类型
otutable <- otutable*100000
meta <- read.csv("Data/samplelist_drought.csv")
meta <- meta[match(colnames(otutable), meta$Sample_name), ]
dds <- DESeqDataSetFromMatrix(countData = round(otutable*100),  # DESeq2 需要整数
                              colData = meta,
                              design = ~ Sample)

# 运行差异分析
cts <- counts(dds)

cts <- cts[rowSums(cts, na.rm = TRUE) > 0, , drop = FALSE]
cts <- cts[, colSums(cts, na.rm = TRUE) > 0, drop = FALSE]

dds <- DESeqDataSetFromMatrix(
  countData = cts,
  colData = as.data.frame(colData(dds))[colnames(cts), , drop = FALSE],
  design = design(dds)
)

dds <- estimateSizeFactors(dds, type = "poscounts")
dds <- DESeq(dds,minReplicatesForReplace = 3)

vsd <- varianceStabilizingTransformation(dds, blind = TRUE)
vst_counts <- assay(vsd)
# 提取差异结果
res_nat_dam <- results(dds, contrast = c("Sample", "NAT", "DAM"))
res_nat_rest <- results(dds, contrast = c("Sample", "NAT", "RES"))
res_dam_rest <- results(dds, contrast = c("Sample", "DAM", "RES"))

#dds_lrt <- DESeq(dds, test = "LRT", reduced = ~ 1)
#res_lrt <- results(dds_lrt)
# 按 padj < 0.05 筛选显著项
#sig_lrt <- res_lrt[which(res_lrt$padj < 0.05 & !is.na(res_lrt$padj)), ]
#sig_ids <- rownames(sig_lrt)

get_sig_ids <- function(res, cutoff = 0.05) {
  sig <- res[which(res$padj < cutoff & !is.na(res$padj)), ]
  return(rownames(sig))
}

sig_ids <- unique(c(
  get_sig_ids(res_nat_dam),
  get_sig_ids(res_nat_rest),
  get_sig_ids(res_dam_rest)
))

norm_counts <- counts(dds, normalized = TRUE)
sig_norm_counts <- norm_counts[sig_ids, ]

# 假设分组信息在 meta$Treatment，确保行名和样本名一致
group_means <- sapply(unique(meta$Sample), function(g) {
  rowMeans(sig_norm_counts[, meta$Sample == g, drop = FALSE])
})
# group_means 是一个 matrix，行为 MAG，列为组（NAT, REST, DAM）

group_assignment <- apply(group_means, 1, function(x) {
  names(x)[which.max(x)]  # 找出哪一组丰度最大
})

grouped_df <- data.frame(
  MAG = rownames(group_means),
  Group = group_assignment,
  group_means
)


# 转置为 sample × MAG
vst_counts_t <- t(vst_counts)

# 筛选 MAG 列
matched_mags <- intersect(colnames(vst_counts_t), grouped_df$MAG)
grouped_df <- grouped_df[grouped_df$MAG %in% matched_mags, ]
vst_counts_t <- vst_counts_t[, matched_mags]

# 聚合函数
get_group_vst_total <- function(group_name) {
  mags <- grouped_df$MAG[grouped_df$Group == group_name]
  rowSums(vst_counts_t[, mags, drop = FALSE])
}

# 计算总和
vst_nat  <- get_group_vst_total("NAT")
vst_rest <- get_group_vst_total("RES")
vst_dam  <- get_group_vst_total("DAM")

# 组合成数据框
df_vst <- data.frame(
  Sample = rownames(meta),
  Treatment = meta$Sample,
  NAT = vst_nat,
  RES = vst_rest,
  DAM = vst_dam
)

# 转 long format 方便标准化 & 绘图
df_long <- melt(df_vst, id.vars = c("Sample", "Treatment"),
                variable.name = "MAG_Group", value.name = "vst_total")

# z-score 标准化（每个 group 内做）
df_long <- df_long |>
  group_by(MAG_Group) |>
  mutate(zscore_abundance = scale(vst_total)[, 1]) |>  # scale() 返回 matrix
  ungroup()

# 统计每个优势组包含的物种(MAG)数量
mag_counts_per_group <- table(grouped_df$Group)
#write.csv(grouped_df,"deseq_vmags.csv")

print(mag_counts_per_group)

df_long$Treatment <- factor(
  df_long$Treatment,
  levels = c("NAT", "RES", "DAM")
)

df_long$MAG_Group_label <- dplyr::recode(
  df_long$MAG_Group,
  "NAT" = "Near natural group (n = 1,207)",
  "RES" = "Restored group (n = 1,102)",
  "DAM" = "Damaged group (n = 840)"
)

