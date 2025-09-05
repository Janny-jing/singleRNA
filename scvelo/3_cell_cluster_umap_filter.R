rm(list = ls())
library(Seurat)
library(magrittr)
library(dplyr)
setwd("/storage2/liuxiaodongLab/jiangjing/Projects/YutingFu/PD_YutingFu/20250902_last_h9_scvelo_vivnolow")
data1 <- readRDS("/storage2/liuxiaodongLab/jiangjing/Projects/YutingFu/PD_YutingFu/20250902_last_h9_scvelo_vivnolow/new_count_umap_dim18_spread2.5_mindist0.7_celltypes_updated_last_rightname_changelow_20250729.rds")
data2 <- readRDS("/storage2/liuxiaodongLab/jiangjing/Projects/YutingFu/PD_YutingFu/scvelo_all/new_umap_dim18_spread2.5_mindist0.7_celltypes_250418_orig.cellnames_last.rds")

# 假设 data1 和 data2 都是 Seurat 对象

# 提取 data2 的 orig.cell.names，以 barcode 为 key 构建映射
# 注意：orig.cell.names 应该是 data2@meta.data 中的一列，且行名是 barcode
mapping_df <- data2@meta.data[, "orig.cell.names", drop = FALSE]
# 行名就是 barcode，确保没有重复
rownames(mapping_df) <- rownames(mapping_df)  # 确保行名正确

# 使用 match 或 left_join 将 data2 的 orig.cell.names 添加到 data1
# 方法1: 使用 match
matched_names <- mapping_df[match(rownames(data1@meta.data), rownames(mapping_df)), "orig.cell.names", drop = TRUE]

# 将结果添加到 data1 的 meta.data 中
data1@meta.data$orig.cell.names <- matched_names

# 可选：检查是否有 NA（表示在 data2 中找不到对应 barcode）
if (any(is.na(data1@meta.data$orig.cell.names))) {
  warning("Some barcodes in data1 were not found in data2")
}
saveRDS(data1, file = "new_count_umap_dim18_spread2.5_mindist0.7_celltypes_updated_last_rightname_changelow_20250804_revised_origcellnames.rds")

##修改barcode
if (sum(is.na(data1@meta.data$orig.cell.names)) > 0) {
  warning("orig.cell.names 包含 NA 值，需修复！")
}

# 若存在 NA，用原始行名（如细胞 barcode）填充 NA 的 orig.cell.names
row_names <- ifelse(
  is.na(data1@meta.data$orig.cell.names),
  rownames(data1@meta.data),  # 原始行名（如细胞 barcode）
  data1@meta.data$orig.cell.names
)
# UMAP embeddings
umap_embeddings <- Embeddings(data1, reduction = "umap")
rownames(umap_embeddings) <- row_names
write.csv(umap_embeddings, "cell_embeddings.csv")

# meta.data
cell_clusters <- data1@meta.data[, 'human_celltypes_20250729', drop = FALSE]
rownames(cell_clusters) <- row_names
write.csv(cell_clusters, "cell_clusters.csv")