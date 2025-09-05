library(Seurat)
library(SeuratData)
library(SeuratWrappers)
library(patchwork)
library(tidyverse)
library(writexl)
library(Matrix)
library(loupeR)

data1 <- readRDS("/storage2/liuxiaodongLab/jiangjing/Projects/YutingFu/PD_YutingFu/20250604_brain_mouse/allsamples_6replicates_mnn_rm_mixed_rm_genes_add_1.5m_umap_annotationed_250514.rds")

rat <- data1
mouse <- readRDS("/storage2/liuxiaodongLab/jiangjing/Projects/YutingFu/PD_YutingFu/20250604_brain_mouse/02.mouseBrain_308Clusters/rat_converted_sc_data.rds")

mouse$celltype <- mouse$Cell_subclass


mouse$dataset <- "mouseBrain_308Clusters"
rat$dataset <- "Our_data"
rat$sample <- rat$orig.ident
mouse$sample <- mouse$batchId
rat$celltype <- rat$celltypes_250514_new

rat <- subset(rat, idents = c("Graft-AC","Graft-Neuron","Graft-OLG"), invert = TRUE)

rat_counts <- GetAssayData(rat, assay = "RNA", slot = "counts")
rat_data <- GetAssayData(rat, assay = "RNA", slot = "data")
rat_meta <- rat@meta.data

# 获取当前所有基因名
all_genes <- rownames(rat_counts)

# 步骤1: 删除以"GRCh38"开头的基因
# 找出不以"GRCh38"开头的基因
keep_genes <- !grepl("^GRCh38", all_genes)

# 步骤2: 去除"mRatBN7.2-"前缀
# 只处理大鼠基因（保留不以"GRCh38"开头的基因）
new_gene_names <- sub("^mRatBN7\\.2-", "", all_genes)

# 创建基因过滤后的对象
filtered_counts <- rat_counts[keep_genes, ]
filtered_data <- rat_data[keep_genes, ]
rownames(filtered_counts) <- new_gene_names[keep_genes]
rownames(filtered_data) <- new_gene_names[keep_genes]

rat_filtered <- CreateSeuratObject(
  counts = filtered_counts,
  assay = "RNA",
  meta.data = rat_meta
)
rat_filtered[["RNA"]] <- SetAssayData(
  rat_filtered[["RNA"]],
  slot = "data",
  new.data = filtered_data
)

common_genes <- intersect(rownames(rat_filtered), rownames(mouse))
print(common_genes,ncol(common_genes))

# 7. 合并对象
sobj <- merge(
  x = rat_filtered[common_genes, ],
  y = mouse[common_genes, ],
  add.cell.ids = c("Rat", "Mouse")
)

# 8. 处理Seurat v5的分层数据
if (packageVersion("Seurat") >= "5.0.0") {
  # 合并所有层
  sobj[["RNA"]] <- JoinLayers(sobj[["RNA"]])

  # 获取计数数据 - 安全方式
  counts_layer <- Layers(sobj[["RNA"]], search = "counts")
  if (length(counts_layer) > 0) {
    counts <- LayerData(sobj, assay = "RNA", layer = counts_layer[1])
  } else {
    # 如果counts层不存在，使用data层
    warning("Counts layer not found. Using data layer instead.")
    data_layer <- Layers(sobj[["RNA"]], search = "data")
    counts <- LayerData(sobj, assay = "RNA", layer = data_layer[1])
  }
} else {
  # Seurat v4
  counts <- GetAssayData(sobj, assay = "RNA", slot = "counts")
}

# 9. 验证结果
cat("\n=== 大鼠基因名示例 ===\n")
head(rownames(rat_filtered))
cat("\n=== 小鼠基因名示例 ===\n")
head(rownames(mouse))
cat("\n=== 合并后基因名示例 ===\n")
head(rownames(sobj))
cat("\n=== 细胞数量 ===\n")
cat("大鼠:", ncol(rat_filtered), "\n")
cat("小鼠:", ncol(mouse), "\n")
cat("合并:", ncol(sobj), "\n")

saveRDS(sobj, "./preprocess_merge_data.rds")

