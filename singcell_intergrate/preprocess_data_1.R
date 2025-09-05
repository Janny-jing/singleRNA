library(Seurat)
library(Matrix)
library(dplyr)

# 加载数据
rat <- readRDS("/storage2/liuxiaodongLab/jiangjing/Projects/YutingFu/PD_YutingFu/20250604_brain_mouse/allsamples_6replicates_mnn_rm_mixed_rm_genes_add_1.5m_umap_annotationed_250514.rds")
mouse <- readRDS("/storage2/liuxiaodongLab/jiangjing/Projects/YutingFu/PD_YutingFu/20250604_brain_mouse/02.mouseBrain_308Clusters/rat_converted_sc_data.rds")

# 设置元数据
mouse$celltype <- mouse$Cell_subclass
mouse$dataset <- "mouseBrain_308Clusters"
rat$dataset <- "Our_data"
rat$sample <- rat$orig.ident
mouse$sample <- mouse$batchId
rat$celltype <- rat$celltypes_250514_new

# 过滤不需要的细胞类型
rat <- subset(rat, idents = c("Graft-AC","Graft-Neuron","Graft-OLG"), invert = TRUE)

# 大鼠基因处理
all_genes <- rownames(rat)
keep_genes <- !grepl("^GRCh38", all_genes)
new_gene_names <- sub("^mRatBN7\\.2-", "", all_genes)

# 创建基因过滤后的对象
rat_filtered <- rat[keep_genes, ]
rownames(rat_filtered) <- new_gene_names[keep_genes]

# 更新标准化数据
if ("data" %in% slotNames(rat_filtered[["RNA"]])) {
  data_matrix <- GetAssayData(rat_filtered, slot = "data")
  rownames(data_matrix) <- new_gene_names[keep_genes]
  rat_filtered <- SetAssayData(rat_filtered, slot = "data", new.data = data_matrix)
}

# 策略：从大鼠数据中抽样
# 1. 确定每个样本的抽样数量
set.seed(123)  # 设置随机种子保证可重复性
sample_names <- unique(rat_filtered$sample)
n_cells_per_sample <- 1000  # 每个样本抽取的细胞数

# 2. 创建抽样后的子集
sampled_cells <- c()

for (samp in sample_names) {
  # 获取当前样本的细胞ID
  sample_cells <- colnames(rat_filtered)[rat_filtered$sample == samp]
  
  # 如果样本细胞数不足1000，则取全部
  n_to_sample <- min(length(sample_cells), n_cells_per_sample)
  
  # 随机抽样
  sampled_cells <- c(sampled_cells, sample(sample_cells, size = n_to_sample))
}

# 创建抽样后的大鼠子集
rat_sampled <- rat_filtered[, sampled_cells]

# 3. 验证抽样结果
cat("\n=== 抽样后大鼠数据 ===\n")
print(rat_sampled)
cat("抽样后细胞数量:", ncol(rat_sampled), "\n")
cat("每个样本的细胞数量:\n")
print(table(rat_sampled$sample))

# 4. 获取共同基因
common_genes <- intersect(rownames(rat_sampled), rownames(mouse))
cat("\n共同基因数量:", length(common_genes), "\n")

# 5. 合并对象
sobj <- merge(
  x = rat_sampled[common_genes, ],
  y = mouse[common_genes, ],
  add.cell.ids = c("Rat", "Mouse")
)

# 6. 处理Seurat v5的分层数据
if (packageVersion("Seurat") >= "5.0.0") {
  # 检查层数量
  layers_before <- length(Layers(sobj[["RNA"]]))
  cat("合并前层数量:", layers_before, "\n")
  
  # 只有多于1层时才需要合并
  if (layers_before > 1) {
    cat("合并层...\n")
    sobj[["RNA"]] <- JoinLayers(sobj[["RNA"]])
  }
  
  layers_after <- length(Layers(sobj[["RNA"]]))
  cat("合并后层数量:", layers_after, "\n")
  
  # 获取计数数据
  counts_layer <- Layers(sobj[["RNA"]], search = "counts")
  if (length(counts_layer) > 0) {
    counts <- LayerData(sobj, assay = "RNA", layer = counts_layer[1])
  } else {
    data_layer <- Layers(sobj[["RNA"]], search = "data")
    counts <- LayerData(sobj, assay = "RNA", layer = data_layer[1])
  }
} else {
  counts <- GetAssayData(sobj, assay = "RNA", slot = "counts")
}

# 7. 验证结果
cat("\n=== 最终对象摘要 ===\n")
print(sobj)

cat("\n=== 细胞数量 ===\n")
cat("大鼠(抽样):", ncol(rat_sampled), "\n")
cat("小鼠:", ncol(mouse), "\n")
cat("合并:", ncol(sobj), "\n")

# 8. 保存合并后的对象
saveRDS(sobj, "./sampled_merge_data.rds")
cat("抽样合并对象已保存\n")

# 9. 添加后续分析代码
# 设置样本分组
sobj$group <- ifelse(grepl("^Rat_", colnames(sobj)), "Rat", "Mouse")

# 降维聚类分析
sobj <- NormalizeData(sobj)
sobj <- FindVariableFeatures(sobj)
sobj <- ScaleData(sobj)
sobj <- RunPCA(sobj, verbose = FALSE)

# 使用Harmony去除批次效应
library(harmony)
sobj <- RunHarmony(sobj, 
                   group.by.vars = "dataset",
                   reduction = "pca",
                   dims.use = 1:30,
                   project.dim = FALSE)

# UMAP可视化
sobj <- RunUMAP(sobj, reduction = "harmony", dims = 1:30)
p1 <- DimPlot(sobj, group.by = "celltype", split.by = "group")
p2 <- DimPlot(sobj, group.by = "group")
p1 + p2

ggsave("umap_integrated.png", width = 14, height = 6)

