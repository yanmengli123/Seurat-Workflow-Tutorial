# ============================================================
# 4.Dimensionality_Reduction_harmony.R - 降维聚类（Harmony批次校正版）
# ============================================================
# 功能：使用Harmony进行批次校正后再降维聚类
#
# 与标准版的区别：
# - 标准版：直接基于PCA结果进行聚类和降维
# - Harmony版：先用Harmony校正批次效应，再基于校正后的结果进行聚类
#
# 什么时候需要Harmony？
# 1. 整合了多个样本（尤其是不同批次、不同实验条件）
# 2. PCA图中样本明显分离（批次效应）
# 3. 希望消除技术差异，保留生物学差异
#
# Harmony原理：
# - 在PCA空间中迭代校正批次效应
# - 保留细胞间的生物学相似性
# - 消除样本/批次间的技术差异
#
# 前置条件：已完成质控和标准化

# ============================================================
# 加载R包
# ============================================================
library(Seurat)
library(data.table)
library(stringr)
library(tibble)
library(ggplot2)
library(patchwork)
library(clustree)
library(harmony)  # Harmony批次校正包

# 设置工作目录
setwd("文件目录")

# 读取标准化后的Seurat对象
sc_data = readRDS("Seurat_Normalize.rds")

# 设置随机数种子
set.seed(1234)

# ============================================================
# 查看和选择Assay
# ============================================================
print(sc_data@assays)
DefaultAssay(sc_data)
DefaultAssay(sc_data) = "SCT"
DefaultAssay(sc_data) = "RNA"
DefaultAssay(sc_data)

# 查看细胞身份分组
table(Idents(sc_data))

# ============================================================
# PCA（主成分分析）- 必要步骤
# ============================================================
# PCA是后续所有分析的基础
sc_data <- RunPCA(sc_data)

# 可视化PCA结果
DimPlot(object = sc_data, reduction = "pca")

# 查看主成分相关基因
VizDimLoadings(object = sc_data, dims = 1:6, reduction = "pca", nfeatures = 20)

# 绘制热图
DimHeatmap(sc_data, dims = 1:6, cells = 500, balanced = TRUE)
dev.off()

# ElbowPlot查看主成分贡献
ElbowPlot(sc_data, ndims = 50)

# 计算累积贡献百分比
pct <- sc_data[["pca"]]@stdev / sum(sc_data[["pca"]]@stdev) * 100
cumu <- cumsum(pct)
cumu

# 选择合适的PC数
pcs = 1:40

# ============================================================
# Harmony批次校正
# ============================================================
# RunHarmony(): 执行Harmony批次校正
# 参数说明：
#   - object: Seurat对象
#   - group.by.vars: 批次变量列名（如样本ID）
#   - reduction: 基于哪个降维结果进行校正（通常是"pca"）
#   - dims: 使用的主成分数
#   - assay.use: 使用的Assay
#   - plot_convergence: 是否绘制收敛曲线
#   - max.iter: 最大迭代次数
#   - reduction.save: 保存结果的名称
sc_data <- RunHarmony(object = sc_data,
                      group.by.vars = "orig.ident",  # 指定批次变量
                      reduction = "pca",             # 基于PCA结果校正
                      dims = pcs,                    # 使用选定的PC数
                      assay.use = "RNA",             # 选择特定的assay
                      plot_convergence = TRUE,       # 显示收敛曲线
                      max.iter = 20,                 # 最大迭代次数
                      reduction.save = "harmony"     # 保存结果的名称
)

# 检查Harmony结果
print(sc_data[["harmony"]])
names(sc_data@reductions)

# ============================================================
# 可视化批次校正效果
# ============================================================
# 对比PCA和Harmony的结果
# 如果批次校正成功，Harmony图中样本应该更好地混合
p1 <- DimPlot(sc_data, reduction = "pca", group.by = "orig.ident") +
  ggtitle("PCA Before Harmony")
p2 <- DimPlot(sc_data, reduction = "harmony", group.by = "orig.ident") +
  ggtitle("Harmony Embedding")
p3 <- p1 + p2
p3

# ============================================================
# 细胞聚类（使用Harmony结果）
# ============================================================
# FindNeighbors(): 基于Harmony校正后的结果计算邻接图
# 注意：此处使用 reduction="harmony" 而非 "pca"
sc_data <- FindNeighbors(sc_data, reduction = "harmony", dims = pcs)

# 测试多个分辨率
seq = seq(0.1, 2, by = 0.1)
for (res in seq) {
  sc_data = FindClusters(sc_data, resolution = res)
}

# 绘制clustree树状图
p1 = clustree(sc_data, prefix = "RNA_snn_res.") + coord_flip()
p = p1 + plot_layout(widths = c(3, 1))
p

# ============================================================
# 非线性降维（使用Harmony结果）
# ============================================================
sc_data <- FindNeighbors(sc_data, reduction = "harmony", dims = pcs) %>%
  FindClusters(resolution = 0.5)

# UMAP和t-SNE都基于Harmony校正后的结果
sc_data <- RunUMAP(sc_data, reduction = "harmony", dims = pcs) %>%
  RunTSNE(dims = pcs, reduction = "harmony")

# ============================================================
# 可视化结果
# ============================================================
DimPlot(sc_data, reduction = "umap", label = T)
DimPlot(sc_data, reduction = "umap", label = F, group.by = "orig.ident")
DimPlot(sc_data, reduction = "tsne", label = T)
DimPlot(sc_data, reduction = "tsne", label = F, group.by = "orig.ident")

dev.off()

# ============================================================
# 保存结果
# ============================================================
saveRDS(sc_data, "Seurat_DimensionalityReduction_harmony_40_0.5.rds")

# ============================================================
# Harmony vs 标准流程的选择：
# - 单样本或批次效应不明显：使用标准流程
# - 多样本或存在明显批次效应：使用Harmony
# - 判断方法：查看PCA图中样本是否分离
# ============================================================
