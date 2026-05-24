# ============================================================
# 4.Dimensionality_Reduction.R - 降维与聚类分析（标准版）
# ============================================================
# 功能：对单细胞数据进行降维和聚类
#
# 背景知识：
# 单细胞RNA-seq数据通常有20000+个基因（维度）
# 直接分析高维数据计算量大且难以可视化
# 降维的目的：保留主要信息的同时降低数据维度
#
# 主要步骤：
# 1. PCA（主成分分析）：线性降维，提取主要变异方向
# 2. 聚类：基于PCA结果将细胞分组
# 3. UMAP/t-SNE：非线性降维，用于2D可视化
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
library(clustree)  # 用于可视化不同分辨率的聚类结果

# 设置工作目录
setwd("文件目录")

# 读取标准化后的Seurat对象
sc_data = readRDS("Seurat_Normalize.rds")

# 设置随机数种子（确保结果可重复）
# 涉及UMAP和t-SNE的随机初始化
set.seed(1234)

# ============================================================
# 查看和选择Assay
# ============================================================
# 查看对象中所有的Assay
print(sc_data@assays)

# 查看当前默认Assay
DefaultAssay(sc_data)

# 切换到SCT Assay（如果使用了SCTransform）
DefaultAssay(sc_data) = "SCT"

# 或者使用RNA Assay（如果使用了LogNormalize）
DefaultAssay(sc_data) = "RNA"
DefaultAssay(sc_data)

# 查看当前细胞的身份分组
# 可用于探索单双细胞、不同细胞周期、不同Cluster
table(Idents(sc_data))
# Idents(sc_data) = "orig.ident"

# ============================================================
# PCA（主成分分析）
# ============================================================
# PCA: Principal Component Analysis
# 将高维数据投影到低维空间，保留主要变异信息
# 结果存储在 sc_data@reductions$pca 中
sc_data <- RunPCA(sc_data)

# 可视化PCA的前两个维度（PC1 vs PC2）
# 用于检查样本/群体是否分离或是否存在批次效应
DimPlot(object = sc_data, reduction = "pca")

# VizDimLoadings(): 显示每个主成分中贡献最大的基因
# dims = 1:6: 显示前6个主成分
# nfeatures = 20: 每个PC显示20个基因
VizDimLoadings(object = sc_data, dims = 1:6, reduction = "pca", nfeatures = 20)

# DimHeatmap(): 绘制主成分相关的基因热图
# cells = 500: 随机选择500个细胞
# balanced = TRUE: 正负贡献基因各取一半
DimHeatmap(sc_data, dims = 1:6, cells = 500, balanced = TRUE)

# ============================================================
# 选择合适的主成分数
# ============================================================
# ElbowPlot(): 绘制肘部图
# x轴：主成分序号
# y轴：每个主成分的标准差（解释的变异量）
# 选择标准差开始趋于平稳的"拐点"
ElbowPlot(sc_data, ndims = 50)

# 计算每个PC的方差贡献百分比
pct <- sc_data[["pca"]]@stdev / sum(sc_data[["pca"]]@stdev) * 100

# 计算累积贡献百分比
cumu <- cumsum(pct)
cumu

# 选择合适的PC数
# 通常选择20-40个PC
# 一般选择累积贡献达到80%/90%时的PC数
pcs = 1:40

# ============================================================
# 细胞聚类
# ============================================================
# FindNeighbors(): 计算邻接图（kNN图）
# 基于选定的主成分计算细胞间的相似性
sc_data <- FindNeighbors(sc_data, dims = pcs)

# FindClusters(): 基于邻接图进行聚类
# resolution: 分辨率参数
#   - 值越大，聚类数目越多（得到更多小cluster）
#   - 值越小，聚类数目越少（得到更少大cluster）
#   - 通常范围：0.1-2.0

# 测试多个分辨率
seq = seq(0.1, 2, by = 0.1)
for (res in seq) {
  sc_data = FindClusters(sc_data, resolution = res)
}

# clustree(): 可视化不同分辨率的聚类树状图
# 帮助选择合适的分辨率
# prefix: 聚类结果的列名前缀
p1 = clustree(sc_data, prefix = "RNA_snn_res.") + coord_flip()
p = p1 + plot_layout(widths = c(3, 1))
p

# ============================================================
# 非线性降维（UMAP/t-SNE）
# ============================================================

# 选择一个分辨率进行后续分析
sc_data <- FindNeighbors(sc_data, reduction = "pca", dims = pcs) %>%
  FindClusters(resolution = 0.5)  # 根据clustree结果选择合适分辨率

# RunUMAP(): UMAP降维
# UMAP: Uniform Manifold Approximation and Projection
# 优点：速度快，能保持全局结构
sc_data <- RunUMAP(sc_data, reduction = "pca", dims = pcs) %>%
  # RunTSNE(): t-SNE降维
  # t-SNE: t-distributed Stochastic Neighbor Embedding
  # 优点：能很好地展示局部结构
  RunTSNE(dims = pcs, reduction = "pca")

# ============================================================
# 可视化结果
# ============================================================

# UMAP图：按聚类着色
DimPlot(sc_data, reduction = "umap", label = T)

# UMAP图：按样本着色
DimPlot(sc_data, reduction = "umap", label = F, group.by = "orig.ident")

# t-SNE图：按聚类着色
DimPlot(sc_data, reduction = "tsne", label = T)

# t-SNE图：按样本着色
DimPlot(sc_data, reduction = "tsne", label = F, group.by = "orig.ident")

dev.off()

# ============================================================
# 保存结果
# ============================================================
saveRDS(sc_data, "Seurat_DimensionalityReduction.rds")

# ============================================================
# 参数选择建议：
# - PC数：通常20-40，查看ElbowPlot选择
# - 分辨率：根据clustree图和研究目的选择
#   - 发现大类细胞：低分辨率（0.1-0.5）
#   - 发现亚群细胞：高分辨率（0.8-1.5）
# ============================================================
