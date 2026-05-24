# ============================================================
# 5.Annotation_Auto.R - 自动细胞类型注释（SingleR）
# ============================================================
# 功能：使用SingleR自动注释细胞类型
#
# SingleR原理：
# 1. 将每个细胞的表达谱与参考数据集中的已知细胞类型进行比较
# 2. 找到最相似的参考细胞类型作为注释结果
# 3. 基于相关性评分进行匹配
#
# SingleR自带7个参考数据集：
# 人类数据（5个）：
#   - HumanPrimaryCellAtlasData: 人类初级细胞图谱（14M）
#   - BlueprintEncodeData: Blueprint和ENCODE数据（292M）
#   - DatabaseImmuneCellExpressionData: 免疫细胞表达数据库（24M）
#   - MonacoImmuneData: Monaco免疫细胞数据（8.6M）
#   - NovershternHematopoieticData: 造血细胞数据（16M）
#
# 小鼠数据（2个）：
#   - ImmGenData: 小鼠免疫基因组数据（56M）
#   - MouseRNAseqData: 小鼠RNA-seq数据（42M）
#
# 注意：参考数据集存储在celldex包中，首次使用需下载
# 建议将参考数据集下载到本地，避免每次联网下载
# 相关下载链接已放入reference_data文件夹

# ============================================================
# 加载R包
# ============================================================
library(Seurat)
library(data.table)
library(stringr)
library(tibble)
library(ggplot2)
library(patchwork)
library(SingleR)  # 自动细胞类型注释包

# 设置工作目录
setwd("文件目录")

# 读取降维聚类后的Seurat对象
sc_data = readRDS("Seurat_DimensionalityReduction_harmony_40_0.5.rds")

# ============================================================
# 加载参考数据集
# ============================================================
# 方法1：从本地加载（推荐，避免重复下载）
load("E:\\scRNA-seq Analysis\\SingleR_ref\\HumanPrimaryCellAtlasData.rda")

# 方法2：从网络下载（首次使用时）
# BiocManager::install("celldex")
# library(celldex)
# ref <- HumanPrimaryCellAtlasData()

# 设置参考数据集
ref_data <- ref_hpca

# 查看参考数据集中的细胞类型
# 主要细胞类型（粗粒度注释）
table(ref_data@colData@listData[["label.main"]])

# 细胞亚型（细粒度注释）
table(ref_data@colData@listData[["label.fine"]])

# ============================================================
# 准备注释数据
# ============================================================
# GetAssayData(): 获取表达矩阵
# layer = "data": 获取标准化后的数据（对数值）
# 可以选择RNA或SCT Assay
testdata = GetAssayData(object = sc_data@assays$RNA, layer = "data")
# testdata = GetAssayData(object = sc_data@assays$SCT, layer = "data")

# 获取聚类信息
clusters <- sc_data@meta.data$seurat_clusters

# ============================================================
# 运行SingleR
# ============================================================
# SingleR(): 自动细胞类型注释
# 参数说明：
#   - test: 测试数据（表达矩阵）
#   - ref: 参考数据集
#   - clusters: 聚类标签（可选，按聚类注释更快）
#   - assay.type.test: 测试数据的Assay类型
#   - labels: 参考数据的标签列
#   - assay.type.ref: 参考数据的Assay类型
cellpred <- SingleR(test = testdata,
                    ref = ref_data,
                    clusters = clusters,
                    assay.type.test = "logcounts",
                    labels = ref_data@colData@listData[["label.main"]],  # 使用主要标签
                    assay.type.ref = "logcounts")

# ============================================================
# 将注释结果添加到Seurat对象
# ============================================================
# 创建聚类-细胞类型映射表
celltype = data.frame(ClusterID = rownames(cellpred),
                      celltype = cellpred$labels,
                      stringsAsFactors = F)

# 在metadata中创建SingleR列
sc_data@meta.data$SingleR = NA

# 将聚类水平的注释映射到每个细胞
for (i in 1:nrow(celltype)) {
  sc_data@meta.data[which(sc_data$seurat_clusters == celltype$ClusterID[i]), 'SingleR'] <- celltype$celltype[i]
}

# ============================================================
# 注释结果可视化
# ============================================================

# 热图：显示每个聚类与参考细胞类型的匹配得分
p = plotScoreHeatmap(cellpred)

# UMAP和t-SNE可视化
p1 <- DimPlot(sc_data, group.by = "SingleR", label = T, reduction = "tsne")
p2 <- DimPlot(sc_data, group.by = "SingleR", label = T, reduction = "umap")
p3 <- p1 | p2
p3

# ============================================================
# 保存结果
# ============================================================
saveRDS(sc_data, "Seurat_SingleR.rds")

# ============================================================
# SingleR使用建议：
# 1. 选择与研究组织匹配的参考数据集
# 2. label.main: 粗粒度注释（如T细胞、B细胞）
# 3. label.fine: 细粒度注释（如CD4+ T细胞、CD8+ T细胞）
# 4. 自动注释结果需要结合生物学知识验证
# 5. 可以作为手动注释的参考，但不应完全依赖
# ============================================================
