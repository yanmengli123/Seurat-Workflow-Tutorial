# ============================================================
# 3.Data_Normalize.R - 单细胞数据标准化
# ============================================================
# 功能：消除测序深度差异，使细胞间表达量具有可比性
#
# 为什么需要标准化？
# - 不同细胞的测序深度（总UMI数）不同
# - 高测序深度的细胞会检测到更多基因，表达量数值更高
# - 标准化消除这种技术差异，保留真实的生物学差异
#
# 注意：标准化 ≠ 批次校正
# - 标准化：消除同一实验内的测序深度差异
# - 批次校正：消除不同实验/批次之间的系统性差异
#
# 本脚本介绍两种标准化方法：
# 1. LogNormalize: 传统方法，Seurat默认
# 2. SCTransform: 新方法，Seurat官方推荐
#
# ⚠️ 重要警告：不要在同一个Seurat对象上混合使用两种方法！

# ============================================================
# 加载R包
# ============================================================
library(Seurat)         # 单细胞分析核心包
library(data.table)     # 高性能数据处理
library(stringr)        # 字符串处理
library(tibble)         # 现代数据框
library(patchwork)      # 图形组合
library(sctransform)    # SCTransform标准化方法

# 设置工作目录
setwd("文件目录")

# 读取质控后的Seurat对象
sc_data = readRDS("Seurat_qc.rds")

# ============================================================
# 方法1：LogNormalize（传统方法）
# ============================================================
# LogNormalize包含三个步骤：
# 1. NormalizeData: 标准化
# 2. FindVariableFeatures: 寻找高变基因
# 3. ScaleData: 缩放数据

# --- 简写版本（使用管道操作符 %>%） ---
# 管道操作符将左侧结果传递给右侧函数
sc_data = sc_data %>%
  NormalizeData() %>%         # 标准化：将UMI计数转换为相对表达量
  FindVariableFeatures() %>%  # 寻找高变基因：用于下游降维聚类
  ScaleData()                 # 缩放：均值为0，方差为1，消除量纲影响

# --- 可调整参数版本 ---
# NormalizeData(): 标准化UMI计数
# normalization.method: 标准化方法
#   - "LogNormalize": 默认，log(表达量/总UMI * scale.factor)
#   - "CLR": 中心化对数比值
#   - "RC": 相对计数
# scale.factor: 缩放因子，默认10000
sc_data <- NormalizeData(sc_data,
                         normalization.method = "LogNormalize",
                         scale.factor = 10000)

# FindVariableFeatures(): 寻找高变基因（Highly Variable Features, HVG）
# 高变基因：在细胞间表达差异最大的基因，通常包含最重要的生物学信息
# selection.method: 选择方法
#   - "vst": 方差稳定变换（默认，推荐）
#   - "mean.var.plot": 均值方差图
#   - "dispersion": 离散度
# nfeatures: 选择的高变基因数量，默认2000
sc_data <- FindVariableFeatures(sc_data,
                                selection.method = "vst",
                                nfeatures = 2000)

# ScaleData(): 缩放数据
# 默认仅对高变基因进行缩放（Seurat官方推荐）
# 缩放目的：消除量纲影响，使不同基因具有可比性
# 缩放公式：(x - mean) / sd，结果均值为0，方差为1
sc_data <- ScaleData(sc_data)

# 可选：对全基因进行缩放（计算量更大）
# 同时可以回归掉协变量的影响
# sc_data <- ScaleData(sc_data,
#                      vars.to.regress = c("percent.mt", "S.Score", "G2M.Score"),
#                      features = rownames(sc_data))

# 查看函数帮助文档
?NormalizeData
?FindVariableFeatures
?ScaleData

# ============================================================
# 查看和切换默认Assay
# ============================================================
# Seurat对象可以包含多个Assay（数据层）
# 每个Assay存储不同处理阶段的数据

# 查看当前默认Assay
DefaultAssay(sc_data)

# 切换到RNA Assay
DefaultAssay(sc_data) = "RNA"
DefaultAssay(sc_data)

# ============================================================
# 高变基因可视化
# ============================================================

# VariableFeaturePlot(): 绘制高变基因散点图
# x轴：基因平均表达量
# y轴：基因表达的离散度（标准化后的方差）
# 红色点：被选为高变基因的基因
plot1 <- VariableFeaturePlot(sc_data)

# 提取前10个高变基因
rna_top10 <- head(VariableFeatures(sc_data), 10)

# LabelPoints(): 在图上标注特定基因名
plot2 <- LabelPoints(plot = plot1, points = rna_top10)

# 使用patchwork包并排显示两个图
plot1 | plot2

# ============================================================
# 保存LogNormalize结果
# ============================================================
saveRDS(sc_data, "Seurat_Normalize.rds")

# ============================================================
# 方法2：SCTransform（推荐方法）
# ============================================================
# SCTransform是Seurat官方推荐的标准化方法
# 优势：
# 1. 自动选择高变基因（默认3000个）
# 2. 更好地校正测序深度差异
# 3. 一步完成标准化+寻找HVG+缩放
#
# 注意事项：
# 1. 内存需求更高
# 2. 运行时间更长
# 3. 10万细胞以内建议使用

# 加速包（可选，可显著加快SCTransform速度）
# BiocManager::install("glmGamPoi")

# SCTransform(): 一步完成标准化
# 结果存储在 sc_data@assays$SCT 中
?SCTransform
sc_data <- SCTransform(sc_data)

# 可选：回归掉协变量的影响
# sc_data <- SCTransform(sc_data, vars.to.regress = "percent.mt")
# sc_data <- SCTransform(sc_data, vars.to.regress = c("S.Score", "G2M.Score"))

# 查看默认Assay（现在应该是SCT）
DefaultAssay(sc_data)
DefaultAssay(sc_data) = "SCT"
DefaultAssay(sc_data)

# SCTransform的高变基因可视化
plot3 <- VariableFeaturePlot(sc_data)
sct_top10 <- head(VariableFeatures(sc_data), 10)
plot4 <- LabelPoints(plot = plot3, points = sct_top10)
plot3 | plot4

# ============================================================
# 保存SCTransform结果
# ============================================================
saveRDS(sc_data, "Seurat_Normalize_SCTchangeRNA.rds")

# ============================================================
# 两种方法的注意事项
# ============================================================
# 1. LogNormalize和SCTransform的结果存储在不同的Assay中
# 2. 不要在同一个对象上混合使用两种方法
# 3. 如果需要同时保存两种结果，建议：
#    - 先运行SCTransform
#    - 切换Assay后再运行LogNormalize
# 4. 后续分析请保持使用同一种标准化方法
# 5. 选择建议：
#    - 数据量小（<10万细胞）：优先使用SCTransform
#    - 数据量大（>10万细胞）：可使用LogNormalize
