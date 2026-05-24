# ============================================================
# 2.Data_QC_pct.R - 单细胞数据质量控制（百分位数法）
# ============================================================
# 功能：使用百分位数法进行质量控制（自适应阈值）
#
# 与绝对阈值法（2.Data_QC.R）的区别：
#   - 绝对阈值法：使用固定的数值（如 nFeature < 10000）
#   - 百分位数法：使用每个样本自身的分布百分位数（如 Top 5%）
#
# 为什么选择百分位数法？
# 1. 异质性：不同样本的测序深度和细胞类型复杂度差异可能很大
# 2. 避免误删：全局固定阈值可能导致某些样本被过度过滤或过滤不足
# 3. 相对公平：百分位数法能根据每个样本自身分布自适应切除离群值
#
# 适用场景：
#   - 多个样本测序深度差异较大
#   - 样本间细胞类型组成差异明显
#   - 需要更精细的质量控制

# 前置条件：已完成步骤1（数据读取与合并）

# ============================================================
# 环境设置
# ============================================================
setwd("文件目录")

# 加载R包
library(Seurat)
library(data.table)
library(stringr)
library(tibble)
library(ggplot2)
library(patchwork)

# ============================================================
# 加载数据
# ============================================================
sc_data <- readRDS("Seurat_combined.rds")
table(sc_data@meta.data$orig.ident)

# ============================================================
# 计算QC指标
# ============================================================

# 线粒体基因比例
# 人类线粒体基因以"MT-"开头，小鼠以"mt-"开头
sc_data[["percent.mt"]] <- PercentageFeatureSet(sc_data, pattern = "^MT-")

# 血红蛋白基因比例（可选）
# 用于检测红细胞污染
HB.genes <- c("HBA1","HBA2","HBB","HBD","HBE1","HBG1","HBG2","HBM","HBQ1","HBZ")
HB.genes <- CaseMatch(HB.genes, rownames(sc_data))
sc_data[["percent.HB"]] <- PercentageFeatureSet(sc_data, features = HB.genes)

# ============================================================
# 质量评估可视化（过滤前）
# ============================================================

# 散点图：检查指标间相关性
FeatureScatter(sc_data, "nCount_RNA", "percent.mt", group.by = "orig.ident")
FeatureScatter(sc_data, "nCount_RNA", "nFeature_RNA", group.by = "orig.ident")

# 小提琴图：查看各指标分布
theme.set2 = theme(axis.title.x = element_blank())
plot.featrures = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.HB")
group = "orig.ident"

plots = list()
for (i in c(1:length(plot.featrures))) {
  plots[[i]] = VlnPlot(sc_data, group.by = group, pt.size = 0,
                       features = plot.featrures[i]) + theme.set2 + NoLegend()
}

violin <- wrap_plots(plots = plots, nrow = 2)
violin

# ggsave("data_violin_before_qc.pdf", plot = violin, width = 14, height = 8)
dim(sc_data)

# ============================================================
# 设置质控阈值
# ============================================================

# --- 下限（固定值，去除空液滴） ---
minGene = 200  # 最少表达基因数
minUMI = 200   # 最少UMI数

# --- 上限（百分位数，自适应去除双细胞） ---
# 设置为0.95表示去除该样本中最高的5%
high_quantile_gene = 0.95  # nFeature_RNA 的95%分位数
high_quantile_umi = 0.95   # nCount_RNA 的95%分位数

# --- 比例阈值（固定值，去除死细胞/红细胞） ---
pctMT = 10  # 线粒体比例上限
pctHB = 1   # 血红蛋白比例上限

# ============================================================
# 应用质控过滤（逐样本计算阈值）
# ============================================================

# 获取所有样本ID
sample_ids <- unique(sc_data$orig.ident)

# 创建存储通过质控细胞名的向量
cells_to_keep <- c()

# 循环每个样本，单独计算该样本的上限阈值
for (sid in sample_ids) {

  # 提取当前样本的元数据
  current_meta <- sc_data@meta.data[sc_data$orig.ident == sid, ]

  # 计算该样本特定的上限阈值
  # quantile() 计算指定百分位数的值
  maxGene_sample <- quantile(current_meta$nFeature_RNA, probs = high_quantile_gene)
  maxUMI_sample <- quantile(current_meta$nCount_RNA, probs = high_quantile_umi)

  # 筛选符合条件的细胞ID
  # 使用逻辑与(&)组合多个过滤条件
  good_cells <- rownames(current_meta)[
    current_meta$nFeature_RNA > minGene &
    current_meta$nFeature_RNA < maxGene_sample &
    current_meta$nCount_RNA > minUMI &
    current_meta$nCount_RNA < maxUMI_sample &
    current_meta$percent.mt < pctMT &
    current_meta$percent.HB < pctHB
  ]

  # 将通过质控的细胞添加到总列表
  cells_to_keep <- c(cells_to_keep, good_cells)

  # 打印每个样本计算出的阈值（便于检查和记录）
  print(paste0("样本 ", sid,
               " | Gene上限(Top ", (1 - high_quantile_gene) * 100, "%): ", round(maxGene_sample),
               " | UMI上限(Top ", (1 - high_quantile_umi) * 100, "%): ", round(maxUMI_sample)))
}

# 使用筛选出的细胞创建新的Seurat对象
sc_data <- subset(sc_data, cells = cells_to_keep)

# ============================================================
# 质量评估可视化（过滤后）
# ============================================================
plots = list()
for (i in seq_along(plot.featrures)) {
  plots[[i]] = VlnPlot(sc_data, group.by = group, pt.size = 0,
                       features = plot.featrures[i]) + theme.set2 + NoLegend()
}

violin <- wrap_plots(plots = plots, nrow = 2)
violin

# ggsave("data_violin_after_qc.pdf", plot = violin, width = 14, height = 8)
dim(sc_data)

# ============================================================
# 保存结果
# ============================================================
saveRDS(sc_data, "Seurat_qc.rds")

# ============================================================
# 百分位数法 vs 绝对阈值法的选择建议：
# - 百分位数法：样本间差异大、需要自适应过滤时使用
# - 绝对阈值法：样本质量均匀、参考文献有明确阈值时使用
# ============================================================
