# ============================================================
# 2.Data_QC.R - 单细胞数据质量控制（绝对阈值法）
# ============================================================
# 功能：对单细胞RNA-seq数据进行质量控制，过滤低质量细胞
#
# 质量控制的目的：
# 1. 移除低质量细胞（如死细胞、破损细胞、空液滴）
# 2. 移除双细胞（两个细胞被误判为一个）
# 3. 移除红细胞污染
#
# 主要QC指标：
#   - nFeature_RNA: 每个细胞检测到的基因数量
#     * 过低：可能是空液滴或死细胞
#     * 过高：可能是双细胞
#   - nCount_RNA: 每个细胞的总UMI数（Unique Molecular Identifier）
#     * UMI是分子标签，用于PCR扩增前标记原始分子
#   - percent.mt: 线粒体基因占比
#     * 高比例通常表示细胞膜破损（线粒体RNA泄漏）
#   - percent.HB: 血红蛋白基因占比
#     * 高比例表示红细胞污染（常见于血液样本）
#
# 本脚本使用绝对阈值法，即设定固定的数值阈值
# 另一种方法是百分位数法（见2.Data_QC_pct.R）

# 前置条件：已完成步骤1（数据读取与合并）

# ============================================================
# 环境设置
# ============================================================
# 设置工作目录（用户需要修改为自己的路径）
setwd("文件目录")

# 加载必要的R包
library(Seurat)      # 单细胞分析核心包
library(data.table)  # 高性能数据处理
library(stringr)     # 字符串处理
library(tibble)      # 现代数据框
library(ggplot2)     # 绑图语法可视化
library(patchwork)   # 图形组合工具

# ============================================================
# 加载数据
# ============================================================
# 读取步骤1保存的合并Seurat对象
sc_data <- readRDS("Seurat_combined.rds")

# 查看每个样本的细胞数量
# table() 统计频数，@meta.data 访问元数据
table(sc_data@meta.data$orig.ident)

# ============================================================
# 计算QC指标
# ============================================================

# --- 线粒体基因比例 ---
# PercentageFeatureSet(): 计算匹配特定模式的基因占比
# pattern = "^MT-": 匹配以"MT-"开头的基因（人类线粒体基因命名规范）
# 线粒体基因高比例通常意味着细胞死亡或损伤
sc_data[["percent.mt"]] <- PercentageFeatureSet(sc_data, pattern = "^MT-")

# --- 血红蛋白基因比例（可选） ---
# 高血红蛋白比例表示红细胞污染
# 血红蛋白基因列表（人类）
HB.genes <- c("HBA1","HBA2","HBB","HBD","HBE1","HBG1","HBG2","HBM","HBQ1","HBZ")

# CaseMatch(): 大小写不敏感匹配，确保基因名存在于数据中
HB.genes <- CaseMatch(HB.genes, rownames(sc_data))

# 计算血红蛋白基因占比
sc_data[["percent.HB"]] <- PercentageFeatureSet(sc_data, features = HB.genes)

# ============================================================
# 质量评估可视化（过滤前）
# ============================================================

# --- 散点图：检查指标间相关性 ---
# FeatureScatter(): 绘制两个特征之间的散点图
# 用途：观察数据分布，识别异常值

# nCount vs percent.mt: 高UMI数是否伴随高线粒体比例？
FeatureScatter(sc_data, "nCount_RNA", "percent.mt", group.by = "orig.ident")

# nCount vs nFeature: UMI数与基因数应呈正相关
FeatureScatter(sc_data, "nCount_RNA", "nFeature_RNA", group.by = "orig.ident")

# --- 小提琴图：查看各指标分布 ---
# 自定义主题：隐藏x轴标签
theme.set2 = theme(axis.title.x = element_blank())

# 定义要绘制的QC指标
plot.featrures = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.HB")
group = "orig.ident"  # 按样本分组

# 循环绘制每个指标的小提琴图
plots = list()
for (i in c(1:length(plot.featrures))) {
  # VlnPlot(): 小提琴图，展示数据分布形状
  # pt.size = 0: 不显示单个数据点（数据量大时避免过度绘制）
  plots[[i]] = VlnPlot(sc_data, group.by = group, pt.size = 0,
                       features = plot.featrures[i]) + theme.set2 + NoLegend()
}

# wrap_plots(): patchwork包函数，将多个图组合在一起
# nrow=2: 排成2行
violin <- wrap_plots(plots = plots, nrow = 2)
violin

# 保存图像（取消注释以启用）
# ggsave("data_violin_before_qc.pdf", plot = violin, width = 14, height = 8)

# 查看过滤前的细胞数和基因数
dim(sc_data)

# ============================================================
# 查看数据分布特征（帮助确定阈值）
# ============================================================
# quantile(): 计算分位数，帮助了解数据分布

# nFeature_RNA 的低分位数（1%-10%）
# 用于确定基因数的下限阈值
quantile(sc_data$nFeature_RNA, seq(0.01, 0.1, 0.01))

# nFeature_RNA 的高分位数（90%-100%）
# 用于确定基因数的上限阈值
quantile(sc_data$nFeature_RNA, seq(0.9, 1, 0.01))

# nCount_RNA 的分位数
quantile(sc_data$nCount_RNA, seq(0.01, 0.1, 0.01))
quantile(sc_data$nCount_RNA, seq(0.9, 1, 0.01))

# percent.mt 的高分位数
quantile(sc_data$percent.mt, seq(0.9, 1, 0.01))

# percent.HB 的高分位数
quantile(sc_data$percent.HB, seq(0.9, 1, 0.01))

# ============================================================
# 设置质控阈值
# ============================================================
# 注意：不同文献的阈值标准可能不同
# 建议参考原始数据文献的阈值设置

# 基因数下限：过滤表达基因过少的细胞（可能是空液滴）
minGene = 200

# 基因数上限：过滤表达基因过多的细胞（可能是双细胞）
# 设置较低的上限可以部分替代双细胞检测步骤
# 但建议还是使用专门的双细胞检测工具（如DoubletFinder）
maxGene = 10000

# UMI数下限：过滤测序深度过低的细胞
minUMI = 200

# 线粒体比例上限：过滤细胞膜破损的细胞
pctMT = 10

# 血红蛋白比例上限：过滤红细胞污染
pctHB = 1

# ============================================================
# 应用质控过滤
# ============================================================
# subset(): 根据条件筛选细胞
# 使用逻辑运算符组合多个过滤条件
sc_data <- subset(sc_data,
                  subset = nFeature_RNA > minGene &    # 基因数 > 下限
                           nFeature_RNA < maxGene &    # 基因数 < 上限
                           nCount_RNA > minUMI &       # UMI数 > 下限
                           percent.mt < pctMT &        # 线粒体比例 < 上限
                           percent.HB < pctHB)         # 血红蛋白比例 < 上限

# ============================================================
# 质量评估可视化（过滤后）
# ============================================================
# 重新绘制小提琴图，验证过滤效果
plots = list()
for (i in seq_along(plot.featrures)) {
  plots[[i]] = VlnPlot(sc_data, group.by = group, pt.size = 0,
                       features = plot.featrures[i]) + theme.set2 + NoLegend()
}

violin <- wrap_plots(plots = plots, nrow = 2)
violin

# 保存图像
# ggsave("data_violin_after_qc.pdf", plot = violin, width = 14, height = 8)

# 查看过滤后的细胞数和基因数
dim(sc_data)

# ============================================================
# 保存结果
# ============================================================
# 保存质控后的Seurat对象，供后续分析使用
saveRDS(sc_data, "Seurat_qc.rds")

# ============================================================
# QC指标参考范围（人脑单细胞数据）：
# nFeature_RNA: 200-10000
# nCount_RNA: >200
# percent.mt: <10%
# percent.HB: <1%
# ============================================================
