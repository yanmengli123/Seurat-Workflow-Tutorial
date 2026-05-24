# ============================================================
# 6.1 scRNA_DEG_by_Group.r - 差异表达分析（组间比较）
# ============================================================
# 功能：比较不同组别中同一细胞类型的差异表达基因
#
# 应用场景：
# 1. 药物干预 VS 对照
# 2. 疾病 VS 正常
# 3. 不同时间点比较
#
# 分析思路：
# - 对于每种细胞类型，分别比较疾病组和对照组
# - 找出在疾病状态下表达发生变化的基因
#
# 前置条件：已完成细胞注释

# ============================================================
# 加载R包
# ============================================================
library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)
library(tidyr)
library(stringr)
library(tibble)
library(SingleCellExperiment)
library(Matrix)
library(openxlsx)
library(ggpubr)
library(ggrepel)      # 优化标签显示，防止重叠
library(scRNAtoolVis) # 绘制抖动火山图（jjVolcano）

# 设置工作目录
setwd("文件目录")

# ============================================================
# 数据读取与初始化
# ============================================================
# 读取已经经过细胞注释的Seurat对象
sc_data <- readRDS("E:\\scRNA-seq Analysis\\data\\Seurat_celltype.rds")

# 1. 设置细胞类型信息
# 将细胞类型列设置为细胞身份
Idents(sc_data) <- "celltype.3rd"

# 【选项 A】分析所有亚型（默认）
type <- unique(sc_data$celltype.3rd)

# 【选项 B】只分析特定的几个亚型
type <- c("Excitatory", "Inhibitory")

# ============================================================
# 设置分组信息
# ============================================================
# 定义疾病组的样本ID（使用正则表达式匹配）
disease_pattern <- "GSM9101266|GSM9101267|GSM9101268"

# 新增group列，根据样本ID判断组别
# ifelse(): 条件判断函数
# grepl(): 正则表达式匹配
sc_data$group <- ifelse(grepl(disease_pattern, sc_data$orig.ident), "Disease", "Control")

# 设置为因子类型，控制绘图顺序
sc_data$group <- factor(sc_data$group, levels = c("Control", "Disease"))

# 查看分组结果
print(table(sc_data$orig.ident, sc_data$group))
print(table(sc_data$group))

# ============================================================
# 循环计算差异基因
# ============================================================
# 设置实验组和对照组名称
group_case <- "Disease"  # 实验组
group_ctrl <- "Control"  # 对照组

# 创建结果保存目录
result_dir <- "DEG_by_Group_results"
if (!dir.exists(result_dir)) dir.create(result_dir)

# 初始化用于存储所有结果的数据框
r.deg <- data.frame()

# 循环分析每种细胞类型
# 注意：细胞数小于3的细胞类型会被跳过
for (i in 1:length(type)) {
  cell_name <- type[i]
  message(paste0("正在分析: ", cell_name, " (", i, "/", length(type), ")"))

  try({
    # FindMarkers(): 计算差异表达基因
    # 参数说明：
    #   - only.pos = FALSE: 保留上调和下调基因
    #   - min.pct = 0.25: 基因至少在25%的细胞中表达
    #   - ident.1: 实验组
    #   - ident.2: 对照组
    #   - group.by: 分组列名
    #   - subset.ident: 当前分析的细胞类型
    #   - logfc.threshold: LogFC筛选阈值
    #   - test.use: 检验方法（wilcox: Wilcoxon秩和检验）
    deg <- FindMarkers(sc_data,
                       only.pos = FALSE,
                       min.pct = 0.25,
                       ident.1 = group_case,
                       ident.2 = group_ctrl,
                       group.by = "group",
                       subset.ident = cell_name,
                       logfc.threshold = 0.25,
                       test.use = 'wilcox')

    # 提取基因名
    deg$gene <- rownames(deg)

    # 添加注释列
    deg$cluster <- cell_name  # 标记细胞类型
    deg$unm <- i - 1          # 索引标记

    # 保存单个细胞类型的中间结果
    safe_name <- gsub("/", "_", cell_name)
    file_name <- paste0("0", i, ".", safe_name, '_deg.csv')
    full_path <- file.path(result_dir, file_name)
    write.csv(deg, file = full_path, row.names = FALSE)

    # 合并到总表
    r.deg <- rbind(r.deg, deg)
  })
}

# 检查合并后的数据
head(r.deg)

# ============================================================
# 数据筛选与Top基因提取
# ============================================================

# 1. 筛选显著差异基因
# 阈值：P.adj < 0.05 且 |Log2FC| > 0.5
s.deg <- subset(r.deg, p_val_adj < 0.05 & abs(avg_log2FC) > 0.5)

# 2. 添加分类标签
# 标记上调/下调
s.deg$threshold <- as.factor(ifelse(s.deg$avg_log2FC > 0.5, 'Up', 'Down'))

# 标记显著性等级
s.deg$adj_p_signi <- as.factor(ifelse(s.deg$p_val_adj < 0.05, 'Highly', 'Lowly'))

# 组合标签
s.deg$thr_signi <- paste0(s.deg$threshold, "_", s.deg$adj_p_signi)

# 3. 提取绘图用的Top标签（每个细胞类型取上调前5和下调前5）
top_up_label <- s.deg %>%
  filter(threshold == "Up") %>%
  group_by(cluster) %>%
  top_n(n = 5, wt = avg_log2FC) %>%
  as.data.frame()

top_down_label <- s.deg %>%
  filter(threshold == "Down") %>%
  group_by(cluster) %>%
  top_n(n = -5, wt = avg_log2FC) %>%  # 负值取最小，即下调最显著
  as.data.frame()

top_label <- rbind(top_up_label, top_down_label)

# ============================================================
# 绘制抖动火山图
# ============================================================

# 动态生成颜色板
n_types <- length(unique(r.deg$cluster))

# 预设基础色板
base_colors <- c("#ec8324", "#057c4f", "#b7183a", "#03957b", "#16adc2",
                 "#dd4a3d", "#375289", "#b5a578", "#544f8a",
                 "#E64B35FF", "#4DBBD5FF", "#00A087FF", "#3C5488FF")

# 使用colorRampPalette动态生成颜色
my_tile_col <- colorRampPalette(base_colors)(n_types)

# 绘制火山图
p <- jjVolcano(diffData = r.deg,
               tile.col = my_tile_col,      # 设置每个cluster的背景色
               pSize = 0.4,                 # 基因点的大小
               legend.position = c(0.1, 0.9),
               celltypeSize = 5,            # X轴细胞类型标签大小
               topGeneN = 0) +              # 设为0，屏蔽默认标签
  geom_text_repel(data = top_label,
                  aes(x = cluster, y = avg_log2FC, label = gene),
                  position = position_jitter(seed = 1),
                  show.legend = FALSE,
                  size = 3.5,
                  box.padding = unit(0.3, "lines"),
                  min.segment.length = 0,
                  max.overlaps = 30)

# 保存图片
print(p)
ggsave(file.path(result_dir, "Multigroup_Volcano_Plot.pdf"), plot = p, width = 12, height = 8)

# ============================================================
# 结果解读：
# - avg_log2FC > 0: 在疾病组中上调
# - avg_log2FC < 0: 在疾病组中下调
# - p_val_adj: 校正后的P值（越小越显著）
# - pct.1: 在实验组中表达该基因的细胞比例
# - pct.2: 在对照组中表达该基因的细胞比例
# ============================================================
