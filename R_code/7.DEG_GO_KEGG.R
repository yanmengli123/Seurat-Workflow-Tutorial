# ============================================================
# 7.DEG_GO_KEGG.R - GO和KEGG富集分析
# ============================================================
# 功能：对差异表达基因进行功能富集分析
#
# 为什么要做富集分析？
# 差异基因分析得到的是一堆基因列表
# 富集分析将这些基因映射到具体的生物学功能和通路
#
# GO (Gene Ontology) 分析：
# - BP (Biological Process): 生物学过程（细胞在做什么）
#   例：神经元突触传递、免疫反应、细胞分裂
# - CC (Cellular Component): 细胞组分（蛋白在哪里）
#   例：细胞核、细胞膜、线粒体
# - MF (Molecular Function): 分子功能（分子有什么功能）
#   例：ATP结合、受体活性、激酶活性
#
# KEGG (Kyoto Encyclopedia of Genes and Genomes) 分析：
# - 具体的信号通路和代谢通路
#   例：Alzheimer通路、钙信号通路、细胞周期
# - 帮助研究具体的分子机制和疾病关联
#
# 前置条件：已完成差异基因分析

# ============================================================
# 环境准备与包加载
# ============================================================
library(tidyverse)         # 数据处理和可视化
library(clusterProfiler)   # 富集分析核心包
library(org.Hs.eg.db)      # 人类基因注释数据库
# library(org.Mm.eg.db)    # 若是小鼠数据，使用此包
library(enrichplot)        # 富集分析可视化

# 设置工作目录
setwd("文件目录")

# ============================================================
# 数据读取与细胞类型选择
# ============================================================
# 读取差异基因分析结果
markers <- read_csv("04.Excitatory_deg.csv")

# 规范化cluster名称（防止文件名出错）
markers$cluster <- str_replace_all(markers$cluster, "/", ".")

# 查看当前有哪些Cluster
print(unique(markers$cluster))

# 输入要分析的Cluster（根据研究修改）
target_cluster <- "Excitatory"

# ============================================================
# 提取显著基因与ID转换
# ============================================================
# 提取显著差异基因
input_gene_symbol <- markers %>%
  filter(cluster == target_cluster) %>%
  filter(p_val_adj < 0.05) %>%     # 筛选显著的差异基因
  filter(avg_log2FC > 0.25) %>%    # 筛选上调基因
  pull(gene)

# 转换基因ID (Symbol -> Entrez ID)
# bitr(): Biological ID Translator
# Entrez ID是NCBI的基因ID，用于KEGG等数据库
gene_map <- bitr(input_gene_symbol,
                 fromType = "SYMBOL",     # 输入格式：基因符号
                 toType = "ENTREZID",     # 输出格式：Entrez ID
                 OrgDb = org.Hs.eg.db)    # 人类基因数据库
gene_entrez <- gene_map$ENTREZID

# ============================================================
# GO富集分析
# ============================================================
message("--- 正在进行 GO 分析 ---")

# enrichGO(): GO富集分析
# 参数说明：
#   - gene: 基因列表（Entrez ID格式）
#   - OrgDb: 基因注释数据库
#   - ont: GO类别，"BP"/"CC"/"MF"/"ALL"
#   - pAdjustMethod: P值校正方法，"BH"为Benjamini-Hochberg
#   - pvalueCutoff: P值阈值
#   - qvalueCutoff: Q值阈值（类似FDR）
#   - readable: 是否将ID转回基因符号
ego <- enrichGO(gene = gene_entrez,
                OrgDb = org.Hs.eg.db,
                ont = "ALL",             # 分析所有GO类别
                pAdjustMethod = "BH",
                pvalueCutoff = 1,        # 保存所有结果，后续筛选
                qvalueCutoff = 1,
                readable = TRUE)         # 自动将ID转回Symbol

# 保存原始结果
ego_res <- as.data.frame(ego)
write.table(ego_res,
            file = paste0(target_cluster, "_GO.csv"),
            sep = ",",
            quote = FALSE,
            row.names = FALSE)

# 筛选显著结果并保存
# pvalue < 0.05 且 qvalue < 0.2
ego_filtered <- ego_res %>% filter(pvalue < 0.05 & qvalue < 0.2)
write.table(ego_filtered,
            file = paste0(target_cluster, "_GO_filtered.csv"),
            sep = ",",
            quote = FALSE,
            row.names = FALSE)

# ============================================================
# GO可视化
# ============================================================

# 柱状图：按GO类别分面显示
# drop = TRUE: 移除空类别
# showCategory = 10: 显示前10个通路
# split = "ONTOLOGY": 按BP/CC/MF分面
print(barplot(ego, drop = TRUE, showCategory = 10, split = "ONTOLOGY") +
        facet_grid(ONTOLOGY ~ ., scale = 'free'))

# 气泡图：显示基因比例和P值
print(dotplot(ego, showCategory = 10, orderBy = "GeneRatio", split = "ONTOLOGY") +
        facet_grid(ONTOLOGY ~ ., scale = 'free'))

# ============================================================
# KEGG富集分析
# ============================================================
message("--- 正在进行 KEGG 分析 ---")

# KEGG需要联网，可能因网络原因报错
# 延长网络连接超时时间
options(timeout = 99999)

# enrichKEGG(): KEGG富集分析
# 参数说明：
#   - gene: 基因列表（Entrez ID格式）
#   - organism: 物种代码
#     - "hsa": 人类
#     - "mmu": 小鼠
#     - "rno": 大鼠
ekegg <- enrichKEGG(gene = gene_entrez,
                    organism = "hsa",      # 人类
                    pvalueCutoff = 1,
                    qvalueCutoff = 1)

# 将Entrez ID转回基因符号
ekegg <- setReadable(ekegg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")

# 保存原始结果
kegg_res <- as.data.frame(ekegg)
write.table(kegg_res,
            file = paste0(target_cluster, "_KEGG.csv"),
            sep = ",",
            quote = FALSE,
            row.names = FALSE)

# 筛选显著结果并保存
kegg_filtered <- kegg_res %>% filter(pvalue < 0.05 & qvalue < 0.2)
write.table(kegg_filtered,
            file = paste0(target_cluster, "_KEGG_filtered.csv"),
            sep = ",",
            quote = FALSE,
            row.names = FALSE)

# ============================================================
# KEGG可视化
# ============================================================

# 柱状图
print(barplot(ekegg, drop = TRUE, showCategory = 15))

# 气泡图
print(dotplot(ekegg, showCategory = 15, orderBy = "GeneRatio"))

# ============================================================
# 富集分析结果解读：
# - GeneRatio: 差异基因中属于该通路的比例
# - BgRatio: 背景基因中属于该通路的比例
# - pvalue/p.adjust: 统计显著性
# - Count: 差异基因中属于该通路的基因数
# - geneID: 属于该通路的差异基因列表
# ============================================================
