# ============================================================
# 5.Annotation_Manual.R - 手动细胞类型注释
# ============================================================
# 功能：使用已知的Marker基因手动注释细胞类型
#
# 与自动注释（SingleR）的区别：
# - SingleR：基于参考数据集自动匹配，速度快但可能不准确
# - 手动注释：基于已知Marker基因和生物学知识，更准确但需要专业知识
#
# 分级注释策略（推荐）：
# 1. 第一级：大类注释（Immune、Neural、Endothelial等）
# 2. 第二级：亚群注释（Excitatory、Inhibitory、Microglia等）
# 3. 第三级：结合AI辅助进一步细化
#
# 参考资源：
# - 已发表文献的Marker基因（Method、Supplementary Table）
# - CellMarker数据库：http://www.bio-bigdata.center/
# - GeneCards基因查询：https://www.genecards.org/
#
# 前置条件：已完成降维聚类

# 如果您觉得这个分享对您有所帮助，欢迎关注
# Bilibili：Broca区想发言
# GitHub：A-Ben-Mao
# 在这里抛砖引玉，希望大家能集万家之所长

#### 写在前面 ####
# 参考同领域专业文献进行注释
# 如果你是根据已经发表文献的二次分析
# 那么可以直接参考原始文献对的细胞类型marker进行注释
# 即使整合了多个样本的二次分析也可参考
# 一般在method、supplement table中可见

# 一些前辈们整理的细胞类型marker
# https://www.jianshu.com/p/15dddefc7038
# https://www.jianshu.com/p/3b28efe61a8f

# 需要注意的是一个Gene可能会有多个名字
# 如免疫细胞的marker：CD45，其在矩阵中的名字为PTPRC
# 可根据GeneCards网站查询：https://www.genecards.org/

#### 主要原则：分级注释 ####

# ============================================================
# 加载R包
# ============================================================
library(Seurat)       # 单细胞分析核心包
library(data.table)   # 高效数据处理
library(stringr)      # 字符串处理
library(tibble)       # 数据框增强
library(ggplot2)      # 绑图
library(patchwork)    # 图形组合
library(dplyr)        # 数据处理

# 设置工作目录
setwd("文件目录")

# 读取已经经过降维的Seurat对象
# 包含PCA、UMAP、t-SNE降维结果和聚类信息
sc_data = readRDS("Seurat_DimensionalityReduction_harmony_40_0.5.rds")

# 查看各个cluster的细胞数
# 有助于判断哪些cluster是主要群体，哪些可能需要合并
table(sc_data@meta.data$seurat_clusters)

# ============================================================
# 第一级注释：大类注释
# ============================================================
# 目的：将所有cluster归类到大的细胞谱系
# 例如：免疫细胞、神经/胶质细胞、内皮细胞等
#
# 注释需要结合测序组织，本次示例的数据是脑组织

# 定义大类细胞的Marker基因列表
# 每个基因都是该细胞类型的经典标志物
major_markers <- list(
  # 1. 免疫细胞 (Immune) - 来源于血液或小胶质细胞
  Immune = c("PTPRC"), # CD45, 所有白细胞的通用标记

  # 2. 神经/胶质总谱系 (Neuro/Glial)
  Neural_Lineage = c("MAP2", "RBFOX3", "GFAP"),
  # MAP2: 微管相关蛋白2，神经元标志物
  # RBFOX3: 即NeuN，神经元核特异性蛋白
  # GFAP: 胶质纤维酸性蛋白，星形胶质细胞标志物

  # 3. 内皮/血管系统 (Endothelial/Vascular)
  Endothelial = c("PECAM1", "CLDN5", "VWF"),
  # PECAM1: 即CD31，内皮细胞标志物
  # CLDN5: 紧密连接蛋白5，血脑屏障成分
  # VWF: 血管性血友病因子，内皮细胞标志物

  # 4. 间质/成纤维细胞 (Stromal/Fibroblasts)
  # 通常来自脑膜或血管周细胞
  Stromal = c("COL1A1", "PDGFRB", "DCN"),
  # COL1A1: I型胶原蛋白
  # PDGFRB: 血小板源性生长因子受体β
  # DCN: 蛋白聚糖

  # 5. 上皮细胞 (Epithelial) - 脑中少见，可能是脉络丛上皮
  Epithelial = c("EPCAM", "KRT8", "KRT18"),
  # EPCAM: 上皮细胞粘附分子
  # KRT8/KRT18: 角蛋白，上皮细胞标志物

  # 6. 增殖细胞 (Proliferating) - 可能是神经前体或肿瘤
  Cycle = c("MKI67", "TOP2A")
  # MKI67: Ki-67蛋白，增殖细胞标志物
  # TOP2A: 拓扑异构酶2α，与DNA复制相关
)

# 展平列表并去重
# 将嵌套的列表转换为单一向量，去除重复基因
major_markers_flat <- unique(unlist(major_markers))

# 检查基因是否存在于数据中
# 只保留在表达矩阵中存在的基因，避免绘图报错
valid_major <- major_markers_flat[major_markers_flat %in% rownames(sc_data)]

# 绘制第一步气泡图（DotPlot）
# DotPlot：每个点的大小表示表达比例，颜色深浅表示平均表达量
# 这是最直观的Marker基因可视化方式
p_major <- DotPlot(sc_data, features = valid_major, group.by = "seurat_clusters") +
  RotatedAxis() +  # 旋转X轴标签，防止重叠
  # 自定义颜色梯度：白→黄→橙→深红
  scale_color_gradientn(colours = c("white", "#FFE4B5", "#FF4500", "#8B0000")) +
  labs(title = "Step 1: Broad Lineage Markers", y = "Clusters", x = "Markers")
print(p_major)

# 绘制第一步FeaturePlot（特征图）
# FeaturePlot：在UMAP/t-SNE图上显示基因表达的分布
# ncol = 3: 每行显示3个图
pp <- FeaturePlot(sc_data, features = valid_major, ncol = 3)
pp

#### 第一次注释(空白) ####
# 这是一个模板，用于填写注释结果
# 先保留原始cluster编号，方便对照
sc_data$celltype.1st <- recode(sc_data@meta.data$seurat_clusters,
                               "0" = "0",
                               "1" = "1",
                               "2" = "2",
                               "3" = "3",
                               "4" = "4",
                               "5" = "5",
                               "6" = "6",
                               "7" = "7",
                               "8" = "8",
                               "9" = "9",
                               "10" = "10",
                               "11" = "11",
                               "12" = "12",
                               "13" = "13",
                               "14" = "14",
                               "15" = "15",
                               "16" = "16",
                               "17" = "17",
                               "18" = "18",
                               "19" = "19",
                               "20" = "20",
                               "21" = "21",
                               "22" = "22",
                               "23" = "23",
                               "24" = "24",
                               "25" = "25",
                               "26" = "26",
                               "27" = "27",
)

#### 第一次注释(已完成) ####
# 根据DotPlot和FeaturePlot的结果，将cluster映射到大类细胞类型
# 观察Marker基因在哪些cluster中高表达，判断该cluster属于哪类细胞
sc_data$celltype.1st <- recode(sc_data@meta.data$seurat_clusters,
                               # Cluster 0, 1, 2: 尚未确定，暂时保留编号
                               "0" = "0",
                               "1" = "1",
                               "2" = "2",
                               # Cluster 3: PTPRC高表达 → 免疫细胞
                               "3" = "Immune",
                               # Cluster 4-12, 15-19, 22-23, 25: MAP2/RBFOX3/GFAP高表达 → 神经谱系
                               "4" = "Neural_Lineage",
                               "5" = "Neural_Lineage",
                               "6" = "Neural_Lineage",
                               "7" = "Neural_Lineage",
                               "8" = "Neural_Lineage",
                               "9" = "Neural_Lineage",
                               "10" = "Neural_Lineage",
                               "11" = "Neural_Lineage",
                               "12" = "Neural_Lineage",
                               # Cluster 13, 14, 26: PTPRC高表达 → 免疫细胞
                               "13" = "Immune",
                               "14" = "Immune",
                               "15" = "Neural_Lineage",
                               "16" = "Neural_Lineage",
                               "17" = "Neural_Lineage",
                               "18" = "Neural_Lineage",
                               "19" = "Neural_Lineage",
                               # Cluster 20: COL1A1/PDGFRB表达 → 间质细胞
                               "20" = "Stromal",
                               # Cluster 21: PECAM1/CLDN5高表达 → 内皮细胞
                               "21" = "Endothelial",
                               "22" = "Neural_Lineage",
                               "23" = "Neural_Lineage",
                               # Cluster 24, 27: 同时有免疫和神经Marker → 双阳性
                               "24" = "Immune/Neural_Lineage",
                               "25" = "Neural_Lineage",
                               "26" = "Immune",
                               "27" = "Immune/Neural_Lineage",
)

# 查看各个细胞类型的细胞数
table(sc_data@meta.data$celltype.1st)

# 可视化第一次注释的结果
# 对比原始聚类和注释后的结果
p = DimPlot(sc_data, reduction = "umap", label = T, group.by = "seurat_clusters")
p1 = DimPlot(sc_data, reduction = "umap", label = T, group.by = "celltype.1st")
p | p1

# ============================================================
# 第二级注释：亚群注释
# ============================================================
# 目的：在大类基础上进一步细分
# 例如：将Neural_Lineage细分为Excitatory、Inhibitory、Astrocytes等
# 需要更特异的Marker基因

# 定义亚群细胞的Marker基因列表
sub_markers <- list(
  # --- 胶质细胞 (Glial Cells) ---
  # 星形胶质细胞 (Astrocytes)
  # 特征：具有突起，支持神经元功能，维持血脑屏障
  Astrocytes = c("AQP4", "GFAP", "ALDH1L1", "SLC1A2"),
  # AQP4: 水通道蛋白4，星形胶质细胞特异性标志物
  # GFAP: 胶质纤维酸性蛋白
  # ALDH1L1: 醛脱氢酶1家族成员L1
  # SLC1A2: 谷氨酸转运体，星形胶质细胞高表达

  # 少突胶质细胞 (Oligodendrocytes) - 形成髓鞘
  # 特征：包裹神经元轴突，形成髓鞘，加速神经信号传导
  Oligodendrocytes = c("MOG", "MBP", "PLP1"),
  # MOG: 髓鞘少突胶质细胞糖蛋白
  # MBP: 髓鞘碱性蛋白，髓鞘主要成分
  # PLP1: 蛋白脂蛋白1，髓鞘成分

  # 少突胶质前体细胞 (OPCs)
  # 特征：具有分化为少突胶质细胞的能力，参与髓鞘再生
  OPC = c("PDGFRA", "CSPG4", "OLIG1"),
  # CSPG4: 即NG2，OPC标志物
  # OLIG1: 少突胶质细胞转录因子1

  # 小胶质细胞 (Microglia) - 脑内的免疫细胞
  # 特征：驻留在中枢神经系统的巨噬细胞，参与免疫监视和突触修剪
  Microglia = c("AIF1", "CX3CR1", "C1QA", "HEXB", "CSF1R"),
  # AIF1: 即Iba1，小胶质细胞/巨噬细胞标志物
  # CX3CR1: 趋化因子受体，小胶质细胞高表达
  # C1QA: 补体成分，参与突触修剪
  # CSF1R: 集落刺激因子1受体，小胶质细胞存活必需

  # --- 神经元 (Neurons) ---
  # 神经元通用标志物
  Pan_Neuronal = c("RBFOX3", "SYT1", "SNAP25"),
  # RBFOX3: 即NeuN，神经元核标志物
  # SYT1: 突触结合蛋白1，参与突触囊泡释放
  # SNAP25: 突触体相关蛋白25，突触前膜蛋白

  # 兴奋性神经元 (Excitatory / Glutamatergic)
  # 特征：释放谷氨酸，使突触后神经元兴奋
  Excitatory = c("SLC17A7", "CAMK2A", "SATB2"),
  # SLC17A7: 即VGLUT1，谷氨酸囊泡转运体，兴奋性神经元标志物
  # CAMK2A: 钙/钙调蛋白依赖性蛋白激酶IIα，兴奋性神经元富集
  # SATB2: 特异AT序列结合蛋白2，皮层兴奋性神经元标志物

  # 抑制性神经元 (Inhibitory / GABAergic)
  # 特征：释放GABA，使突触后神经元抑制
  Inhibitory = c("GAD1", "GAD2", "SLC32A1", "PVALB", "SST"),
  # GAD1/GAD2: 谷氨酸脱羧酶，合成GABA的关键酶
  # SLC32A1: 即VGAT，GABA囊泡转运体
  # PVALB: 小白蛋白，快速放电抑制性神经元标志物
  # SST: 生长抑素，特定抑制性神经元亚型标志物

  # --- 其他结构细胞 (Others) ---
  # 室管膜细胞 (Ependymal cells) - 位于脑室
  # 特征：覆盖脑室表面，产生和循环脑脊液
  Ependymal = c("FOXJ1", "DNAH5"),
  # FOXJ1: 叉头框蛋白J1，纤毛形成关键转录因子
  # DNAH5: 动力蛋白，纤毛结构成分

  # 血管周细胞 (Pericytes)
  # 特征：包裹毛细血管，维持血脑屏障完整性
  Pericytes = c("PDGFRB", "ACTA2", "RGS5")
  # PDGFRB: 血小板源性生长因子受体β
  # ACTA2: 平滑肌肌动蛋白α2
  # RGS5: G蛋白信号调节因子5，周细胞标志物
)

# 展平列表并去重
sub_markers_flat <- unique(unlist(sub_markers))
# 检查基因是否存在于数据中
valid_sub <- sub_markers_flat[sub_markers_flat %in% rownames(sc_data)]

# 绘制第二步气泡图
# 使用不同的颜色方案，区分于第一步
p_sub <- DotPlot(sc_data, features = valid_sub, group.by = "seurat_clusters") +
  RotatedAxis() +
  # 颜色梯度：白→浅紫→深蓝→靛蓝
  scale_color_gradientn(colours = c("white", "#E6E6FA", "#483D8B", "#191970")) +
  labs(title = "Step 2: Brain Specific Subtypes", y = "Clusters", x = "Markers") +
  theme(axis.text.x = element_text(size = 9)) # 字体稍微调小一点以免重叠
print(p_sub)

#### 第二次注释(已完成) ####
# 根据第二步的DotPlot结果，进一步细分细胞类型
# 注意：这里保留了一些混合标记的注释，需要后续处理
sc_data$celltype.2nd <- recode(sc_data@meta.data$seurat_clusters,
                               # Cluster 0, 1: MOG/MBP/PLP1高表达 → 少突胶质细胞
                               "0" = "Oligodendrocytes",
                               "1" = "Oligodendrocytes",
                               # Cluster 2: AQP4/GFAP高表达 → 星形胶质细胞
                               "2" = "Astrocytes",
                               # Cluster 3: AIF1/CX3CR1高表达 → 小胶质细胞
                               "3" = "Immune/Microglia",
                               # Cluster 4: 神经元标志物中等表达，暂未细分
                               "4" = "Neural_Lineage",
                               # Cluster 5, 8, 9, 11, 15, 18, 19, 22, 25: 兴奋性神经元标志物高表达
                               "5" = "Neural_Lineage/Excitatory",
                               # Cluster 6, 7, 10, 16, 23: 抑制性神经元标志物高表达
                               "6" = "Neural_Lineage/Inhibitory",
                               "7" = "Neural_Lineage/Inhibitory",
                               "8" = "Neural_Lineage/Excitatory",
                               "9" = "Neural_Lineage/Excitatory",
                               "10" = "Neural_Lineage/Inhibitory",
                               "11" = "Neural_Lineage/Excitatory",
                               # Cluster 12: GFAP高表达 → 星形胶质细胞
                               "12" = "Neural_Lineage/Astrocytes",
                               # Cluster 13: 小胶质细胞标志物高表达
                               "13" = "Immune/Microglia",
                               # Cluster 14: 免疫细胞但非小胶质细胞
                               "14" = "Immune",
                               "15" = "Neural_Lineage/Excitatory",
                               "16" = "Neural_Lineage/Inhibitory",
                               # Cluster 17: 少突胶质细胞标志物
                               "17" = "Neural_Lineage/Oligodendrocytes",
                               "18" = "Neural_Lineage/Excitatory",
                               "19" = "Neural_Lineage/Excitatory",
                               # Cluster 20: 周细胞标志物高表达
                               "20" = "Stromal/Pericytes",
                               # Cluster 21: 内皮细胞
                               "21" = "Endothelial",
                               "22" = "Neural_Lineage/Excitatory",
                               "23" = "Neural_Lineage/Inhibitory",
                               # Cluster 24: 同时有免疫、神经、胶质标志物 → 可能是双联体或混合群体
                               "24" = "Immune/Neural_Lineage/Astrocytes",
                               "25" = "Neural_Lineage/Excitatory",
                               # Cluster 26: 免疫+少突胶质+小胶质标志物
                               "26" = "Immune/Oligodendrocytes/Microglia",
                               # Cluster 27: 免疫+神经+小胶质标志物
                               "27" = "Immune/Neural_Lineage/Microglia",
)

#### 第二次注释(根据生物学知识简化) ####
# 将复杂的混合标记简化为单一细胞类型
# 基于生物学知识判断主要成分
sc_data$celltype.2nd <- recode(sc_data@meta.data$seurat_clusters,
                               "0" = "Oligodendrocytes",
                               "1" = "Oligodendrocytes",
                               "2" = "Astrocytes",
                               "3" = "Microglia",
                               # Cluster 4: 可能是未完全分化的神经前体
                               "4" = "Neural_Lineage",
                               "5" = "Excitatory",
                               "6" = "Inhibitory",
                               "7" = "Inhibitory",
                               "8" = "Excitatory",
                               "9" = "Excitatory",
                               "10" = "Inhibitory",
                               "11" = "Excitatory",
                               "12" = "Astrocytes",
                               "13" = "Microglia",
                               # Cluster 14: 其他免疫细胞（如T细胞、B细胞等）
                               "14" = "Immune",
                               "15" = "Excitatory",
                               "16" = "Inhibitory",
                               "17" = "Oligodendrocytes",
                               "18" = "Excitatory",
                               "19" = "Excitatory",
                               "20" = "Pericytes",
                               "21" = "Endothelial",
                               "22" = "Excitatory",
                               "23" = "Inhibitory",
                               # Cluster 24, 26, 27: 混合群体，可能需要进一步细分或排除
                               "24" = "Immune/Neural_Lineage/Astrocytes",
                               "25" = "Excitatory",
                               "26" = "Immune/Oligodendrocytes/Microglia",
                               "27" = "Immune/Neural_Lineage/Microglia",
)

# 查看各个细胞类型的细胞数
table(sc_data@meta.data$celltype.2nd)

# 可视化第二次注释的结果
# 对比三轮注释的演变
p2 = DimPlot(sc_data, reduction = "umap", label = T, group.by = "celltype.2nd")
p | p1 | p2
# p2

#### FindAllMarkers函数 ####
# Seurat包提供了两种主要的差异表达分析函数：
# FindMarkers()：用于两组细胞间的定向比较
# FindAllMarkers()：自动对所有聚类分组进行差异分析
# 运行时间和细胞数、cluster数呈正相关，整体而言时间较长

# 该的R包可加速wilcox方法，可选择下载
# devtools::install_github('immunogenomics/presto')

# 作用：寻找当前assay下各个identity的marker基因
DefaultAssay(sc_data)
# DefaultAssay(sc_data) = "SCT"
table(Idents(sc_data))
# Idents(sc_data) <- "seurat_clusters"

?FindAllMarkers

# FindAllMarkers(): 自动计算每个cluster的Marker基因
# 参数说明：
#   - only.pos = TRUE: 只保留上调基因（在该cluster中高表达的基因）
#   - min.pct = 0.25: 基因至少在25%的细胞中表达
#   - logfc.threshold = 0.25: LogFC阈值，筛选差异倍数大于该值的基因
#   - test.use = "wilcox": 使用Wilcoxon秩和检验
sc_data.markers <- FindAllMarkers(sc_data,
                                  only.pos = TRUE,
                                  min.pct = 0.25,
                                  logfc.threshold = 0.25,
                                  test.use = "wilcox"
)

# 保存Marker基因结果
write.csv(sc_data.markers, file = "Markers_logfc0.25.csv")

# 读取已经处理好的Marker文件
sc_data.markers <- read.csv("Markers_logfc0.25.csv", header = TRUE)
rownames(sc_data.markers) <- sc_data.markers[,1]
sc_data.markers = sc_data.markers[,-1]

# 按照log2FC筛选每个cluster的top基因
# top_n(): 每组取前n个（按指定列排序）
top10 <- sc_data.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)

# 展示top基因的热图
# DoHeatmap(): 绘制表达热图，直观显示各cluster的标志基因
DoHeatmap(sc_data, features = top10$gene) + NoLegend()

# 转换top基因的表达形式
# 将每个cluster的top基因合并为逗号分隔的字符串，方便查看
top10_formatted <- top10 %>%
  group_by(cluster) %>%
  summarise(gene_list = paste(gene, collapse = ",")) %>%
  ungroup()
write.csv(top10_formatted, file = "Markers_top.csv")

#### "邪修"技巧 ####
# 技巧1. 使用AI辅助注释，提示词参考：
# "我现在正在进行XX组织的单细胞分析，经过降维聚类共有XX簇，
#  以上每一行都是一个细胞簇的top基因，请你辅助我进行单细胞的细胞类型注释。
#  结果以表格的形式呈现，需要包含细胞簇序号、核心Marker基因、推测细胞类型、依据说明、置信度"

# 技巧2. 使用CellMarker网站辅助注释
# http://www.bio-bigdata.center/

#### 第三次注释(结合AI进行修改) ####
# 结合AI建议和生物学知识进行最终注释
# 注意：有些cluster可能无法明确归类，可以保留为"Unknown"或混合标记
sc_data$celltype.3rd <- recode(sc_data@meta.data$seurat_clusters,
                               "0" = "Oligodendrocytes",
                               "1" = "Oligodendrocytes",
                               "2" = "Astrocytes",
                               "3" = "Microglia",
                               "4" = "Neural_Lineage",
                               "5" = "Excitatory",
                               "6" = "Inhibitory",
                               "7" = "Inhibitory",
                               "8" = "Excitatory",
                               "9" = "Excitatory",
                               "10" = "Inhibitory",
                               "11" = "Excitatory",
                               "12" = "Astrocytes",
                               "13" = "Microglia",
                               "14" = "Immune",
                               "15" = "Excitatory",
                               "16" = "Inhibitory",
                               "17" = "Oligodendrocytes",
                               "18" = "Excitatory",
                               "19" = "Excitatory",
                               "20" = "Pericytes",
                               "21" = "Endothelial",
                               "22" = "Excitatory",
                               "23" = "Inhibitory",
                               "24" = "Immune/Neural_Lineage/Astrocytes",
                               "25" = "Excitatory",
                               "26" = "Immune/Oligodendrocytes/Microglia",
                               "27" = "Immune/Neural_Lineage/Microglia",
)

# 查看各个细胞类型的细胞数
table(sc_data@meta.data$celltype.3rd)

# 可视化三轮注释的对比结果
# 使用patchwork组合多个图
p3 = DimPlot(sc_data, reduction = "umap", label = T, group.by = "celltype.3rd")
(p | p1) / (p2 | p3)

# 保存结果
# 包含三轮注释的完整Seurat对象
saveRDS(sc_data, "Seurat_celltype.rds")


#### 写在后面 ####
# 依我愚见，除非你是在构建精细的细胞图谱（Cell Atlas），
# 否则在绝大多数机制研究或临床样本对比中，
# 并不需要强求将每一个Cluster、每一个细胞类型都注释得清清楚楚。
# 这往往会陷入"为了注释而注释"的陷阱，投入产出比极低，并且客观上，无法将所有细胞注释清楚。

# 更好的科研策略是：
# 1. 先快速完成大类注释，确保主要谱系（免疫、上皮、基质等）无误；
# 2. 锁定你感兴趣的、或者在生物学上有显著差异的目标大类；
# 3. 提取（Subset）出来，重新跑降维聚类。
# 在去除了其他细胞干扰的环境下，针对性地进行精细注释。
# 简而言之：抓大放小，聚焦核心。

# ============================================================
# 亚群提取
# ============================================================
# 从注释好的数据中提取特定细胞类型进行精细分析
# 这是一种"聚焦核心"的策略

# 参数设置
# 要使用的细胞类型列名
celltype_col <- "celltype.3rd"
# 要提取的细胞大类
target_celltype <- "Excitatory"

# 提取Seurat对象
# 使用逻辑索引筛选特定细胞类型
sc_data.sub <- sc_data[, sc_data@meta.data[[celltype_col]] %in% target_celltype]

# 保存结果
saveRDS(sc_data.sub, "Seurat_celltype_Excitatory.rds")

#### 快速演示亚型注释 ####
# 整体步骤：重新标准化-降维-Harmony后，再进行细胞类型注释
# 这是一个完整的亚群分析流程

# 加载R包
library(harmony)

# 标准化
# 对提取的亚群重新进行标准化处理
sc_data.sub = sc_data.sub %>%
  NormalizeData() %>%       # 标准化
  FindVariableFeatures() %>% # 寻找高变基因
  ScaleData()               # 缩放数据

# PCA
sc_data.sub <- RunPCA(sc_data.sub)
pcs = 1:30

# Harmony批次校正
# 对亚群数据进行批次效应校正
sc_data.sub <- RunHarmony(object = sc_data.sub,
                          group.by.vars = "orig.ident", # 指定批次变量
                          reduction = "pca",            # 基于PCA结果校正
                          dims = pcs,                   # 使用选定的PC数
                          assay.use = "RNA",            # 选择特定的assay，默认
                          plot_convergence = TRUE,      # 显示收敛曲线
                          max.iter = 20,                # 最大迭代次数
                          reduction.save = "harmony"    # 保存结果的名称为"harmony"
)

# UMAP和t-SNE
# 基于Harmony校正后的结果进行聚类和降维
# 注意：亚群分析时分辨率通常较低，避免过度细分
sc_data.sub <- FindNeighbors(sc_data.sub,
                             reduction = "harmony",
                             dims = pcs) %>%
               FindClusters(resolution = 0.1) %>%  # 较低的分辨率
               RunUMAP(reduction = "harmony",
                       dims = pcs) %>%
               RunTSNE(dims = pcs,
                       reduction = "harmony")

# 可视化结果
DimPlot(sc_data.sub, reduction = "umap", label = T)
DimPlot(sc_data.sub, reduction = "umap", label = F, group.by = "orig.ident")
DimPlot(sc_data.sub, reduction = "tsne", label = T)
DimPlot(sc_data.sub, reduction = "tsne", label = F, group.by = "orig.ident")

# 保存结果
# 包含亚群降维聚类结果的Seurat对象
saveRDS(sc_data.sub, "Seurat_celltype_Excitatory_harmony_30_0.1.rds")
