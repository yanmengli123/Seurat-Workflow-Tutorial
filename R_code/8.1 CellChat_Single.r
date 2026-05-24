# ============================================================
# 8.1 CellChat_Single.r - 细胞间通讯分析（单组）
# ============================================================
# 功能：使用CellChat分析单组样本的细胞间通讯网络
#
# CellChat是什么？
# - 一个推断和分析细胞间通讯的工具
# - 基于配体-受体相互作用数据库
# - 使用社会网络分析方法量化通讯模式
#
# 分析流程：
# 1. 创建CellChat对象
# 2. 设置配体-受体数据库（CellChatDB）
# 3. 计算通讯概率
# 4. 推断信号通路
# 5. 聚合通讯网络
# 6. 多层次可视化
# 7. 系统分析（信号模式、网络相似性）
#
# 前置条件：已完成细胞注释

# 如果您觉得这个分享对您有所帮助，欢迎关注
# Bilibili：Broca区想发言
# GitHub：A-Ben-Mao

# 写在前面
# CellChat官方网站：https://github.com/jinworks/CellChat

# 这一步需要用到：细胞的基因表达数据，以及细胞标签
# 因此，Seurat对象需要至少运行到完成细胞注释

# ============================================================
# 加载R包
# ============================================================
library(Seurat)       # 单细胞分析核心包
library(CellChat)     # 细胞间通讯分析包
library(patchwork)    # 图形组合

# 设置工作目录
setwd("文件目录")

# 读取已经经过细胞注释的Seurat对象
sc_data <- readRDS("Seurat_celltype.rds")

# 设置细胞类型信息
# 输入细胞注释列的列名，注意修改
Idents(sc_data) <- "celltype.3rd"

# 查看当前 Idents，以及有哪些细胞类型
head(Idents(sc_data))
table(Idents(sc_data))

# 查看数据规格
dim(sc_data)

# （可选）由于原始的数据较大，运算时间较长，可提取部分数据进行测试
# 设置随机数种子，确保结果可重复
set.seed(123)
library(dplyr)
meta <- sc_data@meta.data
meta$cell_id <- rownames(meta)
# 每种类型随机抽500个，不够的就全取
sampled_cells <- meta %>%
  group_by(celltype.3rd) %>%
  slice_sample(n = 500) %>%
  pull(cell_id)
# 生成子集
sc_data <- subset(sc_data, cells = sampled_cells)
dim(sc_data)
table(Idents(sc_data))

# （可选）若样本分组分析，则需每一组单独进行
# 定义疾病组的样本ID（使用正则表达式匹配）
disease_pattern <- "aaaaa|bbbbb|ccccc|ddddd"
# 新增 group 列，并判断组别
sc_data$group <- ifelse(grepl(disease_pattern, sc_data$orig.ident), "Disease", "Control")
# 设置为因子(Factor)类型数据，控制绘图顺序
sc_data$group <- factor(sc_data$group, levels = c("Control", "Disease"))
# 查看分组结果
print(table(sc_data$orig.ident, sc_data$group))
print(table(sc_data$group))
# 提取子集
sc_control <- subset(sc_data, group == "Control")
sc_disease <- subset(sc_data, group == "Disease")
# 保存子集
saveRDS(sc_control, file = "sc_control_seurat.rds")
saveRDS(sc_disease, file = "sc_disease_seurat.rds")
# 释放内存
rm(list = ls())
gc()
# 加载子集
sc_data <- readRDS("sc_control_seurat.rds")
# sc_data <- readRDS("sc_disease_seurat.rds")

#### 数据准备 ####
# 创建并切换到新工作目录
output_dir <- "CellChat"
if (!dir.exists(output_dir)) {
  dir.create(output_dir)
}
setwd(output_dir)  # 切换工作目录到目标文件夹

##### 提取 CellChat 所需的两个核心对象 #####
# 1. 提取表达矩阵
# sc_data[["RNA"]]$data: 标准化后的log表达矩阵
data.input <- sc_data[["RNA"]]$data

# 2. 提取细胞分组信息
# 使用Idents获取细胞类型标签
labels <- Idents(sc_data)
meta <- data.frame(labels = labels, row.names = names(labels))

##### 创建 CellChat 对象 #####
# createCellChat(): 创建CellChat对象
# 参数说明：
#   - object: Seurat对象
#   - group.by: 决定CellChat按什么细胞分组来推断通讯
#     使用 "ident" 表示使用Idents(sc_data)，即细胞类型
#   - assay: 使用哪个assay的数据
cellchat <- createCellChat(
  object   = sc_data,
  group.by = "ident",   # 使用 Idents(sc_data)，其实就是不同的细胞类型
  assay    = "RNA"      # 使用 RNA assay 的 log-normalized data
)

# （补充）降低内存压力
# 创建CellChat对象后，不再需要原始Seurat对象
rm(sc_data)
gc()

##### 设置配体-受体相互作用数据库 #####
# CellChatDB 是什么？
# - 一个"先验知识库"：人工整理、文献支持
# - 定义了：哪个 ligand，可以和哪个 receptor，以哪种方式进行细胞通讯
# - 包含4类信号：分泌信号、细胞外基质-受体、细胞间接触、非蛋白信号

# 选择对应的CellChatDB
# 根据物种选择：人类或小鼠
CellChatDB <- CellChatDB.human # 人类
# CellChatDB <- CellChatDB.mouse # 小鼠

# 了解数据库结构
showDatabaseCategory(CellChatDB)
dplyr::glimpse(CellChatDB$interaction)
# 包括"分泌信号"、"细胞外基质-受体"、"细胞间接触"和"非蛋白信号"

# 设定选用的库
# 下面是官方示例的代码，根据情况选择

# 选项1：只使用 Secreted Signaling（推荐）
# 分泌信号是最常见的细胞间通讯方式
CellChatDB.use <- subsetDB(
  CellChatDB,
  search = "Secreted Signaling",
  key = "annotation"
)

# 选项2：只使用来自V1的 Secreted Signaling
# CellChatDB.use <- subsetDB(
#   CellChatDB,
#   search = list(c("Secreted Signaling"),
#                 c("CellChatDB v1")),
#   key = c("annotation", "version"))

# 选项3：使用所有除开"非蛋白信号"的信号通路
# CellChatDB.use <- subsetDB(CellChatDB)

# 选项4：使用所有的信号通路
# 由于包含"非蛋白信号"，官方并不是很推荐
# CellChatDB.use <- CellChatDB

# 将数据库写入 CellChat 对象
cellchat@DB <- CellChatDB.use

##### 预处理表达数据 #####

# 根据电脑配置选择并行运算核心数，以加速运行
future::plan("multisession", workers = 6)

# 1. 剔除无关基因
# subsetData(): 只保留数据库中涉及的基因，减少计算量
cellchat <- subsetData(cellchat)

# 2. 鉴别过表达基因
# identifyOverExpressedGenes(): 计算每个细胞群中哪些基因是显著高表达的
# 与所有其他组相比，找出在特定细胞类型中高表达的基因
# 结果存储：cellchat@var.features
cellchat <- identifyOverExpressedGenes(cellchat)

# 3. 鉴别过表达相互作用
# identifyOverExpressedInteractions(): 基于过表达基因和选择的数据库，匹配 配体-受体对
# 【注意】这里可能会由于超过默认的内存分配（500MiB）而报错
# 【方案】将限制设置为更大内存
# 【说明】仅对当前的 R Session 有效，重启RStudio后需要重新运行这段代码
options(future.globals.maxSize = 5 * 1024 * 1024 * 1024)
cellchat <- identifyOverExpressedInteractions(cellchat)

# （补充）将基因表达数据投影到"蛋白质-蛋白质相互作用（PPI）网络"
# 如果你的数据测序深度很低，这个功能可以填补配体或受体亚基的"假零值"
# 默认不进行，若初次运行结果较少，或者没有满意的相互作用，可以补充运行
# cellchat <- smoothData(cellchat, PPI.human)

#### 推断细胞间通讯网络 ####
##### 计算通信概率并推断细胞通信网络 #####

# 1. 计算通讯概率（计算时间非常长）
# computeCommunProb(): 计算每个配体-受体对的通讯概率
# 默认方法为Trimean，基因在一个细胞群里的表达比例需要大于25%才会被纳入分析
# raw.use = TRUE: 使用原始数据（如果做了PPI投影，设为FALSE）
cellchat <- computeCommunProb(cellchat, raw.use = TRUE)

# 保存CellChat对象（中间结果，防止后续报错需要重跑）
saveRDS(cellchat, file = "cellchat_compute.rds")

# 加载已经计算的对象
# cellchat <- readRDS("cellchat_compute.rds")

# （拓展）使用 10% 截断均值，降低门槛
# 默认不进行，若初次运行结果较少，或者没有满意的相互作用，可以补充运行
# cellchat <- computeCommunProb(cellchat,
#                               type = "truncatedMean",
#                               trim = 0.1, # 可以尝试 0.1 或 0.05
#                               raw.use = TRUE)

# 2. 过滤低质量通讯，排除微小cluster的影响
# filterCommunication(): 过滤掉细胞数少于阈值的cluster的通讯
# min.cells = 10: 至少需要10个细胞的cluster才纳入分析
cellchat <- filterCommunication(cellchat, min.cells = 10)

##### 提取结果 #####
# 下列代码为一个函数的不同用法，旨在提取不同信息

# 1. 提取所有推断出的配体-受体（Ligand-Receptor）层面的通讯结果（默认用法）
df.net <- subsetCommunication(cellchat)

# 2. 仅提取通路相关信息，而不关注LR信息
df.netP <- subsetCommunication(cellchat, slot.name = "netP")

# 3. 提取指定细胞群的结果
levels(cellchat@idents) # 查看细胞群序号

# 使用序号指定
df.net <- subsetCommunication(
  cellchat,
  sources.use = c(1,2), # 从细胞群1、2发出
  targets.use = c(4,5)  # 由细胞群4、5接收
)

# 使用名称指定（更直观）
df.net <- subsetCommunication(
  cellchat,
  sources.use = c("Oligodendrocytes", "Astrocytes"),
  targets.use = c("Inhibitory", "Pericytes")
)

# 4. 提取指定信号通路的结果
df.net <- subsetCommunication(
  cellchat,
  signaling = c("WNT", "TGFb")
)

##### 推断信号通路水平的细胞间通讯 #####
# 由于一些不同的LR对可能都是同一条信号通路，比如CCL
# 因此这一步是将同一通路的所有LR对的概率进行"汇总"
# 计算该通路的整体通讯概率
cellchat <- computeCommunProbPathway(cellchat)

##### 聚合的细胞间通信网络 #####
# 由于原始结果的数量级较大，且复杂，不易解读
# 因此通过这一步将大量的信息聚合成两个指标：
# - 数量（count）：两个细胞群之间有多少对显著的配体-受体相互作用
# - 强度（weight）：两个细胞群之间通讯的总概率之和
cellchat <- aggregateNet(cellchat)

##### 细胞通讯初步可视化 #####

# 1. 总体概览
# 计算每个细胞群的大小（细胞数量），用于决定圈图上节点的粗细
groupSize <- as.numeric(table(cellchat@idents))

# 设置画布为 1行2列
par(mfrow = c(1,2), xpd=TRUE)

# 左图：展示交互数量 (Number of interactions)
# 圈图中，边的粗细表示两个细胞群之间有多少对显著的LR相互作用
netVisual_circle(cellchat@net$count,
                 vertex.weight = groupSize,  # 节点大小表示细胞数量
                 weight.scale = T,           # 边的粗细按权重缩放
                 label.edge= F,              # 不显示边标签
                 title.name = "Number of interactions")

# 右图：展示交互强度 (Interaction weights/strength)
# 圈图中，边的粗细表示通讯的总概率强度
netVisual_circle(cellchat@net$weight,
                 vertex.weight = groupSize,
                 weight.scale = T,
                 label.edge= F,
                 title.name = "Interaction weights/strength")

# 2. 拆分图
# 为每个细胞群单独绘制通讯圈图，便于查看特定细胞的通讯模式
mat <- cellchat@net$weight # 取出权重矩阵
# 设置画布布局（根据你的细胞群数量调整行列，这里是3行4列）
par(mfrow = c(3,4), xpd=TRUE)

for (i in 1:nrow(mat)) {
  # 创建一个只有当前细胞群作为发送者的矩阵
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]

  netVisual_circle(mat2,
                   vertex.weight = groupSize,
                   weight.scale = T,
                   edge.weight.max = max(mat), # 统一最大边权重，便于比较
                   title.name = rownames(mat)[i])
}

#### 细胞间通讯网络的可视化 ####
##### 信号通路层面的可视化 #####
# 选择要展示的通路
pathways.show <- c("TGFb")

# 层次图 (Hierarchy Plot)
# 将信号发送者放在右侧，接收者放在左侧
# vertex.receiver = seq(1,4) 意味着第 1,2,3,4 号细胞群作为"主要接收者"显示在左侧
vertex.receiver = seq(1,4)
netVisual_aggregate(cellchat, signaling = pathways.show, vertex.receiver = vertex.receiver)

# 圈图 (Circle Plot)
# 所有细胞群在一个圆环上，边表示信号流向
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "circle")

# 和弦图 (Chord Diagram)
# 类似圈图，但使用弧线连接，更美观
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "chord")

# 热图 (Heatmap)
# 行 = 信号发送者，列 = 信号接收者
# 颜色深浅表示通讯强度
netVisual_heatmap(cellchat, signaling = pathways.show, color.heatmap = "Reds")

# （补充）分组和弦图 (netVisual_chord_cell)
# 如果你的细胞群分得很细（比如 Fibroblast_1, Fibroblast_2...），图会很乱
# 则可以将它们归类为大类（如 FIB, DC, TC）再画图
# 这里的数字"4"代表的是在 cellchat 对象的聚类顺序中，连续出现了多少个属于该大类的亚群
# levels(cellchat@idents)
group.cellType <- c(rep("FIB", 4), rep("DC", 4), rep("TC", 4))
names(group.cellType) <- levels(cellchat@idents)
netVisual_chord_cell(cellchat, signaling = pathways.show, group = group.cellType, title.name = paste0(pathways.show, " signaling network"))

##### 单个配体-受体对的可视化 #####

# 贡献度柱状图
# 显示该通路下各个LR对的贡献比例
netAnalysis_contribution(cellchat, signaling = pathways.show)

# 提取并绘制单个 L-R 对
# 1. 提取该通路下所有显著的 L-R 对
pairLR.CXCL <- extractEnrichedLR(cellchat, signaling = pathways.show, geneLR.return = FALSE)

# 2. 选取第一对
LR.show <- pairLR.CXCL[1,]

# 3. 针对这一对画图
# 层次图
netVisual_individual(cellchat, signaling = pathways.show, pairLR.use = LR.show, vertex.receiver = vertex.receiver)
# 圈图
netVisual_individual(cellchat, signaling = pathways.show, pairLR.use = LR.show, layout = "circle")

##### 自动循环绘图 #####
# 在初次分析时，若是手动逐个绘制太过耗费时间
# 因此采用循环代码自动逐个绘制

# 1. 获取所有显著通路的名称
pathways.show.all <- cellchat@netP$pathways

# 2. 设置接收者索引（为了层次图）
vertex.receiver = seq(1,4)

# 3. 循环遍历每一个通路
for (i in 1:length(pathways.show.all)) {

  # A. 画网络图（这里使用了通用函数 netVisual，它会根据 layout 自动调用底层函数）
  # 注意：这里只画了层次图，你可以加代码画圈图
  netVisual(cellchat, signaling = pathways.show.all[i], vertex.receiver = vertex.receiver, layout = "hierarchy")

  # B. 计算 L-R 贡献度并保存 PDF
  gg <- netAnalysis_contribution(cellchat, signaling = pathways.show.all[i])
  ggsave(filename=paste0(pathways.show.all[i], "_L-R_contribution.pdf"), plot=gg, width = 3, height = 2, units = 'in', dpi = 300)
}

#### 个性化的多配体-受体对或信号通路层面可视化 ####
##### 气泡图 #####
# 气泡图：点的大小表示通讯概率，颜色表示显著性

# 1. 指定细胞群之间的所有通讯
# sources.use: 信号发送者（序号）
# targets.use: 信号接收者（序号范围）
netVisual_bubble(cellchat,
                 sources.use = 4,
                 targets.use = c(5:11),
                 remove.isolate = FALSE)

# 2. 特定细胞群之间的指定信号通路
netVisual_bubble(cellchat,
                 sources.use = 4,
                 targets.use = c(5:11),
                 signaling = c("TGFb","WNT"),
                 remove.isolate = FALSE)

# 3. 特定细胞群之间的指定LR对
# 提取感兴趣的LR对
pairLR.use <- extractEnrichedLR(cellchat,
                                signaling = c("TGFb","WNT"))
# 图片绘制
netVisual_bubble(cellchat,
                 sources.use = c(3,4),
                 targets.use = c(5:8),
                 pairLR.use = pairLR.use,
                 remove.isolate = TRUE)

##### 和弦图 #####

# 1. 查看特定发送者 (Sender View)
# sources.use: 指定发送者
netVisual_chord_gene(cellchat,
                     sources.use = 4,
                     targets.use = c(5:11),
                     lab.cex = 0.5,
                     legend.pos.y = 30)

# 2. 查看特定接收者 (Receiver View)
# targets.use: 指定接收者
netVisual_chord_gene(cellchat,
                     sources.use = c(1,2,3,4),
                     targets.use = 8,
                     legend.pos.x = 15)

# 3. 查看通路层面的流向
netVisual_chord_gene(cellchat,
                     sources.use = c(1,2,3,4),
                     targets.use = c(5:11),
                     signaling = c("TGFb","WNT"), # 指定通路
                     legend.pos.x = 8)

netVisual_chord_gene(cellchat,
                     sources.use = c(1,2,3,4),
                     targets.use = c(5:11),
                     slot.name = "netP",  # 全部通路
                     legend.pos.x = 10)

##### 基因表达分布图（小提琴/点图） #####
# 绘制与特定信号通路相关的配体和受体的基因表达分布
# enriched.only = TRUE: 只画那些被 CellChat 识别为有显著通讯作用的配体和受体
plotGeneExpression(cellchat,
                   signaling = "TGFb",
                   enriched.only = TRUE,
                   type = "violin") # 可切换为dot、bar

#### 细胞间通讯网络的系统分析 ####
##### 识别细胞的信号角色 #####
# 分析每个细胞群在通讯网络中的角色：
# - 发送者（Sender）：发送信号
# - 接收者（Receiver）：接收信号
# - 调节者（Mediator）：中转信号
# - 影响者（Influencer）：影响网络结构

# 1. 热图
# 计算网络中心性指标
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
# 绘制网络角色图
netAnalysis_signalingRole_network(cellchat,
                                  signaling = pathways.show,
                                  width = 8,
                                  height = 2.5,
                                  font.size = 10)

# 2. 散点图
# X轴：发送信号强度，Y轴：接收信号强度
# 点的大小表示参与的通讯数量
gg1 <- netAnalysis_signalingRole_scatter(cellchat)
gg2 <- netAnalysis_signalingRole_scatter(cellchat, signaling = c("TGFb", "WNT"))
gg1 + gg2

# 3. 信号贡献度热图
# Outgoing: 哪些细胞群是主要的信号发送者
# Incoming: 哪些细胞群是主要的信号接收者
ht1 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing")
ht2 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming")
ht1 + ht2

##### 识别并可视化分泌细胞的外向通讯模式 #####
# 使用NMF（非负矩阵分解）识别通讯模式
# 将多个信号通路归纳为少数几个"通讯模式"

# 加载R包
library(NMF)
library(ggalluvial)

# 确定模式数量
# selectK(): 帮助确定最优的模式数量
# 观察Cophenetic和Silhouette指标，选择指标开始下降前的点
selectK(cellchat, pattern = "outgoing")

# 寻找 Cophenetic 和 Silhouette 指标突然下降的前一个点
nPatterns = 3
# identifyCommunicationPatterns(): 识别通讯模式
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing", k = nPatterns)

# 桑基图与点图可视化
# 桑基图：显示哪些信号通路归属于哪个通讯模式
netAnalysis_river(cellchat, pattern = "outgoing")
# 点图：显示每个细胞群在各通讯模式中的参与程度
netAnalysis_dot(cellchat, pattern = "outgoing")

##### 识别并可视化分泌细胞的传入通讯模式 #####
# 与外向模式类似，但分析接收信号的模式

# 确定模式数量
selectK(cellchat, pattern = "incoming")

# 寻找参数
nPatterns = 5
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "incoming", k = nPatterns)

# 桑基图与点图可视化
netAnalysis_river(cellchat, pattern = "incoming")
netAnalysis_dot(cellchat, pattern = "incoming")

##### 信号网络的流形与分类学习 #####
# 回答问题：哪些信号通路在功能上或结构上是相似的
# 使用UMAP降维和聚类分析

# 下载必要的Python umap-learn包
# 安装并加载 reticulate 包
# install.packages("reticulate")
library(reticulate)
py_install("umap-learn", pip = TRUE)

# 1. 功能相似性
# 基于通讯模式（哪些细胞群发送/接收信号）计算相似性
cellchat <- computeNetSimilarity(cellchat, type = "functional")
cellchat <- netEmbedding(cellchat, type = "functional") # UMAP降维
cellchat <- netClustering(cellchat, type = "functional") # 聚类
netVisual_embedding(cellchat, type = "functional") # 画图

# 2. 结构相似性
# 基于网络拓扑结构（哪些LR对参与）计算相似性
cellchat <- computeNetSimilarity(cellchat, type = "structural")
cellchat <- netEmbedding(cellchat, type = "structural")
cellchat <- netClustering(cellchat, type = "structural")
netVisual_embedding(cellchat, type = "structural", label.size = 3.5)

#### 保存CellChat对象 ####
# 保存完整的CellChat对象，用于后续的组间比较
saveRDS(cellchat, file = "cellchat_single.rds")
