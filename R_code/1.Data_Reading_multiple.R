# ============================================================
# 1.Data_Reading_multiple.R - 读取多种格式的单细胞数据并创建Seurat对象
# ============================================================
# 功能：演示如何读取5种常见格式的单细胞RNA-seq数据
# 数据来源：NCBI GEO数据库（https://www.ncbi.nlm.nih.gov/geo/）
#
# 本脚本使用的数据集：
#   - GSE302285: 10X Genomics格式（matrix.mtx + genes.tsv + barcodes.tsv）
#   - GSE291575: H5格式
#   - GSE153935: TXT/CSV格式
#   - GSE165722: TSV格式
#   - RDS/RData: R语言原生格式
#
# 背景知识：
# Seurat 是单细胞RNA-seq分析的主流R包，由Satija实验室开发
# Seurat对象是分析的核心数据结构，包含：
#   - 原始/标准化的表达矩阵
#   - 细胞元数据（样本来源、细胞类型注释等）
#   - 降维结果（PCA、UMAP、t-SNE）
#   - 聚类结果

# ============================================================
# 加载必要的R包
# ============================================================
# Seurat: 单细胞分析核心包
library(Seurat)
# data.table: 高性能数据读取，fread()函数比read.csv快很多
library(data.table)
# stringr: 字符串处理，用于解析文件名
library(stringr)
# tibble: 现代数据框，column_to_rownames()用于列转行名
library(tibble)

# ============================================================
# 方式1：读取10X Genomics标准格式
# ============================================================
# 这是最常见的单细胞数据格式
# 10X Genomics平台产出的三个核心文件：
#   - barcodes.tsv: 细胞条形码（每个细胞的唯一ID）
#   - features.tsv (或 genes.tsv): 基因信息（Ensembl ID + 基因符号）
#   - matrix.mtx: 稀疏表达矩阵（节省存储空间）
#
# 数据来源示例：GSE302285

# 设置工作目录到存放10X数据的文件夹
# 用户需要修改为自己的实际路径
setwd("文件夹目录")

# list.files() 获取当前目录下的所有子文件夹/文件名
# 每个子文件夹代表一个样本
samples <- list.files()
samples

# 创建空列表，用于存储每个样本的Seurat对象
seurat_list <- list()

# 循环读取每个样本的数据
for (sample in samples) {

  # Read10X(): Seurat提供的10X数据读取函数
  # 自动读取 barcodes.tsv, features.tsv, matrix.mtx 三个文件
  # 返回一个稀疏矩阵（dgCMatrix格式），行是基因，列是细胞
  seurat_data <- Read10X(data.dir = sample)

  # CreateSeuratObject(): 创建Seurat对象
  # 参数说明：
  #   counts: 原始计数矩阵（未标准化）
  #   project: 项目名称，会记录在metadata的orig.ident列中
  #   min.features: 保留至少表达N个基因的细胞（过滤空液滴）
  #   min.cells: 保留至少在N个细胞中表达的基因（过滤低质量基因）
  seurat_obj <- CreateSeuratObject(
    counts = seurat_data,
    project = sample,
    min.features = 200,  # 细胞阈值：至少表达200个基因
    min.cells = 3        # 基因阈值：至少在3个细胞中表达
  )

  # 将创建的Seurat对象添加到列表中
  seurat_list[[sample]] <- seurat_obj
}

# merge(): 将多个Seurat对象合并为一个
# 参数说明：
#   x: 第一个Seurat对象
#   y: 要合并的其他Seurat对象列表
#   add.cell.ids: 为每个样本的细胞添加前缀，防止细胞条形码重复
#                 例如：Sample1_AAACCTG, Sample2_AAACCTG
seurat_combined <- merge(seurat_list[[1]],
                         y = seurat_list[-1],
                         add.cell.ids = samples)

# JoinLayers(): 融合数据层（Seurat v5的新特性）
# 在Seurat v5中，数据可能存储在多个layers中
# 此操作将所有layers合并为一个完整的矩阵
sc_data = JoinLayers(seurat_combined)

# saveRDS(): 将R对象保存为RDS文件
# RDS是R的序列化格式，保留对象的完整结构
saveRDS(sc_data, file = "Seurat_combined.rds")

# ============================================================
# 方式2：读取H5格式
# ============================================================
# HDF5 (.h5) 是一种高效的层次数据格式
# 10X Genomics也支持输出H5格式，通常一个文件包含所有信息
# 数据来源示例：GSE291575

setwd("文件夹目录")

# 使用正则表达式筛选.h5文件
# "\\.h5$" 表示以 .h5 结尾的文件
samples_h5 = list.files(pattern = "\\.h5$")
samples_h5

# lapply(): 对列表中每个元素应用函数，返回结果列表
# Read10X_h5(): Seurat提供的H5格式读取函数
sceList = lapply(samples_h5, function(x){
  # 读取H5文件
  a = Read10X_h5(x)
  # 从文件名中提取样本名（下划线前的部分）
  # str_split(): 按下划线分割字符串
  p = str_split(x, '_', simplify = T)[,1]
  # 创建Seurat对象
  sce <- CreateSeuratObject(a,
                            project = p,
                            min.features = 200,
                            min.cells = 3)
})

# substr(): 截取文件名的前10个字符作为GSM编号
# GEO数据库的样本编号格式通常是GSM开头的10位字符
folders = substr(samples_h5, 1, 10)
folders

# 合并多个Seurat对象
sce.big <- merge(sceList[[1]],
                 y = sceList[-1],
                 add.cell.ids = folders)

# 融合数据层
sc_data = JoinLayers(sce.big)

# 保存合并后的对象
saveRDS(sc_data, file = "Seurat_combined_h5.rds")

# ============================================================
# 方式3：读取TXT/CSV格式
# ============================================================
# 某些研究者会将表达矩阵保存为纯文本格式
# 这类格式通常没有固定规范，每个上传者的格式可能不同
# 数据来源示例：GSE153935

setwd("文件夹目录")

# fread(): data.table包提供的高性能读取函数
# 比read.csv()快10-100倍，且自动识别分隔符
# sep="\t" 指定制表符为分隔符
sc_data <- fread("GSE153935_TLDS_AllCells.txt", sep = "\t")

# 查看数据前5行5列，确认数据格式
sc_data[1:5, 1:5]

# 将第一列转换为行名（基因名）
# 原始数据中基因名通常是第一列而非行名
sc_data <- column_to_rownames(sc_data, "V1")

# 创建Seurat对象
# 这里的阈值设置可能与10X格式略有不同
sc_data <- CreateSeuratObject(sc_data, min.features = 300, min.cells = 3)

# 融合数据层
sc_data = JoinLayers(sc_data)

# 保存对象
saveRDS(sc_data, file = "Seurat_combined_txt.rds")

# ============================================================
# 方式4：读取TSV格式
# ============================================================
# TSV格式通常有两个文件：
#   - 细胞名文件（.txt）
#   - 表达矩阵文件（.tsv）
# 数据来源示例：GSE165722

setwd("文件夹目录")

# 分别获取细胞名文件和表达矩阵文件
cellname = list.files(pattern = '.txt')  # 细胞名文件
cellname
counts = list.files(pattern = '.tsv')    # 表达矩阵文件
counts

# 提取样本名称（前10个字符）
folders = substr(cellname, 1, 10)
folders

# 逐个读取样本数据
sceList = list()
for (i in 1:length(cellname)) {
  # 读取细胞名文件
  abc123 = as.data.frame(fread(cellname[i]))
  # 读取表达矩阵文件
  abc456 = as.data.frame(fread(counts[i]))

  # 将"gene"列转换为行名（基因名）
  abc456 <- column_to_rownames(abc456, "gene")

  # 设置矩阵的列名为细胞名
  colnames(abc456) = abc123[,1]

  # 创建Seurat对象
  sce <- CreateSeuratObject(abc456,
                            project = folders[i],
                            min.features = 300,
                            min.cells = 3)

  # 将对象添加到列表
  sceList[[i]] = sce
}

# 合并所有样本
sce.big <- merge(sceList[[1]],
                 y = sceList[-1],
                 add.cell.ids = folders)

# 融合数据层
sc_data = JoinLayers(sce.big)

# 保存对象
saveRDS(sc_data, file = "Seurat_combined_tsv.rds")

# ============================================================
# 方式5：读取RDS/RData格式
# ============================================================
# RDS和RData是R语言原生的数据序列化格式
# 这种格式通常是从其他分析流程中保存的中间结果

setwd("文件夹目录")

# load(): 读取.RData或.rda文件
# 注意：load()直接加载对象到环境中，对象名保持原样
load(file = "文件名")

# readRDS(): 读取.rds文件
# 注意：readRDS()需要赋值给变量
sc_data = readRDS("文件名")

# 保存对象
saveRDS(sc_data, file = "Seurat_combined_r.rds")

# ============================================================
# 总结：不同格式的适用场景
# ============================================================
# 10X格式: 最常见，10X Genomics平台标准输出
# H5格式: 单文件，便于传输和存储
# TXT/CSV: 非10X平台数据或已处理的数据
# TSV: 某些数据库的下载格式
# RDS/RData: 已处理过的Seurat对象或表达矩阵
