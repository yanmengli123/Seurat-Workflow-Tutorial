# ============================================================
# 0.Sort_10X.R - 整理10X Genomics原始数据文件
# ============================================================
# 功能：将10X Genomics测序平台产出的原始文件按样本分类整理
# 背景：10X Genomics单细胞测序数据通常包含三种核心文件：
#   - barcodes.tsv.gz: 细胞条形码（每个细胞的唯一标识）
#   - features.tsv.gz: 基因特征信息（基因ID和基因名）
#   - matrix.mtx.gz: 稀疏表达矩阵（基因×细胞）
# 这些文件通常混在一个文件夹中，本脚本将它们按样本名自动分组

# 设置原始文件所在的目录路径
# 用户需要将此路径修改为自己的实际数据路径
raw_dir <- "文件夹目录"

# list.files() 列出指定目录下的所有文件
# full.names = FALSE 表示只返回文件名，不返回完整路径
files <- list.files(raw_dir, full.names = FALSE)

# 遍历所有文件，按文件名模式进行分类整理
for (file in files) {

  # grepl() 函数使用正则表达式匹配文件名
  # "\\.gz$" 表示以 .gz 结尾的文件
  # 如果不是 .gz 文件，则跳过本次循环
  if (!grepl("\\.gz$", file)) next

  # 构建文件的完整路径，用于后续复制操作
  file_path <- file.path(raw_dir, file)

  # 根据文件名后缀判断文件类型
  # 10X Genomics 的三种标准文件命名规则
  if (grepl("barcodes.tsv.gz$", file)) {
    file_type <- "barcodes.tsv.gz"  # 细胞条形码文件
  } else if (grepl("features.tsv.gz$", file)) {
    file_type <- "features.tsv.gz"  # 基因特征文件
  } else if (grepl("matrix.mtx.gz$", file)) {
    file_type <- "matrix.mtx.gz"   # 表达矩阵文件
  } else {
    next  # 如果不是这三种文件，跳过
  }

  # 提取样本名称
  # 原始文件名格式通常为：样本名_barcodes.tsv.gz
  # sub() 函数使用正则表达式移除文件名中的后缀部分，保留样本名
  sample_name <- sub("_(barcodes.tsv.gz|features.tsv.gz|matrix.mtx.gz)$", "", file)

  # 获取原始目录的父目录，在其中创建样本文件夹
  parent_dir <- dirname(raw_dir)

  # 构建样本文件夹的完整路径
  sample_folder <- file.path(parent_dir, sample_name)

  # 如果样本文件夹不存在，则创建该文件夹
  if (!dir.exists(sample_folder)) {
    dir.create(sample_folder)
  }

  # 构建目标文件路径
  # 将文件复制到样本文件夹中，并统一重命名为标准文件名
  dest_path <- file.path(sample_folder, file_type)

  # 复制文件到目标位置
  # overwrite = TRUE 表示如果目标文件已存在则覆盖
  # 原始文件保持不变（不会被删除）
  file.copy(file_path, dest_path, overwrite = TRUE)

  # 输出处理进度信息
  cat("Copied:", file, "→", dest_path, "\n")
}

# 完成提示
cat("文件整理完成！（原文件已保留）\n")

# ============================================================
# 整理后的文件夹结构示例：
# ├── Sample1/
# │   ├── barcodes.tsv.gz
# │   ├── features.tsv.gz
# │   └── matrix.mtx.gz
# ├── Sample2/
# │   ├── barcodes.tsv.gz
# │   ├── features.tsv.gz
# │   └── matrix.mtx.gz
# ============================================================
