# scRNA-seq-R-scripts
install.packages("Seurat")

library(Seurat)

# ===========================10x Genomics====================================
#设置工作路径
dir <- "C:/Users/jennifer/Downloads/单细胞转录组教学/data/10x/GSE113854_RAW/GSE113854_RAW"

# 读取10x数据
data <- Read10X(data.dir = dir)

# 创建seurat objcet
seu_obj <- CreateSeuratObject(counts = data,#数据内内容
                              project = 'GSM3121363',#样本名称
                              min.features = 200, # 保留至少有200个基因表达的细胞
                              min.cells = 3) #保留至少在三个细胞中表达的基因

###读入多个单细胞数据###
# 设置工作路径
setwd("/Users/apple/Desktop/data_file/数据和代码/数据/10x/GSE136001/GSE136001")
# 读取所有单细胞文件
sample_dirs <- list.dirs(full.names = TRUE, recursive = FALSE)
sample_names <- basename(sample_dirs)  #获得样本名称

# 创建每个单细胞数据的seurat objcet，并形成list
seurat_list <- lapply(1 : length(sample_names), function(i) {
  # Read 10X data
  data <- Read10X(data.dir = sample_dirs[i])
  
  # Create Seurat object
  seurat_obj <- CreateSeuratObject(
    counts = data,
    project = sample_names[i],
    min.cells = 3,    # Keep genes detected in ≥200 cells
    min.features = 200 # Keep cells with ≥3 genes
  )
  
  return(seurat_obj)
})

# 整合所有seurat objcet
seu_obj <- merge(
  x = seurat_list[[1]], 
  y = seurat_list[-1],
  add.cell.ids = sample_names 
)


saveRDS(seu_obj, 'GSE237425.rds')

#==========================加载需要的R包==========================
library(Seurat)
# 加载 dplyr 包，用于数据操作和管道函数 (%>%)
library(dplyr)
# 加载 ggplot2 包，用于绘制高质量的图形
library(ggplot2)


#=============================读入数据=============================
setwd("/Users/apple/Desktop/GSE237425_RAW")
seu_obj <- readRDS('GSE237425.rds')

# 合并数据中的不同layers
seu_obj <- JoinLayers(seu_obj)

#==============================数据的基础质控===============================
# 使用 PercentageFeatureSet 函数计算线粒体基因的百分比
# ‘^MT-’ 是一个正则表达式，匹配所有以 “MT-” 开头的基因名称（人类线粒体基因的命名 convention）
seu_obj[["percent.mt"]] <- PercentageFeatureSet(seu_obj, pattern = "^MT-") # mt-小鼠

# 可视化质控指标，快速查看数据分布并决定过滤阈值
# 绘制 Violin plot，展示 nFeature_RNA, nCount_RNA, percent.mt 的分布
VlnPlot(seu_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0.1)#黑点 设置为0时无黑点

# 散点图绘制
FeatureScatter(seu_obj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
# 散点图绘制
FeatureScatter(seu_obj, feature1 = "nCount_RNA", feature2 = "percent.mt")



# 使用 subset 函数根据设定的阈值过滤细胞
seu_obj <- subset(seu_obj,
                  subset = nFeature_RNA > 200 & 
                    nFeature_RNA < 7000 & 
                    percent.mt < 15 &  # 5/ 10
                    nCount_RNA < 50000)

# 检查   
VlnPlot(seu_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0.1)


# =============================数据标准化========================
# 对过滤后的数据进行标准化，以消除测序深度的影响
# 该方法对每个细胞的总表达量进行标准化，乘以一个缩放因子（默认为10000），然后进行对数转换
seu_obj <- NormalizeData(seu_obj)

# 识别在细胞间表达量变异最大的特征子集（基因），用于下游分析如降维
seu_obj <- FindVariableFeatures(seu_obj, selection.method = "vst", nfeatures = 2000)

# 对所有基因进行缩放，使每个基因在所有细胞中的均值为0，方差为1
# 这一步是为PCA等线性降维做准备，确保高表达基因不会主导分析
seu_obj <- ScaleData(seu_obj)

