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
