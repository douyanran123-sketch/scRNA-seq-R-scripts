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

#================================================================一般只用上面的做标准化
seu_obj <- SCTransform(seu_obj)




###############细胞周期##############

# 进行细胞周期评分
# 加载 Seurat 内置的人类细胞周期基因列表（s.genes: S期基因；g2m.genes: G2/M期基因）
s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes

# 根据每个细胞的表达谱，计算其处于 S 期和 G2/M 期的分数
seu_obj <- CellCycleScoring(seu_obj, 
                            s.features = s.genes, 
                            g2m.features = g2m.genes, 
                            set.ident = FALSE) # 不将周期阶段设为细胞标识

# 回归去除细胞周期效应（可选但推荐）如果某些CLUSTER只是因为细胞被分开，而影响注释，在考虑回归 也可以回归和不回归对比 再决定
# 使用 ScaleData 函数，从数据中回归掉 S.Score, G2M.Score 的影响
# 这可以防止细胞周期差异掩盖真实的生物学差异
seu_obj <- ScaleData(seu_obj, 
                     vars.to.regress = c("S.Score", "G2M.Score"))




#==================================降维=======================================
seu_obj <- RunPCA(seu_obj)

# 运行主成分分析（PCA）
# 使用之前通过 FindVariableFeatures 识别出的 2000 个高变基因进行计算
# npcs: 计算多少个主成分，通常计算40-50个，后续再决定使用多少
seu_obj <- RunPCA(seu_obj, 
                  features = VariableFeatures(object = seu_obj), 
                  npcs = 50, 
                  verbose = FALSE) # 不显示详细计算过程

# 可视化PCA结果
# 绘制PCA碎石图（ElbowPlot），用于决定使用多少PCs进行下游分析
# 该图显示每个主成分的标准差（或方差解释量），寻找“拐点”（elbow）
elbow_plot <- ElbowPlot(seu_obj, ndims = 50) # 查看前50个PCs
print(elbow_plot)




# 构建KNN/SNN图 (必须第一步)
seu_obj <- FindNeighbors(seu_obj, dims = 1:30)    # 使用选择的PCs 这个30就是前面碎石图的拐点 不是固定的 绘制关系网 无法可视化

# 运行UMAP进行可视化 
seu_obj <- RunUMAP(seu_obj, dims = 1:30, seed.use = 42)    # seed.use = 42 这个是为了保持做的图前后大小一致

# 运行t-SNE进行可视化
seu_obj <- RunTSNE(seu_obj, reduction = "pca", dims = 1:30, seed.use = 42)    #reduction = "pca"  ”“里也可以是UMPA 


#  进行细胞聚类 (聚类依据的是FindNeighbors的结果)
seu_obj <- FindClusters(seu_obj, resolution = 1.5) # 调整resolution 聚类分辨率参数

# 如果resolution拿不准可以跑多个参数 然后用clustertree对比
seu_obj <- FindClusters(
  seu_obj,
  resolution = c(0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.5)
)
library(clustree)

clustree(seu_obj, prefix = "RNA_snn_res.")



# 7. 查看结果
DimPlot(seu_obj, reduction = "umap", label = TRUE) # 查看UMAP聚类图
DimPlot(seu_obj, reduction = "tsne", label = TRUE) # 查看t-SNE聚类图




#=================================消除双细胞====================================

library(DoubletFinder)

# pK 超出这个范围 就算双细胞 界定范围 没有固定默认的值 根据实际数据计算 在表格里 要筛一下
# pN 创建多少双细胞 0.25（10000个细胞里有2500个双细胞）
# nexp 计算我预期这个数据中有多少真是的双细胞 相当于一个cutoff值 也没有默认值 需根据数据内容计算 根据代码会结算出nExp_poi

## pK 选择 ---------------------------------------------------------------------------------------
pK_list <- paramSweep(seu_obj, PCs = 1:10, sct = FALSE)
pk_sum <- summarizeSweep(pK_list, GT = FALSE)
pK_best <- find.pK(pk_sum)

## nexp 选择 -------------------------------------------------------------------------------------
homotypic.prop <- modelHomotypic(seu_obj@meta.data$seurat_clusters)           ## ex: annotations <- seu_obj@meta.data$ClusteringResults
nExp_poi <- round(0.075*nrow(seu_obj@meta.data))  ## Assuming 7.5% doublet formation rate - tailor for your dataset

## 双细胞的筛选 ----------------------------------------------------------------
seu_obj <- doubletFinder(seu_obj, PCs = 1:10, pN = 0.25, pK = 0.01, nExp = nExp_poi, reuse.pANN = NULL, sct = FALSE)

# 1. 查看最终的双细胞判定结果在metadata中的列名
names(seu_obj@meta.data)
# 假设最终的双细胞判定列是 'DF.classifications_0.25_0.09_70'
doublet_column <- "DF.classifications_0.25_0.01_979"
# 假设pANN分数列是 'pANN_0.25_0.09_913'
pann_column <- "pANN_0.25_0.01_979" 

# 2. 绘制UMAP图，按双细胞判定结果着色
# 这是最直观的看双细胞分布在哪些群落的方法
DimPlot(seu_obj,
        reduction = "tsne",
        group.by = doublet_column, # 按双细胞分类着色
        order = c("Doublet"), # 将Doublet点画在最上面，防止被遮盖
        cols = c("lightgrey", "red")) # 单细胞灰色，双细胞红色

# 3. 绘制pANN分数的分布图
# 可以看到每个细胞的“双细胞可能性”分数分布
FeaturePlot(seu_obj,
            reduction = "umap",
            features = pann_column,
            order = TRUE) 


# 双细胞的剔除
seu_obj <- subset(seu_obj, 
                        subset = DF.classifications_0.25_0.01_979 == "Singlet")


saveRDS(seu_obj, 'seu_obj.rds')

