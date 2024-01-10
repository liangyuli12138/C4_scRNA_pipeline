
# 2023-08-15
# pipeline to run scRNA-seq analysis by Seurat
# source  /jdfssz3/ST_STOMICS/P22H10200N0021/C-SCT20220107001-1/conda/bin/activate
# conda activate seurat430
library(Seurat)
library(ggplot2)
library(dplyr)
library(monocle3)
# library(singleR) #?


parser = argparse::ArgumentParser(description = 'Script for piepeline plot result ')
parser$add_argument('-s', '--samplename', dest = 'samplename', help = 'file sample name')
parser$add_argument('-d', '--datapath', dest = 'datapath', help = 'file fold of all sample data, include samplename')
# parser$add_argument('-n', '--number', dest = 'number',type="integer", default=200, help = 'QC by genes number,nFeatures')
# parser$add_argument('-p', '--pitsize', dest = 'pitsize',type="integer", default=8, help = 'bin100 set to,5 ,5/10 0.5, bin40 set to 0.1 ')
parser$add_argument('-o', '--outpath', dest = 'outpath', help = 'directory where to save the output files, all output files will be indexed by sample ID')

opts = parser$parse_args()


# pramas 
samplename = opts$samplename
datapath = paste0(opts$datapath,"/",samplename,"/04.Matrix/FilterMatrix/")
outpath = paste0(opts$outpath,"/",samplename)

# samplename = "5640-1-220730"
# datapath = paste0("/jdfssz1/ST_TSCBI/P22Z10200N0433/USER/liuchuanjun/Report/C_22_C","/",samplename,"/04.Matrix/FilterMatrix/")
# outpath = paste0("/jdfssz1/ST_TSCBI/P22Z10200N0433/USER/liuchuanjun/Report/C_22_C_result","/",samplename)

# use PNG as output result 
#==============================================================================================
# create result dir
# dir.create(paste0(datapath,"/","result"))
# respath = paste0(datapath,"/","result/")


# 0. Create Seurat object
tmpcount <- Read10X(data.dir=paste0(datapath),gene.column=1) # make sure input file gene.column
dat <- CreateSeuratObject(counts = tmpcount, project = samplename, min.cells = 3, min.features = 200) # default parma
dat[["percent.mt"]] <- PercentageFeatureSet(dat, pattern = "^MT-")




# 02.Normalize
#============================================================================================================================
dir.create(paste0(outpath,"/","02.Normalize"))
tmprespath = paste0(outpath,"/","02.Normalize","/")

# scatterplot
plot1 <- FeatureScatter(dat, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(dat, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
p <- plot1 + plot2
ggsave(file=paste0(tmprespath,"sample_",samplename,"_fig1_scatterplot.png"),plot=p,device="png",dpi=500,width = 20, height = 20)
ggsave(file=paste0(tmprespath,"sample_",samplename,"_fig1_scatterplot.pdf"),plot=p,device="pdf",dpi=500,width = 20, height = 20)
rm(list=c("plot1","plot2","p"))

# vlnplot
p <- VlnPlot(dat, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
ggsave(file=paste0(tmprespath,"sample_",samplename,"_fig1_vlnplot.png"),plot=p,device="png",dpi=500,width = 20, height = 20)
ggsave(file=paste0(tmprespath,"sample_",samplename,"_fig1_vlnplot.pdf"),plot=p,device="pdf",dpi=500,width = 20, height = 20)
rm("p")


# 03. HvgPCA
#============================================================================================================================
dir.create(paste0(outpath,"/","03.HvgPCA"))
tmprespath = paste0(outpath,"/","03.HvgPCA","/")

dat <- NormalizeData(dat)
dat <- FindVariableFeatures(dat, nfeatures = 2000)
all.genes <- rownames(dat)
dat <- ScaleData(dat, features = all.genes)
dat <- RunPCA(dat, features = VariableFeatures(object = dat)) # default is 50 PCs

# variable features plot
p2 <- LabelPoints(plot = VariableFeaturePlot(dat), points = head(VariableFeatures(dat), 10), repel = TRUE)
ggsave(filename=paste0(tmprespath,"sample_",samplename,"_fig3_var.png"),plot=p2,device="png",dpi=500,width = 20, height = 20)
ggsave(filename=paste0(tmprespath,"sample_",samplename,"_fig3_var.pdf"),plot=p2,device="pdf",dpi=500,width = 20, height = 20)


# elbowplot 
p3 <- ElbowPlot(dat)
ggsave(filename=paste0(tmprespath,"sample_",samplename,"_fig3_elbowplot.png"),plot=p3,device="png",dpi=500,width = 20, height = 20)
ggsave(filename=paste0(tmprespath,"sample_",samplename,"_fig3_elbowplot.pdf"),plot=p3,device="pdf",dpi=500,width = 20, height = 20)

p4 <- DimHeatmap(dat, dims = 1:20, cells = 500, balanced = TRUE)
ggsave(filename=paste0(tmprespath,"sample_",samplename,"_fig3_pca.png"),plot=p3,device="png",dpi=500,width = 20, height = 20)
ggsave(filename=paste0(tmprespath,"sample_",samplename,"_fig3_pca.pdf"),plot=p3,device="pdf",dpi=500,width = 20, height = 20)


# 04. Single sample analysis
#===========================================================================================================================
dir.create(paste0(outpath,"/","04.sSample"))
tmprespath = paste0(outpath,"/","04.sSample","/")

dat <- FindNeighbors(dat, dims = 1:10)
dat <- FindClusters(dat, resolution = 0.5)
dat <- RunUMAP(dat, dims = 1:10)

p4 <- DimPlot(dat, reduction = "umap")
ggsave(filename=paste0(tmprespath,"sample_",samplename,"_fig4_cluster.png"),plot=p4,device="png",dpi=500,width = 20, height = 20)
ggsave(filename=paste0(tmprespath,"sample_",samplename,"_fig4_cluster.pdf"),plot=p4,device="pdf",dpi=500,width = 20, height = 20)

# saveRDS
saveRDS(dat,file=paste0(tmprespath,"sample_",samplename,"_data.RDS"))

# find markers
dat.clusters <- FindAllMarkers(dat, only.pos = TRUE)
dat.clusters %>%
    group_by(cluster) %>%
    slice_max(n = 3, order_by = avg_log2FC) -> top


write.table(top,file=paste0(tmprespath,"sample_",samplename,"_top3_Markers.xls"),sep="\t",row.names=F,col.names=T,quote=F)
write.table(dat.clusters,file=paste0(tmprespath,"sample_",samplename,"_pos_Markers.xls"),sep="\t",row.names=F,col.names=T,quote=F)

p5 <- DoHeatmap(dat, features = top$gene) + NoLegend()
ggsave(filename=paste0(tmprespath,"sample_",samplename,"_heatmapClusters.png"),plot=p5,device="png",dpi=500,width = 20, height = 20)
ggsave(filename=paste0(tmprespath,"sample_",samplename,"_heatmapClusters.pdf"),plot=p5,device="pdf",dpi=500,width = 20, height = 20)


p6 <- DotPlot(dat, features = unique(top$gene)) + theme(axis.text.x = element_text(angle=90, hjust=1, vjust=.5))
ggsave(filename=paste0(tmprespath,"sample_",samplename,"_dotplotClusters.png"),plot=p6,device="png",dpi=500,width = 20, height = 20)
ggsave(filename=paste0(tmprespath,"sample_",samplename,"_dotplotClusters.pdf"),plot=p6,device="pdf",dpi=500,width = 20, height = 20)


p7 <- VlnPlot(dat, features = unique(top$gene),pt.size=0,stack=T) + theme(axis.text.x = element_text(angle=90, hjust=1, vjust=.5))
ggsave(filename=paste0(tmprespath,"sample_",samplename,"_vlnplotClusters.png"),plot=p7,device="png",dpi=500,width = 20, height = 20)
ggsave(filename=paste0(tmprespath,"sample_",samplename,"_vlnplotClusters.pdf"),plot=p7,device="pdf",dpi=500,width = 20, height = 20)




# 05. monocle analysis 
#===========================================================================================================================
## create object
dir.create(paste0(outpath,"/","05.monocle"))
tmprespath = paste0(outpath,"/","05.monocle","/")

data <- GetAssayData(dat, assay = 'RNA', slot = 'counts')
cell_metadata <- dat@meta.data
gene_annotation <- data.frame(gene_short_name = rownames(data))
rownames(gene_annotation) <- rownames(data)
cds <- new_cell_data_set(data,
                         cell_metadata = cell_metadata,
                         gene_metadata = gene_annotation)
#preprocess_cds函数相当于seurat中NormalizeData+ScaleData+RunPCA
cds <- preprocess_cds(cds, num_dim = 50)
#umap降维
cds <- reduce_dimension(cds, preprocess_method = "PCA")

## Monocle3聚类分区
cds <- cluster_cells(cds)

# trajectory
# find all possible partitions
all_partitions <- unique(cds@clusters$UMAP$partitions)
all_partitions <- all_partitions[all_partitions != "1"]
# set all partitions to 1
cds@clusters$UMAP$partitions[cds@clusters$UMAP$partitions %in% all_partitions] <- "1"
cds <- learn_graph(cds,use_partition = FALSE)
root_group = colnames(cds)[clusters(cds) == 1]
cds = order_cells(cds, root_cells = root_group)

saveRDS(cds,file=paste0(tmprespath,"sample_",samplename,"_monocle.RDS"))

p8 <- plot_cells(cds, color_cells_by = "pseudotime", label_cell_groups = FALSE, label_leaves = FALSE,  label_branch_points = FALSE)
ggsave(filename=paste0(tmprespath,"sample_",samplename,"_monocle.png"),plot=p8,device="png",dpi=500,width = 20, height = 20)
ggsave(filename=paste0(tmprespath,"sample_",samplename,"_monocle.pdf"),plot=p8,device="pdf",dpi=500,width = 20, height = 20)





