
### Monocle analysis ###
#========================================================================================================
library(Seurat)
library(monocle3)
library(SeuratWrappers)
library(ggplot2)

# /share/appspace_data/shared_groups/BGI/01.Softwares/03.Soft_ALL/R-4.2.0/bin/Rscript /share/appspace_data/shared_groups/BGI/USERS/bgi_lily/Report/V3/code/Monocle.R \
# -f /share/appspace_data/shared_groups/BGI/USERS/bgi_lily/Report/Res/A1/tmp.sample.info
#============================================================================================================
parser = argparse::ArgumentParser(description = 'Script for piepeline plot result ')
parser$add_argument('-f', '--samplefile', dest = 'samplefile', help = 'tmp.sample.info file')
# parser$add_argument('-d', '--datapath', dest = 'datapath', help = 'file fold of all sample data, include samplename')
# parser$add_argument('-c', '--foldchange', dest = 'foldchange',type="integer", default=0.25, help = 'Log2 Fold change threshold')
# parser$add_argument('-p', '--pvalue', dest = 'pthreshold',type="integer", default=0.05, help = 'Adjust Pvalue threshold ')
# parser$add_argument('-o', '--outpath', dest = 'outpath', help = 'directory where to save the output files, all output files will be indexed by sample ID')

opts = parser$parse_args()

## pramas 
# read tmp.sample.info file 
# samplefile = read.table(paste0("/share/appspace_data/shared_groups/BGI/USERS/bgi_lily/test/A1/tmp.sample.info"),header=T)
samplefile = read.table(paste0(opts$samplefile),header=T)
outpath = paste0(unique(samplefile$Respath)) #this also the data path
samplename = unique(samplefile$Samplename)[1] # also should only have one 



# Pseucotime 
#===========================================================================================================================
# create object
dir.create(paste0(outpath,"/","07.Monocle"))
tmprespath = paste0(outpath,"/","07.Monocle","/")

dat <- readRDS(paste0(outpath,"/","04.sSample","/","sample_",samplename,"_data.RDS")) # load data
degdata <- read.table(paste0(outpath,"/","04.sSample","/","sample_",samplename,"_pos_Markers.xls"),sep="\t",header=T) #deg data for plot in pesuotime 

cds.dat <- as.cell_data_set(dat)
cds.dat <- cluster_cells(cds.dat, resolution=1e-3)


cds <- learn_graph(cds.dat, use_partition = TRUE, verbose = FALSE)
cds <- order_cells(cds, root_cells = colnames(cds[,clusters(cds) == 1]))



p1 <- plot_cells(cds,
           color_cells_by = "cluster",
           label_groups_by_cluster=FALSE,
           label_leaves=FALSE,
           label_branch_points=FALSE)



p2 <- plot_cells(cds,
           color_cells_by = "pseudotime",
           group_cells_by = "cluster",
           label_cell_groups = FALSE,
           label_groups_by_cluster=FALSE,
           label_leaves=FALSE,
           label_branch_points=FALSE,
           label_roots = FALSE,
           trajectory_graph_color = "grey60")


ggsave(filename=paste0(tmprespath,"sample_",samplename,"_track.png"),plot=p1,device="png",dpi=500,width = 8, height = 8)
ggsave(filename=paste0(tmprespath,"sample_",samplename,"_track.pdf"),plot=p1,device="pdf",dpi=500,width = 20, height = 20)

ggsave(filename=paste0(tmprespath,"sample_",samplename,"_pseudotime.png"),plot=p2,device="png",dpi=500,width = 8, height = 8)
ggsave(filename=paste0(tmprespath,"sample_",samplename,"_pseudotime.pdf"),plot=p2,device="pdf",dpi=500,width = 20, height = 20)

# DEG 
# DEG from 04.sSample

clusterlist <- unique(degdata$cluster)
sapply(clusterlist,function(x){
	tmpdeg <- head(degdata[which(degdata$cluster==x),"gene"],3)
	p3 <- plot_genes_in_pseudotime(cds[rownames(cds)%in% tmpdeg,],min_expr=0,label_by_short_name=F)

	ggsave(filename=paste0(tmprespath,"/",samplename,"_Cluster_",x,"_monocle.png"),plot=p3,device="png",dpi=500,width = 8, height = 8)
	ggsave(filename=paste0(tmprespath,"/",samplename,"_Cluster_",x,"_monocle.pdf"),plot=p3,device="pdf",dpi=500,width = 8, height = 8)

})


saveRDS(cds,file=paste0(tmprespath,"sample_",samplename,"_monocle.RDS"))







































