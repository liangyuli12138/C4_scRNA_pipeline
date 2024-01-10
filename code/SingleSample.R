

library(Seurat)
library(ggplot2)
library(dplyr)
library(monocle3)
# library(singleR) #?


parser = argparse::ArgumentParser(description = 'Script for piepeline plot result ')
parser$add_argument('-f', '--samplefile', dest = 'samplefile', help = 'tmp.sample.info file')
# parser$add_argument('-d', '--datapath', dest = 'datapath', help = 'file fold of all sample data, include samplename')
# parser$add_argument('-n', '--number', dest = 'number',type="integer", default=200, help = 'QC by genes number,nFeatures')
# parser$add_argument('-p', '--pitsize', dest = 'pitsize',type="integer", default=8, help = 'bin100 set to,5 ,5/10 0.5, bin40 set to 0.1 ')
# parser$add_argument('-o', '--outpath', dest = 'outpath', help = 'directory where to save the output files, all output files will be indexed by sample ID')

opts = parser$parse_args()


# pramas 
samplefile = read.table(paste0(opts$samplefile),header=T)
# datapath = paste0(opts$datapath,"/",samplename,"/04.Matrix/FilterMatrix/")
# outpath = paste0(opts$outpath,"/")

# samplefile = read.table("/share/home/bgi_lily/Documents/Report/Res/Res_A2/tmp.sample.info",header=T)
# datapath = paste0("/jdfssz1/ST_TSCBI/P22Z10200N0433/USER/liuchuanjun/Report/C_22_C","/",samplename,"/04.Matrix/FilterMatrix/")
outpath = paste0(unique(samplefile$Respath))

samplename <- as.character(unique(samplefile$Samplename)[1])


dat <- readRDS(paste0(outpath,"/","04.Decontamination","/","sample_",samplename,"_data.RDS"))

# 04. Single sample analysis
#===========================================================================================================================
dir.create(paste0(outpath,"/","04.sSample"))
tmprespath = paste0(outpath,"/","04.sSample","/")

dat <- FindNeighbors(dat, dims = 1:10)
dat <- FindClusters(dat, resolution = 0.5)
dat <- RunUMAP(dat, dims = 1:10)

p4 <- DimPlot(dat, reduction = "umap")
ggsave(filename=paste0(tmprespath,"sample_",samplename,"_fig4_cluster.png"),plot=p4,device="png",dpi=500,width = 8, height = 8)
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
ggsave(filename=paste0(tmprespath,"sample_",samplename,"_heatmapClusters.png"),plot=p5,device="png",dpi=500,width = 8, height = 8)
ggsave(filename=paste0(tmprespath,"sample_",samplename,"_heatmapClusters.pdf"),plot=p5,device="pdf",dpi=500,width = 20, height = 20)


p6 <- DotPlot(dat, features = unique(top$gene)) + theme(axis.text.x = element_text(angle=90, hjust=1, vjust=.5))
ggsave(filename=paste0(tmprespath,"sample_",samplename,"_dotplotClusters.png"),plot=p6,device="png",dpi=500,width = 8, height = 8)
ggsave(filename=paste0(tmprespath,"sample_",samplename,"_dotplotClusters.pdf"),plot=p6,device="pdf",dpi=500,width = 20, height = 20)


p7 <- VlnPlot(dat, features = unique(top$gene),pt.size=0,stack=T) + theme(axis.text.x = element_text(angle=90, hjust=1, vjust=.5))
ggsave(filename=paste0(tmprespath,"sample_",samplename,"_vlnplotClusters.png"),plot=p7,device="png",dpi=500,width = 8, height = 8)
ggsave(filename=paste0(tmprespath,"sample_",samplename,"_vlnplotClusters.pdf"),plot=p7,device="pdf",dpi=500,width = 20, height = 20)





