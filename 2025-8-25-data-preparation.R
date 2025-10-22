library(SCP)
library(Seurat)
library(harmony)
load(file = 'sce-BLCA.RData')
table(sce$orig.ident)
DotPlot(sce,features = 'TPSAB1')
load(file = 'sce-LGG.RData')
table(sce$orig.ident)
load(file = 'sce-SKMC.RData')
load(file = 'sce-LIHC-new.RData')
table(sce$orig.ident)
library(Seurat)
DotPlot(sce,features = 'TPSAB1')

data<-read.csv(file = 'D:/E-Project/pan-cancer/GSE281740_sclc_cellranger.csv/GSE281740_sclc_cellranger.csv',header = T,row.names = 1)
#colnames(data)<-data[,1]
sce<-CreateSeuratObject(counts = data)
save(sce,file = 'sce_GSE281740_sclc.RData')

library(stringr)
sce$orig.ident<-rownames(sce@meta.data)
sce$orig.ident<-substr(sce$orig.ident,20,30)
table(sce$orig.ident)

data<-read.table(file = 'GSE207422_NSCLC_scRNAseq_UMI_matrix.txt/all_count_clean_new.txt',header=T,row.names=1)
sce<-CreateSeuratObject(data,min.cells = 3,min.features = 200)
save(sce,file = 'sce-_GSE207422_NSCLC.RData')

library(Seurat)
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/GSE277524_RAW/P1R1')
sce1<-CreateSeuratObject(counts = data,min.cells = 3,
                        min.features = 200,project = 'P1R1')

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/GSE277524_RAW/P1R2')
sce2<-CreateSeuratObject(counts = data,min.cells = 3,
                        min.features = 200,project = 'P1R2')

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/GSE277524_RAW/P2R1/')
sce3<-CreateSeuratObject(counts = data,min.cells = 3,
                         min.features = 200,project = 'P2R1')

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/GSE277524_RAW/P2R2/')
sce4<-CreateSeuratObject(counts = data,min.cells = 3,
                         min.features = 200,project = 'P2R2')

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/GSE277524_RAW/P3R1/')
sce5<-CreateSeuratObject(counts = data,min.cells = 3,
                         min.features = 200,project = 'P3R1')

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/GSE277524_RAW/P3R2/')
sce6<-CreateSeuratObject(counts = data,min.cells = 3,
                         min.features = 200,project = 'P3R2')

sce<-merge(sce1,sce2)
sce<-merge(sce,sce3)
sce<-merge(sce,sce4)
sce<-merge(sce,sce5)
#sce<-merge(sce,sce6)
table(sce$orig.ident)
