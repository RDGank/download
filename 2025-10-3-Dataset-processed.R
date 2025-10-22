library(harmony)
library(Seurat)
data<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE206785_scgex.txt/scgex.txt',
                 header = T,row.names = NULL,sep = '')
sce<-CreateSeuratObject(data,min.cells = 3,
                         min.features = 200)

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE169246_TNBC_RNA.counts.mtx/',gene.column = 1)
sce<-CreateSeuratObject(data,min.cells = 3,
                        min.features = 200)

sce<-readRDS(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE148190_HumanTumorIntegrated_filtered.rds/GSE148190_HumanTumorIntegrated_filtered.rds')
HAR_rm_batch<-function(project,split.by){
  print(dim(project))
  project <- NormalizeData(project, normalization.method = "LogNormalize",scale.factor = 1e4)%>% 
    FindVariableFeatures()%>%
    ScaleData()%>%
    RunPCA(features = VariableFeatures(object = project))%>%
    RunHarmony(split.by)%>%
    RunUMAP(dims = 1:15,reduction = "harmony")%>%
    #RunTSNE(dims = 1:15,reduction = "harmony",chech_duplicates=F)%>%
    FindNeighbors(reduction = "harmony",dims = 1:15) 
  
  for (res in c(0.5,0.8,1)) {
    project=FindClusters(project,resolution = res, algorithm = 1)
  }
  return(project)
}



filelist<-list.files('D:/E-Project/pan-cancer/Dataset/unZIP/GSE148673_RAW/exp/exp/')
setwd('D:/E-Project/pan-cancer/Dataset/unZIP/GSE148673_RAW/exp/exp/')
setwd('D:/E-Project/pan-cancer/LUAD-Scissor-tutorial')
for (i in filelist) {
  #getwd()
  data<-read.table(file = i,header = T,row.names = 1)
  sce1<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                           project = i)
  if(i==filelist[1])
    sce<-sce1
  if(i!=filelist[1])
    sce<-merge(sce,sce1)
  
  if(i==filelist[5]){
    sce<-JoinLayers(sce,assay = 'RNA')
    sce<-HAR_rm_batch(sce,split.by = 'orig.ident')
    return(sce)
  }}
  

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE149655_RAW/GSM4506701/')
sce1<-CreateSeuratObject(data,min.cells = 3,
                        min.features = 200,
                        project = 'GSM4506701_NSCLC')

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE149655_RAW/GSM4506698/')
sce2<-CreateSeuratObject(data,min.cells = 3,
                        min.features = 200,
                        project = 'GSM4506698_NSCLC_N')

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE149655_RAW/GSM4506699/')
sce3<-CreateSeuratObject(data,min.cells = 3,
                        min.features = 200,
                        project = 'GSM4506699_NSCLC')

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE149655_RAW/GSM4506700/')
sce4<-CreateSeuratObject(data,min.cells = 3,
                        min.features = 200,
                        project = 'GSM4506700_NSCLC_N')




filelist<-list.files('D:/E-Project/pan-cancer/Dataset/unZIP/GSE150660_RAW/csv/')
setwd('D:/E-Project/pan-cancer/Dataset/unZIP/GSE150660_RAW/csv/')
setwd('D:/E-Project/pan-cancer/LUAD-Scissor-tutorial')
for (i in filelist) {
  #getwd()
  data<-read.csv(file = i,header = T,row.names = 1)
  sce1<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                           project = i)
  if(i==filelist[1])
    sce<-sce1
  if(i!=filelist[1])
    sce<-merge(sce,sce1)
  
  if(i==filelist[5]){
    sce<-JoinLayers(sce,assay = 'RNA')
    sce<-HAR_rm_batch(sce,split.by = 'orig.ident')
    return(sce)
  }}



filelist<-list.files('D:/E-Project/pan-cancer/Dataset/unZIP/GSE176078_RAW/tar/CID/')
setwd('D:/E-Project/pan-cancer/Dataset/unZIP/GSE176078_RAW/tar/CID/')
setwd('D:/E-Project/pan-cancer/LUAD-Scissor-tutorial')
for (i in filelist) {
  #getwd()
  data<-Read10X(data.dir = i,gene.column = 1)
  sce1<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                           project = i)
  if(i==filelist[1])
    sce<-sce1
  if(i!=filelist[1])
    sce<-merge(sce,sce1)
  
  if(i==filelist[26]){
    sce<-JoinLayers(sce,assay = 'RNA')
    sce<-HAR_rm_batch(sce,split.by = 'orig.ident')
    return(sce)
  }}


data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE178318_matrix.mtx/')
sce<-CreateSeuratObject(data,min.cells = 3,
                         min.features = 200,
                         project = 'GSE178318_CRC')
sce$orig.ident<-rownames(sce@meta.data)
table(sce$orig.ident)

filelist<-list.files('D:/E-Project/pan-cancer/Dataset/unZIP/GSE188711_RAW/')
setwd('D:/E-Project/pan-cancer/Dataset/unZIP/GSE188711_RAW/')
for (i in filelist) {
  #getwd()
  data<-Read10X(data.dir = i,gene.column = 1)
  sce1<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                           project = i)
  if(i==filelist[1])
    sce<-sce1
  if(i!=filelist[1])
    sce<-merge(sce,sce1)
  
  if(i==filelist[6]){
    sce<-JoinLayers(sce,assay = 'RNA')
    sce<-HAR_rm_batch(sce,split.by = 'orig.ident')
    return(sce)
  }}

sce<-readRDS(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE162498_NSCLC_CD3_11tumors.Rds/GSE162498_NSCLC_CD3_11tumors.Rds')



data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE162708_matrix.mtx/')
sce<-CreateSeuratObject(data,min.cells = 3,
                        min.features = 200
                        )
table(sce$orig.ident)

sce$orig.ident<-rownames(sce@meta.data)
library(stringr)
sce$orig.ident<-substr(sce$orig.ident,18,20)
sce<-sce[,sce$orig.ident%in%c(1,2)]
DimPlot(sce)



filelist<-list.files('D:/E-Project/pan-cancer/Dataset/unZIP/GSE167297_RAW/txt/')
setwd('D:/E-Project/pan-cancer/Dataset/unZIP/GSE167297_RAW/txt/')
setwd('D:/E-Project/pan-cancer/LUAD-Scissor-tutorial')
for (i in filelist) {
  #getwd()
  data<-read.table(file = i,header = T,row.names = 1)
  sce1<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                           project = i)
  if(i==filelist[1])
    sce<-sce1
  if(i!=filelist[1])
    sce<-merge(sce,sce1)
  
  if(i==filelist[10]){
    sce<-JoinLayers(sce,assay = 'RNA')
    sce<-HAR_rm_batch(sce,split.by = 'orig.ident')
    return(sce)
  }}


sce$orig.ident<-paste('GSE148190_BRCA',sce$orig.ident,sep = '_')
table(sce$orig.ident)



filelist<-list.files('D:/E-Project/pan-cancer/Dataset/unZIP/GSE166555_RAW/tsv/')
setwd('D:/E-Project/pan-cancer/Dataset/unZIP/GSE166555_RAW/tsv/')
#setwd('D:/E-Project/pan-cancer/LUAD-Scissor-tutorial')
for (i in filelist) {
  #getwd()
  data<-read.table(file = i,header = T,row.names = 1)
  sce1<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                           project = i)
  if(i==filelist[1])
    sce<-sce1
  if(i!=filelist[1])
    sce<-merge(sce,sce1)
  
  if(i==filelist[25]){
    sce<-JoinLayers(sce,assay = 'RNA')
    sce<-HAR_rm_batch(sce,split.by = 'orig.ident')
    return(sce)
  }}




filelist<-list.files('D:/E-Project/pan-cancer/Dataset/unZIP/GSE180268_RAW/10x/')
setwd('D:/E-Project/pan-cancer/Dataset/unZIP/GSE180268_RAW/10x')
for (i in filelist) {
  #getwd()
  data<-Read10X(data.dir = i,gene.column = 1)
  sce1<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                           project = i)
  if(i==filelist[1])
    sce<-sce1
  if(i!=filelist[1])
    sce<-merge(sce,sce1)
  
  if(i==filelist[10]){
    sce<-JoinLayers(sce,assay = 'RNA')
    sce<-HAR_rm_batch(sce,split.by = 'orig.ident')
    return(sce)
  }}




filelist<-list.files('D:/E-Project/pan-cancer/Dataset/unZIP/GSE184362_RAW/10x/')
setwd('D:/E-Project/pan-cancer/Dataset/unZIP/GSE184362_RAW/10x/')
for (i in filelist) {
  #getwd()
  data<-Read10X(data.dir = i,gene.column = 1)
  sce1<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                           project = i)
  if(i==filelist[1])
    sce<-sce1
  if(i!=filelist[1])
    sce<-merge(sce,sce1)
  
  if(i==filelist[13]){
    sce<-JoinLayers(sce,assay = 'RNA')
    sce<-HAR_rm_batch(sce,split.by = 'orig.ident')
    return(sce)
  }}


data<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE144735_processed_KUL3_CRC_10X_natural_log_TPM_matrix.txt/GSE144735_processed_KUL3_CRC_10X_natural_log_TPM_matrix.txt',header = T,row.names = 1)
sce<-CreateSeuratObject(sce,min.cells = 3,min.features = 200)



data<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE153935_TLDS_AllCells.txt/GSE153935_TLDS_AllCells.txt',
                 header = T,row.names = 1)
sce<-CreateSeuratObject(data,min.cells = 3,min.features = 200)




