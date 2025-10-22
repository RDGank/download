library(SCP)
library(Seurat)
library(harmony)

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE110686_RAW/GSM3011853/')
sce1<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3011853_BRCA')


data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE110686_RAW/GSM3011854/')
sce2<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3011854_BRCA')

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
#eg
sce<-merge(sce1,sce2)
sce<-merge(sce,sce3)
sce<-merge(sce,sce4)
sce<-merge(sce,sce5)
sce<-merge(sce,sce6)
sce<-merge(sce,sce7)
sce<-merge(sce,sce8)
sce<-JoinLayers(sce,assay = 'RNA')
sce<-HAR_rm_batch(sce,'orig.ident')

DotPlot(sce,features = c('TPSB2','TPSAB1','CD1C','CD123'))
DimPlot(sce)
dim(sce)
library(stringr)
sce$celltype<-sce$seurat_clusters
sce$celltype<-str_replace(sce$celltype,'12','Dendritic cells')
sce$Dataset<-'GSE110686'


data<-read.csv('D:/E-Project/pan-cancer/Dataset/unZIP/GSE114725_RAW/GSM3148585_BC01_BLOOD1_counts.csv/BLOOD1_counts.csv',header = T,row.names = 1)
data[is.na(data)] <- 0; k<-!duplicated(data$X); table(k); data<-data[k,]; rownames(data)<-data$X; #data<-as.matrix(data) data<-t(data);
#data<-as.matrix(data)
data<-t(data)
sce1<-CreateSeuratObject(counts = data,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSM3148585_BRCA_B')


data<-read.csv('D:/E-Project/pan-cancer/Dataset/unZIP/GSE114725_RAW/GSM3148587_BC01_NORMAL1_counts.csv/NORMAL1_counts.csv',header = T,row.names = NULL)
data[is.na(data)] <- 0;
k<-!duplicated(data$X);
table(k);
data<-data[k,];
rownames(data)<-data$X;
#data<-as.matrix(data)
data<-t(data);
sce2<-CreateSeuratObject(counts = data,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSM3148587_BRCA_N')

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE114725_RAW/GSM3148591_BC01_TUMOR1_counts.csv/TUMOR1_counts.csv')
data[is.na(data)] <- 0; k<-!duplicated(data$X); table(k); data<-data[k,]; rownames(data)<-data$X; #data<-as.matrix(data) data<-t(data);
data<-as.matrix(data)
sce3<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3148591_BRCA')

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE114725_RAW/GSM3148595_BC02_LYMPHNODE1_counts.csv/')
data[is.na(data)] <- 0; k<-!duplicated(data$X); table(k); data<-data[k,]; rownames(data)<-data$X; #data<-as.matrix(data) data<-t(data);
data<-as.matrix(data)
sce<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3148595_BRCA_LN')

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE114725_RAW/GSM3148601_BC02_NORMAL1_counts.csv/')
data[is.na(data)] <- 0; k<-!duplicated(data$X); table(k); data<-data[k,]; rownames(data)<-data$X; #data<-as.matrix(data) data<-t(data);
data<-as.matrix(data)
sce<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3148601_BRCA_N')

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE114725_RAW/GSM3148604_BC02_TUMOR1_counts.csv/')
data[is.na(data)] <- 0; k<-!duplicated(data$X); table(k); data<-data[k,]; rownames(data)<-data$X; #data<-as.matrix(data) data<-t(data);
data<-as.matrix(data)
sce<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3148604_BRCA')

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE114725_RAW/GSM3148608_BC03_NORMAL1_counts.csv/')
data[is.na(data)] <- 0; k<-!duplicated(data$X); table(k); data<-data[k,]; rownames(data)<-data$X; #data<-as.matrix(data) data<-t(data);
data<-as.matrix(data)
sce<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3148608_BRCA_N')

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE114725_RAW/GSM3148611_BC03_TUMOR1_counts.csv/')
data[is.na(data)] <- 0; k<-!duplicated(data$X); table(k); data<-data[k,]; rownames(data)<-data$X; #data<-as.matrix(data) data<-t(data);
data<-as.matrix(data)
sce<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3148611_BRCA')

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE114725_RAW/GSM3148614_BC04_BLOOD1_counts.csv/')
data[is.na(data)] <- 0; k<-!duplicated(data$X); table(k); data<-data[k,]; rownames(data)<-data$X; #data<-as.matrix(data) data<-t(data);
data<-as.matrix(data)
sce<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3148614_BRCA_B')

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE114725_RAW/GSM3148621_BC04_TUMOR1_counts.csv/TUMOR1_counts.csv')
data[is.na(data)] <- 0; k<-!duplicated(data$X); table(k); data<-data[k,]; rownames(data)<-data$X; #data<-as.matrix(data) data<-t(data);
data<-as.matrix(data)
sce<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3148621_BRCA')


data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE114725_RAW/GSM3148627_BC05_TUMOR1_counts.csv/')
data[is.na(data)] <- 0; k<-!duplicated(data$X); table(k); data<-data[k,]; rownames(data)<-data$X; #data<-as.matrix(data) data<-t(data);
data<-as.matrix(data)
sce<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3148627_BRCA')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE114725_RAW/GSM3148631_BC06_TUMOR1_counts.csv/')
data[is.na(data)] <- 0; k<-!duplicated(data$X); table(k); data<-data[k,]; rownames(data)<-data$X; #data<-as.matrix(data) data<-t(data);
data<-as.matrix(data)
sce<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3148631_BRCA')

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE114725_RAW/GSM3148634_BC07_TUMOR2_counts.csv/')
data[is.na(data)] <- 0; k<-!duplicated(data$X); table(k); data<-data[k,]; rownames(data)<-data$X; #data<-as.matrix(data) data<-t(data);
data<-as.matrix(data)
sce<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3148634_BRCA')

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE114725_RAW/GSM3148637_BC08_NORMAL1_counts.csv/')
data[is.na(data)] <- 0; k<-!duplicated(data$X); table(k); data<-data[k,]; rownames(data)<-data$X; #data<-as.matrix(data) data<-t(data);
data<-as.matrix(data)
sce<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3148637_BRCA_N')

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE114725_RAW/')
data[is.na(data)] <- 0; k<-!duplicated(data$X); table(k); data<-data[k,]; rownames(data)<-data$X; #data<-as.matrix(data) data<-t(data);
data<-as.matrix(data)
sce<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = '')

data<-read.csv(file)

library(Seurat)
data<-Read10X('D:/E-Project/pan-cancer/Dataset/unZIP/GSE111360_RAW/GSM3029087/')

sce1<-CreateSeuratObject(counts = data,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSM3029087_KIRC')


data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE111360_RAW/GSM3457010')
sce2<-CreateSeuratObject(counts = data,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSM3457010_KIRC')
sce<-merge(sce1,sce2)
sce<-JoinLayers(sce,assay='RNA')
sce<-HAR_rm_batch(sce,split.by = 'orig.ident')

library(Seurat)
data<-read.csv('D:/E-Project/pan-cancer/Dataset/unZIP/GSE115007_mono_mac_dc_a_dc_am.csv/mono_mac_dc_a_dc_am.csv',header = T,row.names = 1)
sce<-CreateSeuratObject(counts = data,min.cells = 3,
                        min.features = 200,
                        project = 'GSE115007_OV')

DotPlot(sce,features = c('TPSAB1'))


data<-read.csv('D:/E-Project/pan-cancer/Dataset/unZIP/GSE117988_raw.expMatrix_Tumor.csv/GSE117988_raw.expMatrix_Tumor.csv',header = T,row.names = 1)
sce1<-CreateSeuratObject(counts = data,min.cells = 3,
                        min.features = 200,
                        project = 'GSE117988_MCC')

data<-read.csv('D:/E-Project/pan-cancer/Dataset/unZIP/GSE117988_raw.expMatrix_PBMC.csv/GSE117988_raw.expMatrix_PBMC.csv',header = T,row.names = 1)
sce2<-CreateSeuratObject(counts = data,min.cells = 3,
                        min.features = 200,
                        project = 'GSE117988_MCC_PBMC')
sce<-merge(sce1,sce2)

sce<-HAR_rm_batch(sce,split.by = 'orig.ident')

data<-read.table('D:/E-Project/pan-cancer/Dataset/unZIP/GSE123813_bcc_scRNA_counts.txt/bcc_scRNA_counts.txt',header = T,row.names = 1)

sce<-CreateSeuratObject(data,min.cells = 3,min.features = 200,project = 'GSE123813_BCC')

sce<-readRDS(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE131907_Lung_Cancer_normalized_log2TPM_matrix.rds/GSE131907_Lung_Cancer_normalized_log2TPM_matrix.rds')

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE136394_RAW/GSM4047944/')
sce1<-CreateSeuratObject(counts = data,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSM4047944_CRC')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE136394_RAW/GSM4047948/')
sce2<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4047948_CRC')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE136394_RAW/GSM4047949/')
sce3<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4047949_CRC')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE136394_RAW/GSM4047950/')
sce4<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4047950_CRC')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE136394_RAW/GSM4047951/')
sce5<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4047951_CRC')



library(Seurat)
sce<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE132257_GEO_processed_protocol_and_fresh_frozen_natural_log_TPM_matrix.txt/GSE132257_GEO_processed_protocol_and_fresh_frozen_natural_log_TPM_matrix.txt',
                header = T,row.names = 1)
sce<-CreateSeuratObject(counts = sce,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSE132257_CRC')
sce$orig.ident<-sce$Samples
sce$orig.ident<-str_replace(sce$orig.ident,'7','')
sce$orig.ident<-str_replace(sce$orig.ident,'N','GSE132257_CRC_N(5 samples)')
sce$orig.ident<-str_replace(sce$orig.ident,'T','GSE132257_CRC_T(5 samples)')
table(sce$orig.ident)

sce$orig.ident<-substr(sce$orig.ident,2,2)
sce$Samples<-'GSE132257_CRC'




data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE141526_RAW/GSM4205686/')
sce1<-CreateSeuratObject(counts = data,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSM4205686_BCC')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE141526_RAW/GSM4205687/')
sce2<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4205687_BCC')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE141526_RAW/GSM4205688/')
sce3<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4205688_BCC')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE141526_RAW/GSM4205689/')
sce4<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4205689_BCC')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE141526_RAW/GSM4205690/')
sce5<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4205690_BCC')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE141526_RAW/GSM4205691/')
sce6<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4205691_BCC')



data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE145370_RAW/unzip/GSM4317409_S133A_filtered_feature_bc_matrix/filtered_feature_bc_matrix/')
sce1<-CreateSeuratObject(counts = data,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSM4317409_ESCA')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE145370_RAW/unzip/GSM4317410_S134A_filtered_feature_bc_matrix/filtered_feature_bc_matrix/')
sce2<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4317410_ESCA')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE145370_RAW/unzip/GSM4317411_S135A_filtered_feature_bc_matrix/filtered_feature_bc_matrix/')
sce3<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4317411_ESCA')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE145370_RAW/unzip/GSM4317412_S149A_filtered_feature_bc_matrix/filtered_feature_bc_matrix/')
sce4<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4317412_ESCA')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE145370_RAW/unzip/GSM4317413_S150A_filtered_feature_bc_matrix/filtered_feature_bc_matrix/')
sce5<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4317413_ESCA')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE145370_RAW/unzip/GSM4317414_S158A_filtered_feature_bc_matrix/filtered_feature_bc_matrix/')
sce6<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4317414_ESCA')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE145370_RAW/unzip/GSM4317415_S159A_filtered_feature_bc_matrix/filtered_feature_bc_matrix/')
sce7<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4317415_ESCA')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE145370_RAW/unzip/GSM4317416_S133B_filtered_feature_bc_matrix/filtered_feature_bc_matrix/')
sce8<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4317416_ESCA')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE145370_RAW/unzip/GSM4317417_S134B_filtered_feature_bc_matrix/filtered_feature_bc_matrix/')
sce9<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4317417_ESCA')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE145370_RAW/unzip/GSM4317418_S135B_filtered_feature_bc_matrix/filtered_feature_bc_matrix/')
sce10<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4317418_ESCA')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE145370_RAW/unzip/GSM4317419_S149B_filtered_feature_bc_matrix/filtered_feature_bc_matrix/')
sce11<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4317419_ESCA')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE145370_RAW/unzip/GSM4317420_S150B_filtered_feature_bc_matrix/filtered_feature_bc_matrix/')
sce12<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4317420_ESCA')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE145370_RAW/unzip/GSM4317421_S158B_filtered_feature_bc_matrix/filtered_feature_bc_matrix/')
sce13<-CreateSeuratObject(counts = data,
                          min.cells = 3,
                          min.features = 200,
                          project = 'GSM4317421_ESCA')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE145370_RAW/unzip/GSM4317422_S159B_filtered_feature_bc_matrix/filtered_feature_bc_matrix/')
sce14<-CreateSeuratObject(counts = data,
                          min.cells = 3,
                          min.features = 200,
                          project = 'GSM4317422_ESCA')



filelist<-list.files('D:/E-Project/pan-cancer/Dataset/unZIP/GSE162454_RAW/')
setwd('D:/E-Project/pan-cancer/Dataset/unZIP/GSE162454_RAW/')
setwd('D:/E-Project/pan-cancer/LUAD-Scissor-tutorial')
for (i in filelist) {
  #getwd()
  data<-Read10X(data.dir = i)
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
  }
  
}



filelist<-list.files('D:/E-Project/pan-cancer/Dataset/unZIP/GSE172577_RAW/')
setwd('D:/E-Project/pan-cancer/Dataset/unZIP/GSE172577_RAW/')
setwd('D:/E-Project/pan-cancer/LUAD-Scissor-tutorial')
for (i in filelist) {
  #getwd()
  data<-Read10X(data.dir = i)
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
  }
  
}

data<-read.table('D:/E-Project/pan-cancer/Dataset/unZIP/GSE123813_bcc_scRNA_counts.txt/bcc_scRNA_counts.txt',
                 header = T,row.names = 1)
sce<-CreateSeuratObject(counts = data,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSE123813_BCC')





data<-read.csv('D:/E-Project/pan-cancer/Dataset/unZIP/GSE131309_RAW/GSM3770932_SyS.tumors10x_counts.csv',
                 header = T,row.names = 1)
sce<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3770932_SS')



data<-read.table('D:/E-Project/pan-cancer/Dataset/unZIP/GSE123813_bcc_scRNA_counts.txt/bcc_scRNA_counts.txt',
                 header = T,row.names = 1)
sce<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSE123813_BCC')


data<-read.csv('D:/E-Project/pan-cancer/Dataset/unZIP/GSE138709_RAW/GSM4116579_ICC_18_Adjacent_UMI.csv/GSM4116579_ICC_18_Adjacent_UMI.csv',
                 header = T,row.names = 1)
sce1<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4116579_CHOL_N')
data<-read.csv('D:/E-Project/pan-cancer/Dataset/unZIP/GSE138709_RAW/GSM4116580_ICC_18_Tumor_UMI.csv/GSM4116580_ICC_18_Tumor_UMI.csv',
                 header = T,row.names = 1)
sce2<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4116580_CHOL')
data<-read.csv('D:/E-Project/pan-cancer/Dataset/unZIP/GSE138709_RAW/GSM4116581_ICC_20_Tumor_UMI.csv/GSM4116581_ICC_20_Tumor_UMI.csv',
                 header = T,row.names = 1)
sce3<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4116581_CHOL')
data<-read.csv('D:/E-Project/pan-cancer/Dataset/unZIP/GSE138709_RAW/GSM4116582_ICC_23_Adjacent_UMI.csv/GSM4116582_ICC_23_Adjacent_UMI.csv',
                 header = T,row.names = 1)
sce4<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4116582_CHOL_N')
data<-read.csv('D:/E-Project/pan-cancer/Dataset/unZIP/GSE138709_RAW/GSM4116583_ICC_23_Tumor_UMI.csv/GSM4116583_ICC_23_Tumor_UMI.csv',
                 header = T,row.names = 1)
sce5<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4116583_CHOL')
data<-read.csv('D:/E-Project/pan-cancer/Dataset/unZIP/GSE138709_RAW/GSM4116584_ICC_24_Tumor1_UMI.csv/GSM4116584_ICC_24_Tumor1_UMI.csv',
                 header = T,row.names = 1)
sce6<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4116584_CHOL')
data<-read.csv('D:/E-Project/pan-cancer/Dataset/unZIP/GSE138709_RAW/GSM4116585_ICC_24_Tumor2_UMI.csv/GSM4116585_ICC_24_Tumor2_UMI.csv',
                 header = T,row.names = 1)
sce7<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4116585_CHOL')
data<-read.csv('D:/E-Project/pan-cancer/Dataset/unZIP/GSE138709_RAW/GSM4116586_ICC_25_Adjacent_UMI.csv/GSM4116586_ICC_25_Adjacent_UMI.csv',
                 header = T,row.names = 1)
sce8<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4116586_CHOL_N')
library(dplyr)
library(stringr)
sce$orig.ident<-str_replace(sce$orig.ident,'18P','GSM4116579_CHOL_N')
sce$orig.ident<-str_replace(sce$orig.ident,'18T','GSM4116580_CHOL')
sce$orig.ident<-str_replace(sce$orig.ident,'20T','GSM4116581_CHOL')
sce$orig.ident<-str_replace(sce$orig.ident,'23P','GSM4116582_CHOL_N')
sce$orig.ident<-str_replace(sce$orig.ident,'23T','GSM4116583_CHOL')
sce$orig.ident<-str_replace(sce$orig.ident,'24T1','GSM4116584_CHOL')
sce$orig.ident<-str_replace(sce$orig.ident,'24T2','GSM4116585_CHOL')
sce$orig.ident<-str_replace(sce$orig.ident,'25P','GSM4116586_CHOL_N')
table(sce$orig.ident)


data<-read.table('D:/E-Project/pan-cancer/Dataset/unZIP/GSE158291_RAW/GSM4796528_male-WTA_Expression_Data.st.txt/male-WTA_Expression_Data.st.txt',
               header = T,row.names = NULL)
sce1<-CreateSeuratObject(counts = data,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSM4796528_THCA')
data<-read.table('D:/E-Project/pan-cancer/Dataset/unZIP/GSE158291_RAW/GSM4796529_female-WTA_Expression_Data.st.txt/female-WTA_Expression_Data.st.txt',
               header = T,row.names = 1)
sce2<-CreateSeuratObject(counts = data,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSM4796529_THCA')
sce<-merge(sce1,sce2)

load(file = 'D:/E-Project/pan-cancer/Dataset/sce_GSEdata/sce_GSE132465.RData')

data<-read.csv(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE118056_raw/GSE118056_raw.expMatrix.csv',header = T,row.names = 1)


sce<-CreateSeuratObject(data,min.cells = 3,min.features = 200)



filelist<-list.files('D:/E-Project/pan-cancer/Dataset/unZIP/GSE138433_RAW/')
setwd('D:/E-Project/pan-cancer/Dataset/unZIP/GSE138433_RAW/')
#setwd('D:/E-Project/pan-cancer/LUAD-Scissor-tutorial')
for (i in filelist) {
  #getwd()
  data<-Read10X_h5(filename = i)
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
  }
  
}




filelist<-list.files('D:/E-Project/pan-cancer/Dataset/unZIP/GSE139249_RAW/MTX/')
setwd('D:/E-Project/pan-cancer/Dataset/unZIP/GSE139249_RAW/MTX/')
#setwd('D:/E-Project/pan-cancer/LUAD-Scissor-tutorial')
for (i in filelist) {
  #getwd()
  data<-Read10X(data.dir = i)
  sce1<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                           project = i)
  if(i==filelist[1])
    sce<-sce1
  if(i!=filelist[1])
    sce<-merge(sce,sce1)
  
  if(i==filelist[9]){
    sce<-JoinLayers(sce,assay = 'RNA')
    sce<-HAR_rm_batch(sce,split.by = 'orig.ident')
    return(sce)
  }
  
}

sce$orig.ident<-str_replace(sce$orig.ident,'GSM4134617','GSM4134617_SKMC_B')
sce$orig.ident<-str_replace(sce$orig.ident,'GSM4134618','GSM4134618_SKMC')
sce$orig.ident<-str_replace(sce$orig.ident,'GSM4134619','GSM4134619_SKMC_B')
sce$orig.ident<-str_replace(sce$orig.ident,'GSM4134620','GSM4134620_SKMC')
sce$orig.ident<-str_replace(sce$orig.ident,'GSM4134621','GSM4134621_SKMC_B')
sce$orig.ident<-str_replace(sce$orig.ident,'GSM4134622','GSM4134622_SKMC')
sce$orig.ident<-str_replace(sce$orig.ident,'GSM4134623','GSM4134623_SKMC_B')
sce$orig.ident<-str_replace(sce$orig.ident,'GSM4134624','GSM4134624_SKMC')
sce$orig.ident<-str_replace(sce$orig.ident,'GSM4134625','GSM4134625_SKMC_B')




filelist<-list.files('D:/E-Project/pan-cancer/Dataset/unZIP/GSE151214_RAW/')
setwd('D:/E-Project/pan-cancer/Dataset/unZIP/GSE151214_RAW/')
#setwd('D:/E-Project/pan-cancer/LUAD-Scissor-tutorial')
for (i in filelist) {
  #getwd()
  data<-Read10X_h5(filename = i)
  sce1<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                           project = i)
  if(i==filelist[1])
    sce<-sce1
  if(i!=filelist[1])
    sce<-merge(sce,sce1)
  
  if(i==filelist[12]){
    sce<-JoinLayers(sce,assay = 'RNA')
    sce<-HAR_rm_batch(sce,split.by = 'orig.ident')
    return(sce)
  }
  
}



filelist<-list.files('D:/E-Project/pan-cancer/Dataset/unZIP/GSE151214_RAW/')
setwd('D:/E-Project/pan-cancer/Dataset/unZIP/GSE151214_RAW/')
#setwd('D:/E-Project/pan-cancer/LUAD-Scissor-tutorial')
for (i in filelist) {
  #getwd()
  data<-Read10X_h5(filename = i)
  sce1<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                           project = i)
  if(i==filelist[1])
    sce<-sce1
  if(i!=filelist[1])
    sce<-merge(sce,sce1)
  
  if(i==filelist[12]){
    sce<-JoinLayers(sce,assay = 'RNA')
    sce<-HAR_rm_batch(sce,split.by = 'orig.ident')
    return(sce)
  }
  
}



filelist<-list.files('D:/E-Project/pan-cancer/Dataset/unZIP/GSE172301_RAW/')
setwd('D:/E-Project/pan-cancer/Dataset/unZIP/GSE172301_RAW/')
#setwd('D:/E-Project/pan-cancer/LUAD-Scissor-tutorial')
for (i in filelist) {
  #getwd()
  data<-Read10X_h5(filename = i)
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
  }
  
}



