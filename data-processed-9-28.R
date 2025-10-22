library(Seurat)
library(harmony)

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE121636_RAW/GSM3440844_RC/')
sce1<-CreateSeuratObject(counts = data,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSM3440844_RC')

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE121636_RAW/GSM3440845_RC/')
sce2<-CreateSeuratObject(counts = data,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSM3440845_RC')

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE121636_RAW/GSM3440846_RC/')
sce3<-CreateSeuratObject(counts = data,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSM3440846_RC')

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE121636_RAW/GSM3440847_RC_PBMC/')
sce4<-CreateSeuratObject(counts = data,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSM3440847_RC_PBMC')

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE121636_RAW/GSM3440848_RC_PBMC/')
sce5<-CreateSeuratObject(counts = data,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSM3440848_RC_PBMC')

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE121636_RAW/GSM3440849_RC_PBMC/')
sce6<-CreateSeuratObject(counts = data,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSM3440849_RC_PBMC')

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
sce<-merge(sce,sce9)
sce<-merge(sce,sce10)
sce<-merge(sce,sce11)
sce<-merge(sce,sce12)
sce<-merge(sce,sce13)
sce<-merge(sce,sce14)
sce<-merge(sce,sce15)
sce<-merge(sce,sce16)
sce<-JoinLayers(sce,assay = 'RNA')
sce<-HAR_rm_batch(sce,'orig.ident')

data<-read.csv(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE123904_RAW/GSM3516662_MSK_LX653_PRIMARY_TUMOUR_dense.csv/GSM3516662_MSK_LX653_PRIMARY_TUMOUR_dense.csv',header = T,row.names = 1)
sce1<-CreateSeuratObject(counts = data,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSM3516662_LC')
data<-read.csv(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE123904_RAW/GSM3516663_MSK_LX661_PRIMARY_TUMOUR_dense.csv/GSM3516663_MSK_LX661_PRIMARY_TUMOUR_dense.csv',header = T,row.names = 1)
sce2<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3516663_LC')
data<-read.csv(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE123904_RAW/GSM3516665_MSK_LX675_PRIMARY_TUMOUR_dense.csv/GSM3516665_MSK_LX675_PRIMARY_TUMOUR_dense.csv',header = T,row.names = 1)
sce3<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3516665_LC')
data<-read.csv(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE123904_RAW/GSM3516666_MSK_LX675_NORMAL_dense.csv/GSM3516666_MSK_LX675_NORMAL_dense.csv',header = T,row.names = 1)
sce4<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3516666_LC_N')
data<-read.csv(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE123904_RAW/GSM3516667_MSK_LX676_PRIMARY_TUMOUR_dense.csv/GSM3516667_MSK_LX676_PRIMARY_TUMOUR_dense.csv',header = T,row.names = 1)
sce5<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3516667_LC')
data<-read.csv(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE123904_RAW/GSM3516669_MSK_LX679_PRIMARY_TUMOUR_dense.csv/GSM3516669_MSK_LX679_PRIMARY_TUMOUR_dense.csv',header = T,row.names = 1)
sce6<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3516669_LC')
data<-read.csv(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE123904_RAW/GSM3516670_MSK_LX680_PRIMARY_TUMOUR_dense.csv/GSM3516670_MSK_LX680_PRIMARY_TUMOUR_dense.csv',header = T,row.names = 1)
sce7<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3516670_LC')
data<-read.csv(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE123904_RAW/GSM3516672_MSK_LX682_PRIMARY_TUMOUR_dense.csv/GSM3516672_MSK_LX682_PRIMARY_TUMOUR_dense.csv',header = T,row.names = 1)
sce8<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3516672_LC')
data<-read.csv(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE123904_RAW/GSM3516674_MSK_LX684_PRIMARY_TUMOUR_dense.csv/GSM3516674_MSK_LX684_PRIMARY_TUMOUR_dense.csv',header = T,row.names = 1)
sce9<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3516674_LC')
data<-read.csv(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE123904_RAW/GSM3516673_MSK_LX682_NORMAL_dense.csv/GSM3516673_MSK_LX682_NORMAL_dense.csv',header = T,row.names = 1)
sce10<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3516673_LC_N')
data<-read.csv(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE123904_RAW/GSM3516675_MSK_LX684_NORMAL_dense.csv/GSM3516675_MSK_LX684_NORMAL_dense.csv',header = T,row.names = 1)
sce11<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3516675_LC_N')
data<-read.csv(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE123904_RAW/GSM3516676_MSK_LX685_NORMAL_dense.csv/GSM3516676_MSK_LX685_NORMAL_dense.csv',header = T,row.names = 1)
sce12<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3516676_LC_N')


data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE132509_RAW/GSM3872434/')
sce1<-CreateSeuratObject(counts = data,
                          min.cells = 3,
                          min.features = 200,
                          project = 'GSM3872434_ALL')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE132509_RAW/GSM3872435/')
sce2<-CreateSeuratObject(counts = data,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSM3872435_ALL')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE132509_RAW/GSM3872436/')
sce3<-CreateSeuratObject(counts = data,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSM3872436_ALL')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE132509_RAW/GSM3872437/')
sce4<-CreateSeuratObject(counts = data,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSM3872437_ALL')

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE134388_RAW/GSM3945613/')
sce<-CreateSeuratObject(counts = data,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSM3945613_SKMC')



data<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE134520_RAW/GSM3954946_processed_NAG1.txt/dt.NAG1.txt')
sce1<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3954946_STAD')
data<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE134520_RAW/GSM3954947_processed_NAG2.txt/dt.NAG2.txt')
sce2<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3954947_STAD')
data<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE134520_RAW/GSM3954948_processed_NAG3.txt/dt.NAG3.txt')
sce3<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3954948_STAD')
data<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE134520_RAW/GSM3954949_processed_CAG1.txt/dt.CAG1.txt')
sce4<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3954949_STAD')
data<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE134520_RAW/GSM3954950_processed_CAG2.txt/dt.CAG2.txt')
sce5<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3954950_STAD')
data<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE134520_RAW/GSM3954951_processed_CAG3.txt/dt.CAG3.txt')
sce6<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3954951_STAD')
data<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE134520_RAW/GSM3954952_processed_IMW1.txt/dt.IMW1.txt')
sce7<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3954952_STAD')
data<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE134520_RAW/GSM3954953_processed_IMW2.txt/dt.IMW2.txt')
sce8<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3954953_STAD')
data<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE134520_RAW/GSM3954954_processed_IMS1.txt/dt.IMS1.txt')
sce9<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3954954_STAD')
data<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE134520_RAW/GSM3954955_processed_IMS2.txt/dt.IMS2.txt')
sce10<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3954955_STAD')
data<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE134520_RAW/GSM3954956_processed_IMS3.txt/dt.IMS3.txt')
sce11<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3954956_STAD')
data<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE134520_RAW/GSM3954957_processed_IMS4.txt/dt.IMS4.txt')
sce12<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3954957_STAD')
data<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE134520_RAW/GSM3954958_processed_EGC.txt/dt.EGC.txt')
sce13<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3954958_STAD')

library(readxl)
data<-read.delim('D:/E-Project/pan-cancer/Dataset/unZIP/GSE137804_RAW/GSM4088774_T10_gene_cell_exprs_table.xls/GSM4088774_T10_gene_cell_exprs_table.xls',row.names = 1)
k<-!duplicated(data$Symbol)
table(k)
data<-data[k,]
rownames(data)<-data$Symbol;data<-data[,-1]
sce1<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                        project = 'GSM4088774_NB')

data<-read.delim(row.names = 1, 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE137804_RAW/GSM4088775_T19_gene_cell_exprs_table.xls/GSM4088775_T19_gene_cell_exprs_table.xls')
k<-!duplicated(data$Symbol)
table(k)
data<-data[k,]
rownames(data)<-data$Symbol;data<-data[,-1]
sce2<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                        project = 'GSM4088775_NB')

data<-read.delim(row.names = 1, 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE137804_RAW/GSM4088776_T27_gene_cell_exprs_table.xls/GSM4088776_T27_gene_cell_exprs_table.xls')
k<-!duplicated(data$Symbol)
table(k)
data<-data[k,]
rownames(data)<-data$Symbol;data<-data[,-1]
sce3<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                        project = 'GSM4088776_NB')

data<-read.delim(row.names = 1, 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE137804_RAW/GSM4088777_T34_gene_cell_exprs_table.xls/GSM4088777_T34_gene_cell_exprs_table.xls')
k<-!duplicated(data$Symbol)
table(k)
data<-data[k,]
rownames(data)<-data$Symbol;data<-data[,-1]
sce4<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                        project = 'GSM4088777_NB')

data<-read.delim(row.names = 1, 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE137804_RAW/GSM4088778_T40_gene_cell_exprs_table.xls/GSM4088778_T40_gene_cell_exprs_table.xls')
k<-!duplicated(data$Symbol)
table(k)
data<-data[k,]
rownames(data)<-data$Symbol;data<-data[,-1]
sce5<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                        project = 'GSM4088778_NB')

data<-read.delim(row.names = 1, 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE137804_RAW/GSM4088779_T44_gene_cell_exprs_table.xls/GSM4088779_T44_gene_cell_exprs_table.xls')
k<-!duplicated(data$Symbol)
table(k)
data<-data[k,]
rownames(data)<-data$Symbol;data<-data[,-1]
sce6<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                        project = 'GSM4088779_NB')

data<-read.delim(row.names = 1, 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE137804_RAW/GSM4088780_T69_gene_cell_exprs_table.xls/GSM4088780_T69_gene_cell_exprs_table.xls')
k<-!duplicated(data$Symbol)
table(k)
data<-data[k,]
rownames(data)<-data$Symbol;data<-data[,-1]
sce7<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                        project = 'GSM4088780_NB')

data<-read.delim(row.names = 1, 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE137804_RAW/GSM4088781_T71_gene_cell_exprs_table.xls/GSM4088781_T71_gene_cell_exprs_table.xls')
k<-!duplicated(data$Symbol)
table(k)
data<-data[k,]
rownames(data)<-data$Symbol;data<-data[,-1]
sce8<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                        project = 'GSM4088781_NB')

data<-read.delim(row.names = 1, 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE137804_RAW/GSM4088782_T75_gene_cell_exprs_table.xls/GSM4088782_T75_gene_cell_exprs_table.xls')
k<-!duplicated(data$Symbol)
table(k)
data<-data[k,]
rownames(data)<-data$Symbol;data<-data[,-1]
sce9<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                        project = 'GSM4088782_NB')

data<-read.delim(row.names = 1, 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE137804_RAW/GSM4088783_T92_gene_cell_exprs_table.xls/GSM4088783_T92_gene_cell_exprs_table.xls')
k<-!duplicated(data$Symbol)
table(k)
data<-data[k,]
rownames(data)<-data$Symbol;data<-data[,-1]
sce10<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                        project = 'GSM4088783_NB')

data<-read.delim(row.names = 1, 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE137804_RAW/GSM4654669_T162_gene_cell_exprs_table.xls/GSM4654669_T162_gene_cell_exprs_table.xls')
k<-!duplicated(data$Symbol)
table(k)
data<-data[k,]
rownames(data)<-data$Symbol;data<-data[,-1]
sce11<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                        project = 'GSM4654669_NB')

data<-read.delim(row.names = 1, 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE137804_RAW/GSM4654670_T175_gene_cell_exprs_table.xls/GSM4654670_T175_gene_cell_exprs_table.xls')
k<-!duplicated(data$Symbol)
table(k)
data<-data[k,]
rownames(data)<-data$Symbol;data<-data[,-1]
sce12<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                        project = 'GSM4654670_NB')

data<-read.delim(row.names = 1, 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE137804_RAW/GSM4654671_T188_gene_cell_exprs_table.xls/GSM4654671_T188_gene_cell_exprs_table.xls')
k<-!duplicated(data$Symbol)
table(k)
data<-data[k,]
rownames(data)<-data$Symbol;data<-data[,-1]
sce13<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                        project = 'GSM4654671_NB')

data<-read.delim(row.names = 1, 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE137804_RAW/GSM4654672_T200_gene_cell_exprs_table.xls/GSM4654672_T200_gene_cell_exprs_table.xls')
k<-!duplicated(data$Symbol)
table(k)
data<-data[k,]
rownames(data)<-data$Symbol;data<-data[,-1]
sce14<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                        project = 'GSM4654672_NB')

data<-read.delim(row.names = 1, 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE137804_RAW/GSM4654673_T214_gene_cell_exprs_table.xls/GSM4654673_T214_gene_cell_exprs_table.xls')
k<-!duplicated(data$Symbol)
table(k)
data<-data[k,]
rownames(data)<-data$Symbol;data<-data[,-1]
sce15<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                        project = 'GSM4654673_NB')

data<-read.delim(row.names = 1, 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE137804_RAW/GSM4654674_T230_gene_cell_exprs_table.xls/GSM4654674_T230_gene_cell_exprs_table.xls')
k<-!duplicated(data$Symbol)
table(k)
data<-data[k,]
rownames(data)<-data$Symbol;data<-data[,-1]
sce16<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                        project = 'GSM4654674_NB')




data<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE137829_RAW/GSM4089151_P1_gene_cell_exprs_table.txt/GSM4089151_P1_gene_cell_exprs_table.txt',row.names = 1,header = T)
sce1<-CreateSeuratObject(counts = data,
                          min.cells = 3,
                          min.features = 200,
                          project = 'GSM4089151_PRAD')
data<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE137829_RAW/GSM4089152_P2_gene_cell_exprs_table.txt/GSM4089152_P2_gene_cell_exprs_table.txt')
sce2<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4089152_PRAD')
data<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE137829_RAW/GSM4089153_P3_gene_cell_exprs_table.txt/GSM4089153_P3_gene_cell_exprs_table.txt')
sce3<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4089153_PRAD')
data<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE137829_RAW/GSM4089154_P4_gene_cell_exprs_table.txt/GSM4089154_P4_gene_cell_exprs_table.txt')
sce4<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4089154_PRAD')
data<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE137829_RAW/GSM4711414_P5_gene_cell_exprs_table.txt/GSM4711414_P5_gene_cell_exprs_table.txt')
sce5<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4711414_PRAD')
data<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE137829_RAW/GSM4711415_P6_gene_cell_exprs_table.txt/GSM4711415_P6_gene_cell_exprs_table.txt')
sce6<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4711415_PRAD')





data<-Read10X(data.dir  = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE139249_RAW/GSM4134617/')
sce1<-CreateSeuratObject(counts = data,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSM4134617_MELA_B')
data<-Read10X(data.dir =  'D:/E-Project/pan-cancer/Dataset/unZIP/GSE139249_RAW/GSM4134618/')
sce2<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4134618_MELA')
data<-Read10X(data.dir =  'D:/E-Project/pan-cancer/Dataset/unZIP/GSE139249_RAW/GSM4134619/')
sce3<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4134619_MELA_B')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE139249_RAW/GSM4134620/')
sce4<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4134620_MELA')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE139249_RAW/GSM4134621/')
sce5<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4134621_MELA_B')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE139249_RAW/GSM4134622/')
sce6<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4134622_MELA')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE139249_RAW/GSM4134623/')
sce7<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4134623_MELA_B')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE139249_RAW/GSM4134624/')
sce8<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4134624_MELA')
data<-Read10X(data.dir =  'D:/E-Project/pan-cancer/Dataset/unZIP/GSE139249_RAW/GSM4134625/')
sce9<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4134625_MELA_B')


data<-read.table(  'D:/E-Project/pan-cancer/Dataset/unZIP/GSE132465_GEO_processed_CRC_10X_raw_UMI_count_matrix.txt/GSE132465_GEO_processed_CRC_10X_raw_UMI_count_matrix.txt',
                 header = T,row.names = 1)
sce<-CreateSeuratObject(counts = data,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSE132465_CRC')

data<-read.table('D:/E-Project/pan-cancer/Dataset/unZIP/GSE141445_RAW/GSM4203181_data.matrix.txt/data.matrix.txt',header = T,
                 row.names = 1)

sce<-CreateSeuratObject(data,min.cells = 3,min.features = 200)
sce$orig.ident<-'GSE141445_PRAD'

data<-read.table('D:/E-Project/pan-cancer/Dataset/unZIP/GSE144236_cSCC_counts.txt/merge10pts_counts.txt',header = T,
                 row.names = 1)

sce<-CreateSeuratObject(data,min.cells = 3,min.features = 200)
sce$orig.ident<-'GSE144236_SCC'
library(stringr)
sce$orig.ident<-str_replace(sce$orig.ident,'P','GSE144236_SCC')


data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE152938_RAW/unzip/GSM4630027_pRCC/')
sce1<-CreateSeuratObject(counts = data,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSM4630027_RC')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE152938_RAW/unzip/GSM4630028_ccRCC1/')
sce2<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4630028_RC')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE152938_RAW/unzip/GSM4630029_ccRCC2/')
sce3<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4630029_RC')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE152938_RAW/unzip/GSM4630030_chRCC/')
sce4<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4630030_RC')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE152938_RAW/unzip/GSM4630031_Normal_kidney/')
sce5<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM4630031_RC_N')



data<-read.table('D:/E-Project/pan-cancer/Dataset/unZIP/GSE157703_RAW/GSM4773521_PCa1_gene_counts_matrix.txt/GSM4773521_PCa1_gene_counts_matrix.txt',header = T,
                 row.names = 1)
sce1<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                        project = 'GSM4773521_PRAD')
data<-read.table('D:/E-Project/pan-cancer/Dataset/unZIP/GSE157703_RAW/GSM4773522_PCa2_gene_counts_matrix.txt/GSM4773522_PCa2_gene_counts_matrix.txt',header = T,
                 row.names = 1)
sce2<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                        project = 'GSM4773522_PRAD')

sce<-merge(sce1,sce2)
sce<-JoinLayers(sce,assay = 'RNA')
sce<-HAR_rm_batch(sce,split.by = 'orig.ident')

data<-read.table('D:/E-Project/pan-cancer/Dataset/unZIP/GSE160269_UMI_matrix_Myeloid.txt/UMI_matrix_Myeloid.txt',header = T,
                 row.names = 1)
sce<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                         project = 'GSE160269_ESCA')


filelist<-list.files('D:/E-Project/pan-cancer/Dataset/unZIP/GSE154778_RAW/')
setwd('D:/E-Project/pan-cancer/Dataset/unZIP/GSE154778_RAW/')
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
  
 if(i==filelist[16]){
   sce<-JoinLayers(sce,assay = 'RNA')
   sce<-HAR_rm_batch(sce,split.by = 'orig.ident')
   return(sce)
 }
   
}


sce<-readRDS(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE162498_NSCLC_CD3_11tumors.Rds/GSE162498_NSCLC_CD3_11tumors.Rds')



data<-Read10X('D:/E-Project/pan-cancer/Dataset/unZIP/GSE166635_RAW/GSM5076749/')
sce1<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                        project = 'GSM5076749_LIHC')
data<-Read10X('D:/E-Project/pan-cancer/Dataset/unZIP/GSE166635_RAW/GSM5076750/')
sce2<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                        project = 'GSM5076750_LIHC')
sce<-merge(sce1,sce2)
sce<-JoinLayers(sce,assay = 'RNA')


data<-Read10X('D:/E-Project/pan-cancer/Dataset/unZIP/GSE168652_RAW/GSM5155196_Tumor/Tumor/')
sce<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                         project = 'GSM5155196_CESC')


data<-Read10X('D:/E-Project/pan-cancer/Dataset/unZIP/GSE171306_RAW/GSM5222644/')
sce1<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                         project = 'GSM5222644_KIRC')
data<-Read10X('D:/E-Project/pan-cancer/Dataset/unZIP/GSE171306_RAW/GSM5222645/')
sce2<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                         project = 'GSM5222645_KIRC')
sce<-merge(sce1,sce2)
sce<-JoinLayers(sce,assay = 'RNA')
dim(sce)


data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE124310_RAW/unzip/unzip/GSM3528764_MM-1.138N.filtered_gene_bc_matrices/filtered_gene_bc_matrices/GRCh38/')
sce1<-CreateSeuratObject(counts = data,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSM3528764_MM')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE124310_RAW/unzip/unzip/GSM3528767_MM-3.138N45P.filtered_gene_bc_matrices/filtered_gene_bc_matrices/GRCh38/')
sce2<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3528767_MM')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE124310_RAW/unzip/unzip/GSM3528769_MM-4.138N45P.filtered_gene_bc_matrices/filtered_gene_bc_matrices/GRCh38/')
sce3<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3528769_MM')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE124310_RAW/unzip/unzip/GSM3528771_MM-5.138N45P.filtered_gene_bc_matrices/filtered_gene_bc_matrices/GRCh38/')
sce4<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3528771_MM')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE124310_RAW/unzip/unzip/GSM3528773_MM-6.138N45P.filtered_gene_bc_matrices/filtered_gene_bc_matrices/GRCh38/')
sce5<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3528773_MM')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE124310_RAW/unzip/unzip/GSM3528777_MM-8.138N45P.filtered_gene_bc_matrices/filtered_gene_bc_matrices/GRCh38/')
sce6<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3528777_MM')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE124310_RAW/unzip/unzip/GSM3528775_MM-7.138N45P.filtered_gene_bc_matrices/filtered_gene_bc_matrices/GRCh38/')
sce7<-CreateSeuratObject(counts = data,
                        min.cells = 3,
                        min.features = 200,
                        project = 'GSM3528775_MM')

data<-readRDS(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE139555_all_integrated.rds/GSE139555_all_integrated.rds')

sce<-CreateSeuratObject(data,min.cells = 3,min.features = 200)
sce$orig.ident<-paste('GSE139555_Pancancer',sce$orig.ident,sep = '_')



filelist<-list.files('D:/E-Project/pan-cancer/Dataset/unZIP/GSE148071_RAW/exp/')
setwd('D:/E-Project/pan-cancer/Dataset/unZIP/GSE148071_RAW/exp/')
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
  
  if(i==filelist[42]){
    sce<-JoinLayers(sce,assay = 'RNA')
    sce<-HAR_rm_batch(sce,split.by = 'orig.ident')
    return(sce)
  }
  
}


data<-read.csv('D:/E-Project/pan-cancer/Dataset/unZIP/GSE150321_RAW/GSM4546857_LSCC01_DBEC_UMI.csv/GSM4546857_LSCC01_DBEC_UMI.csv',header = T)
sce1<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                         project = 'GSM4546857_LSCC')

data<-read.csv('D:/E-Project/pan-cancer/Dataset/unZIP/GSE150321_RAW/GSM4546858_LSCC02_DBEC_UMI.csv/',header = T,row.names = 1)
sce2<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                         project = 'GSM4546858_LSCC')

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE179795_RAW/GSM5434255/')

sce<-CreateSeuratObject(counts = data,min.cells = 3,min.features = 200
                        ,project = 'GSM5434255_HCC')
dim(sce)


filelist<-list.files('D:/E-Project/pan-cancer/Dataset/unZIP/GSE180286_RAW/exp/')
setwd('D:/E-Project/pan-cancer/Dataset/unZIP/GSE180286_RAW/exp/')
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
  
  if(i==filelist[15]){
    sce<-JoinLayers(sce,assay = 'RNA')
    sce<-HAR_rm_batch(sce,split.by = 'orig.ident')
    return(sce)
  }}



data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE150825_matrix.mtx/')

sce<-CreateSeuratObject(counts = data,min.cells = 3,min.features = 200
                        ,project = 'GSM5434255_HCC')


data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE151530_matrix.mtx/')

sce<-CreateSeuratObject(counts = data,min.cells = 3,min.features = 200
                        ,project = 'GSE151530_Livercancer')


data<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE153935_TLDS_AllCells.txt/GSE153935_TLDS_AllCells.txt',
                 header = T,row.names = 1)
sce<-CreateSeuratObject(counts = data,min.cells = 3,min.features = 200
                        )




filelist<-list.files('D:/E-Project/pan-cancer/Dataset/unZIP/GSE156632_RAW/csv/')
setwd('D:/E-Project/pan-cancer/Dataset/unZIP/GSE156632_RAW/csv/')
setwd('D:/E-Project/pan-cancer/LUAD-Scissor-tutorial')
for (i in filelist) {
  #getwd()
  data<-read.csv(file = i,header = T,row.names = 1)
  k<-!duplicated(data$Symbol)
  data<-data[k,]
  rownames(data)<-data$Symbol
  data<-data[,-1]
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
  }}



data<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE158291_RAW/GSM4796528_male-WTA_Expression_Data.st.txt/male-WTA_Expression_Data.st.txt',row.names = 1,header = T)
sce1<-CreateSeuratObject(counts = data,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSM4796528_THCA')
data<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE158291_RAW/GSM4796529_female-WTA_Expression_Data.st.txt/female-WTA_Expression_Data.st.txt',row.names = 1,header = T)
sce2<-CreateSeuratObject(counts = data,
                         min.cells = 3,
                         min.features = 200,
                         project = 'GSM4796529_THCA')


sce<-readRDS(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE159251_RAW/GSM4824347_K409_Blood.rds/GSM4824347_K409_Blood.rds')




filelist<-list.files('D:/E-Project/pan-cancer/Dataset/unZIP/GSE159251_RAW/rds/')
setwd('D:/E-Project/pan-cancer/Dataset/unZIP/GSE159251_RAW/rds/')
#setwd('D:/E-Project/pan-cancer/LUAD-Scissor-tutorial')
for (i in filelist) {
  #getwd()
  #data<-read.table(file = i,header = T,row.names = 1)
  sce1<-readRDS(file = i)
  if(i==filelist[1])
    sce<-sce1
  if(i!=filelist[1])
    sce<-merge(sce,sce1)
  
  if(i==filelist[7]){
    sce<-JoinLayers(sce,assay = 'RNA')
    sce<-HAR_rm_batch(sce,split.by = 'orig.ident')
    return(sce)
  }}



filelist<-list.files('D:/E-Project/pan-cancer/Dataset/unZIP/GSE162025_RAW/csv/')
setwd('D:/E-Project/pan-cancer/Dataset/unZIP/GSE162025_RAW/csv/')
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
  
  if(i==filelist[20]){
    sce<-JoinLayers(sce,assay = 'RNA')
    sce<-HAR_rm_batch(sce,split.by = 'orig.ident')
    return(sce)
  }}




x<-substr(i,12,200)
i<-paste(i,x,'filtered_feature_bc_matrix',sep = '/')
i
filelist<-list.files('D:/E-Project/pan-cancer/Dataset/unZIP/GSE155698_RAW/tar/')
setwd('D:/E-Project/pan-cancer/Dataset/unZIP/GSE155698_RAW/tar/')
#setwd('D:/E-Project/pan-cancer/LUAD-Scissor-tutorial')
for (i in filelist) {
  #getwd()
  y<-i
  x<-substr(i,12,200)
  i<-paste(i,x,'filtered_feature_bc_matrix',sep = '/')
  data<-Read10X(data.dir = i)
  sce1<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                           project = y)
  if(y==filelist[1])
    sce<-sce1
  if(y!=filelist[1])
    sce<-merge(sce,sce1)
  
  if(y==filelist[40]){
    sce<-JoinLayers(sce,assay = 'RNA')
    sce<-HAR_rm_batch(sce,split.by = 'orig.ident')
    return(sce)
  }
  
}


sce<-load(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/E-MTAB-6149/AllSamplesCelllview.RData')

sce<-CreateSeuratObject(log2cpm,min.cells = 3,min.features = 200,project = 'E-MTAB-6149')

sce$orig.ident<-rownames(sce@meta.data)
library(stringr)
sce$orig.ident<-substr(sce$orig.ident,18,22)
table(sce$orig.ident)
sce$orig.ident<-paste('GSE118056_MCC',sep = '_',sce$orig.ident)
table(sce$orig.ident)


filelist<-list.files('D:/E-Project/pan-cancer/Dataset/unZIP//tsv/')
setwd('D:/E-Project/pan-cancer/Dataset/unZIP/GSE127465_RAW/tsv/')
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
  
  if(i==filelist[26]){
    sce<-JoinLayers(sce,assay = 'RNA')
    sce<-HAR_rm_batch(sce,split.by = 'orig.ident')
    return(sce)
  }}




filelist<-list.files('D:/E-Project/pan-cancer/Dataset/unZIP/GSE145328_RAW/MTX/')
setwd('D:/E-Project/pan-cancer/Dataset/unZIP/GSE145328_RAW/MTX/')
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
  
  if(i==filelist[4]){
    sce<-JoinLayers(sce,assay = 'RNA')
    sce<-HAR_rm_batch(sce,split.by = 'orig.ident')
    return(sce)
  }}

