library(harmony)
library(Seurat)
library(stringr)
data<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/Blood_All_blood_tumor_scale.txt/GSE145281_blood_tumor_All_scale.txt',
                 header = T,row.names = 1)
sce<-CreateSeuratObject(data,min.cells = 3,min.features = 200)
sce$orig.ident1<-merge('GSE145281',sce$orig.ident)
sce$orig.ident<-str_replace(sce$orig.ident,'Blood','GSE145281_RC_B')
sce$orig.ident<-str_replace(sce$orig.ident,'Tumor','GSE145281_RC')
table(sce$orig.ident)

data<-read.table(file = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE150766_RAW/',
                 header = T,row.names = 1)


sce$orig.ident<-str_replace(sce$orig.ident,'N','GSE150430_NPC_N')
sce$orig.ident<-str_replace(sce$orig.ident,'P','GSE150430_NPC')
table(sce$orig.ident)

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE150766_RAW/')
sce<-CreateSeuratObject(data,min.cells = 3,min.features = 200)
dim(sce)

sce$orig.ident<-'GSE150766_SCLC'

data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE154600_RAW/GSM4675273/')
sce1<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                        project = 'GSM4675273_OV')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE154600_RAW/GSM4675274/')
sce2<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                        project = 'GSM4675274_OV')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE154600_RAW/GSM4675275/')
sce3<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                        project = 'GSM4675275_OV')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE154600_RAW/GSM4675276/')
sce4<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                        project = 'GSM4675276_OV')
data<-Read10X(data.dir = 'D:/E-Project/pan-cancer/Dataset/unZIP/GSE154600_RAW/GSM4675277/')
sce5<-CreateSeuratObject(data,min.cells = 3,min.features = 200,
                        project = 'GSM4675277_OV')


