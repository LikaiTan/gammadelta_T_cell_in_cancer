# sepsis Sc-RNA-seq analysis 

library(Seurat)
library(ggplot2)
library(dplyr)
library(patchwork)
library(SeuratDisk)
library(SeuratData)
library(purrr)
library(tibble)
library(ggrastr)
library(ggrepel)
library(xlsx)
library(stringr)
library(magrittr)
library(Nebulosa)
source("~/Sepsis_batch2/UKEscripts/funcs.r")
file.edit("~/Sepsis_batch2/UKEscripts/funcs.r")
setwd( "/home/yijun/Documents/bioMed/Papers/singleCellNSCLC/")
dir.create("figs")




 # Read data
counts <- readMM("/home/yijun/Documents/bioMed/Papers/singleCellNSCLC/GSE243013_NSCLC_immune_scRNA_counts.mtx")
dim(counts)
# Load barcodes (skip first row)
barcodes <- read.csv("/home/yijun/Documents/bioMed/Papers/singleCellNSCLC/GSE243013_barcodes.csv", header = TRUE)
barcodes$barcode

TCRs <-  read.csv("/home/yijun/Documents/bioMed/Papers/singleCellNSCLC/GSE243013_T_with_TCR_annotation.csv", header = TRUE)

TCRs %<>% `rownames<-`(.$cellID)

TCRs$TRA_v_gene %>%  table()

TCRs$withTCR <-  "yes"


barcodes <- barcodes$barcode

dim(counts)

metadata <-  read.csv('/home/yijun/Documents/bioMed/Papers/singleCellNSCLC/GSE243013_NSCLC_immune_scRNA_metadata.csv', header = TRUE)

dim(metadata)
rownames(metadata) <- metadata$cellID 
# Load genes (skip first row)
genes <- read.csv("/home/yijun/Documents/bioMed/Papers/singleCellNSCLC/GSE243013_genes.csv", header = TRUE)


genes <- genes$geneSymbol

length(genes)
# q: please write the code to generating a Seurat object using counts barcodes and genes above?

dim(counts)  # check dimensions
barcodes
nrow(counts)
rownames(counts) <- barcodes$barcode  # assuming first column is gene symbol/ID
colnames(counts) <-genes$geneSymbol
ncol(counts)
    
# q: please write the code to generating a Seurat object using counts barcodes and genes above?


seurat_obj <- CreateSeuratObject(counts = t(counts), meta.data = metadata,
                                 
                                 project = "NSCLC_scRNA", min.cells = 200, min.features = 600)

colnames(seurat_obj)
rm(counts)


# filter for T cells  -----------------------------------------------------




seurat_obj %<>% subset(major_cell_type=="T/NK cell")
dim(seurat_obj)



seurat_obj <- NormalizeData(seurat_obj, normalization.method = "LogNormalize", scale.factor = 10000)

dim(seurat_obj)


save(seurat_obj, file = "GSE243013_NSCLC_TNK_cells_seuratobj.RData")

# extract gdT cells  ------------------------------------------------------


CD3list <- list(c("CD3D", "CD3E", "CD3G"))

TRDlist <- list(c("TRDV1", "TRDV2", "TRDV3", "TRDV4", 'TRDC'))

TRABlist <- list(
  grep("^TRAV|^TRBV|TRBC1|TRBC2|^TRAC", rownames(seurat_obj), value = T)
  
)


TRDVlist <- list(
  grep("^TR", rownames(seurat_obj), value = T) %>% grep("DV", ., value = T)
  
)
TRDVlist
TRABlist

Feature_rast(gdTcells_GSE243013_NSCLC, TRDVlist[[1]])


seurat_obj  %<>% AddModuleScore(features = CD3list, name = "CD3_score")

seurat_obj  %<>% AddModuleScore(features = TRDlist, name = "TRD_score")
seurat_obj  %<>% AddModuleScore(features = TRABlist, name = "TRAB_score")

# keep T cells only
seurat_obj %<>% subset(CD3_score1 > 0)

# seurat_obj$sub_cell_type <-  seurat_obj$sub_cell_type.x

seurat_obj$sub_cell_type  <-  seurat_obj$sub_cell_type.x 
seurat_obj@meta.data %<>% mutate(majortypes = case_when( str_detect(sub_cell_type, "gdT") ~ "gdT",
                                                         str_detect(sub_cell_type, "CD8") ~ "CD8T",
                                                         str_detect(sub_cell_type, "CD4") ~ "CD4T",
                                                         
                                                         TRUE ~ "NK/ILC"
)) 

vioscore_celltype <-  ViolinPlot(seurat_obj, group.by =   "sub_cell_type", g= c("CD3_score1", "TRD_score1","TRAB_score1"),
           x.angle = 90, colors = ggplotColours(60), sz = 0.1, ncol = 1  ) %T>%  print()

seurat_obj@meta.data %<>% left_join(TCRs, by = c('cellID'), suffix = c("", "")) %>% `rownames<-`(.$cellID)
vioscore_celltype

vioscore_withTCR<-  ViolinPlot(seurat_obj, group.by =   "withTCR", g= c("CD3_score1", "TRD_score1","TRAB_score1"), box = T,
           x.angle = 90, colors = ggplotColours(60), sz = 0.1, ncol = 3  ) %T>%  print()

ViolinPlot(seurat_obj, group.by =   "majortypes", g= c("CD3D", "CD3E","CD3G"), box = T,
           x.angle = 90, colors = ggplotColours(60), sz = 0.1, ncol = 3  ) 


TRAB_TRD <- ( Feature_rast(seurat_obj, d1 = "TRAB_score1", d2 = "TRD_score1", sz = 0.4, 
                           othertheme = list( geom_hline(yintercept = 0.25, linewidth = 0.5, linetype = "dashed"),
                                              geom_vline(xintercept = 0.01, linewidth = 0.5,linetype = "dashed")),
             noaxis = F, axis.number = T, do.label = F, g = c("majortypes", "withTCR"),  navalue = "lightgrey") 
              
             )%T>% print()

Feature_rast(seurat_obj, d1 = "CD3_score1", d2 = "TRD_score1", sz = 0.4, 
             othertheme = list( geom_hline(yintercept = 0.25, linewidth = 0.5, linetype = "dashed"),
                                geom_vline(xintercept = -0.018, linewidth = 0.5,linetype = "dashed")),
             noaxis = F, axis.number = T, do.label = F, g = c("withTCR"), facets = "majortypes",  navalue = "lightgrey") 


Feature_rast(seurat_obj, d1 = "TRAB_score1", d2 = "TRD_score1", sz = 0.4, 
             othertheme = list( geom_hline(yintercept = 0.4, linewidth = 0.5, linetype = "dashed"),
                                geom_vline(xintercept = 0, linewidth = 0.5,linetype = "dashed")),
             noaxis = F, axis.number = T, do.label = F,
             g = c("TRDV1", "TRDV2", "TRDV3","FCGR3A", "NCAM1" ), 
             navalue = "lightgrey") 



# infer gdT cells 
seurat_obj@meta.data   %<>% mutate(gdTcells_infered = case_when( 
  TRAB_score1 <= 0.02 & TRD_score1 >=  0.3 & is.na(withTCR) ~ "gdT", TRUE ~ "nongdT"
))

gdTcells_infer <- ( Feature_rast(seurat_obj, d1 = "TRAB_score1", d2 = "TRD_score1", sz = 0.4, 
                           othertheme = list( geom_hline(yintercept = 0.3, linewidth = 0.5, linetype = "dashed"),
                                              geom_vline(xintercept = 0.02, linewidth = 0.5,linetype = "dashed")),
                           noaxis = F, axis.number = T, do.label = F, g = c("gdTcells_infered"),  colorset = umap.colors[c(3,15)] ) 
              
)%T>% print()

seurat_obj$sampleID.x
seurat_obj@meta.data %>%  filter(CD3_score1 >0 & TRD_score1 > 0.3 & majortypes == "NK/ILC")

Feature_rast(seurat_obj, d1 = "TRAB_score1", d2 = "TRD_score1", sz = 0.4, g = c("TRGV9", "TRDV2", "TRDV1", "TRDV3"), noaxis = F, axis.number = T)

Feature_rast(seurat_obj, d1 = "CD3_score1", d2 = "TRD_score1", sz = 0.4, g = c("TRDV1"), noaxis = F, axis.number = T, facets = "majortypes")


ViolinPlot(seurat_obj, group.by =   "majortypes", g= c("CD3_score1", "TRD_score1","TRAB_score1"), colors = umap.colors,
           x.angle = 90, sz = 0.1, ncol = 1  ) %T>%  print()


table(seurat_obj$sub_cell_type.x, seurat_obj$gdTcells_infered ) 

gdTcells_GSE243013_NSCLC <- subset(seurat_obj,   gdTcells_infered == "gdT") 
gdTcells_GSE243013_NSCLC <-  subset(gdTcells_GSE243013_NSCLC,
                                    majortypes  != "NK/ILC")
saveRDS(gdTcells_GSE243013_NSCLC, "gdTcells_GSE243013_NSCLC.rds")
saveRDS(seurat_obj, "GSE243013_T_cells.rds")


dim(gdTcells_GSE243013_NSCLC)





# re-cluster gdT cells ----------------------------------------------------
gdTcells_GSE243013_NSCLC$sampleID.x

gdTcells_GSE243013_NSCLC[["percent.mt"]] <- PercentageFeatureSet(gdTcells_GSE243013_NSCLC, pattern = "^MT-")
gdTcells_GSE243013_NSCLC[["percent.ribo"]] <- PercentageFeatureSet(gdTcells_GSE243013_NSCLC, pattern = "^RP[SL]")

ViolinPlot(gdTcells_GSE243013_NSCLC,g = c("nCount_RNA", "nFeature_RNA", "percent.mt", "percent.ribo"), colors = umap.colors, sz = 0.1  )

# QC, no cells need to be filtered out

Feature_rast(gdTcells_GSE243013_NSCLC, sz = 0.4, d1 = "nCount_RNA", d2 = "nFeature_RNA",
             g = c("percent.mt"), ncol = 2, noaxis = F, axis.number = T)+
  xlim(0, 20000)+ ylim(0, 6000)



gdTcells_GSE243013_NSCLC <- FindVariableFeatures(gdTcells_GSE243013_NSCLC, selection.method = "vst", nfeatures = 2500, verbose = FALSE)

var_genes <- VariableFeatures(gdTcells_GSE243013_NSCLC) %>% 
  str_subset("^(MT|RP[SL]|HIST|^AC|^AL|^AF|AS1|^AP0|^TRA|^TRB|^IG)", negate = TRUE) %T>% print()

gdTcells_GSE243013_NSCLC <- ScaleData(gdTcells_GSE243013_NSCLC, 
                                      vars.to.regress = c("percent.mt", "nFeature_RNA", "gender"), verbose = FALSE)
gdTcells_GSE243013_NSCLC$nFeature_RNA 

gdTcells_GSE243013_NSCLC

gdTcells_GSE243013_NSCLC <- RunPCA(gdTcells_GSE243013_NSCLC, features = var_genes, verbose = FALSE, npcs = 100)
ElbowPlot(gdTcells_GSE243013_NSCLC, ndims = 100) 
multicores()

# q: do jackstraw plot to select PCs
gdTcells_GSE243013_NSCLC <- JackStraw(gdTcells_GSE243013_NSCLC, num.replicate = 100, dims = 80)
# ScoreJackStraw(sepsis_2, dims = 1:100) %>% 
#   ggplot(aes(x = dims, y = score)) + 
#   geom_point() + 
#   geom_line() + 
#   labs(title = "Jackstraw scores for Sepsis Batch2 PCA") +
#   theme_minimal()
gdTcells_GSE243013_NSCLC <- ScoreJackStraw(gdTcells_GSE243013_NSCLC, dims = 1:80) 
JackStrawPlot(gdTcells_GSE243013_NSCLC, 1:80) + 
  geom_vline(xintercept = 20, linetype = "dashed", color = "red") +
  labs(title = "Jackstraw plot for gdT NSCLC")
  

gdTcells_GSE243013_NSCLC <- RunUMAP(gdTcells_GSE243013_NSCLC, dims = 1:47, verbose = FALSE, reduction.key = "UMAP_") %>% 
  FindNeighbors(dims = 1:47, verbose = FALSE) %>% 
  FindClusters(resolution = 0.7, verbose = FALSE)


Feature_rast(gdTcells_GSE243013_NSCLC)



Feature_rast(gdTcells_GSE243013_NSCLC, sz = 0.4,
             g = c( "TRGV9", "TRDV1", 'TRDV2',  "TRDV3", "CD4", "CD3_score1", "pathological_response"), 
             ncol = 2, noaxis = F, axis.number = T)

# type3 core
Feature_density(gdTcells_GSE243013_NSCLC, c("CCR6", 'DPP4', "KLRB1", "IL17A",  "IL17F", "RORC", "AREG", "TRDV2", "TRGV9", "IL22"), sz = 0.4, noaxis = F, axis.number = T)

Feature_density(gdTcells_GSE243013_NSCLC, c("CCR6", 'DPP4', "KLRB1", "IL7R",  "IL17F", "RORC", "RORA", "TRDV2", "TRGV9", "pathological_response"), sz = 0.4, noaxis = F, axis.number = T)
  
Feature_rast(gdTcells_GSE243013_NSCLC, c("ITGAE", 'ITGA1', "KLRG1", "GZMB", "IFNG", "TNF", "AREG", "CCR6", "RORC", "pathological_response"), sz = 0.4, noaxis = F, axis.number = T)
Feature_rast(gdTcells_GSE243013_NSCLC, "pathological_response")
Feature_rast(gdTcells_GSE243013_NSCLC, "sub_cell_type.x")

Feature_rast(gdTcells_GSE243013_NSCLC, c("ident"), facets = "pathological_response", sz = 0.2)

TRGs <-  grep("^TRGV", rownames(gdTcells_GSE243013_NSCLC), value = T)
TRGs
gdTcells_GSE243013_NSCLC@meta.data

gdTcells_GSE243013_NSCLC$RNA_snn_res.0.5

gdTcells_GSE243013_NSCLC$sub_cell_type %>% unique()

gdTcells_GSE243013_NSCLC$pathological_response_rate

gdTcells_GSE243013_NSCLC@meta.data
Feature_rast(gdTcells_GSE243013_NSCLC, "sampleID.x", colorset = "gg")
saveRDS(gdTcells_GSE243013_NSCLC)


gdTcells_GSE243013_NSCLC$sampleID.x %>%  unique


ViolinPlot(gdTcells_GSE243013_NSCLC, "CTLA4", group.by = "pathological_response", box = T, colors = umap.colors)


ClusterCompare(gdTcells_GSE243013_NSCLC, group.by = "pathological_response", 
               id1 = "pCR", id2 = "non-MPR", 
            min.pct = 0.1) 
