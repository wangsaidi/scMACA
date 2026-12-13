# Call the pinned scMC implementation in a local compatibility environment.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==4L)
input <- args[1]
out <- args[2]
source_file <- args[3]
seed <- as.integer(args[4])
stopifnot(seed %in% c(1L,18L))
options(Seurat.object.assay.version="v3", future.globals.maxSize=10*1024^3, warn=1)
suppressPackageStartupMessages({library(Seurat); library(scMC); library(Matrix)})
stopifnot(packageVersion("scMC")=="1.0.0")
writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"))
ids <- read.csv(file.path(input,"rows.csv"),stringsAsFactors=FALSE)
blocks <- read.csv(file.path(input,"blocks.csv"),stringsAsFactors=FALSE)
stopifnot(!anyDuplicated(ids$uid), sum(blocks$n)==nrow(ids))
set.seed(seed)
objects <- lapply(seq_len(nrow(blocks)),function(i) {
    b <- blocks$block[i]
    counts <- as(readMM(file.path(input,paste0(b,".mtx"))),"CsparseMatrix")*1.0
    stopifnot(nrow(counts)==blocks$genes[i], ncol(counts)==blocks$n[i],
              sum(counts)==blocks$umis[i], all(counts@x>=0), all(counts@x==floor(counts@x)),
              all(Matrix::colSums(counts)>0))
    rownames(counts) <- paste0("G",seq_len(nrow(counts)))
    colnames(counts) <- ids$uid[ids$block==b]
    obj <- CreateSeuratObject(counts)
    obj <- NormalizeData(obj,verbose=FALSE)
    obj <- FindVariableFeatures(obj,verbose=FALSE)
    ScaleData(obj,verbose=FALSE)
})
sc <- new.env(parent=asNamespace("scMC"))
sc$GetAssayData <- function(object,assay,slot) {
    stopifnot(slot=="data",inherits(object[[assay]],"Assay"))
    x <- SeuratObject::GetAssayData(object=object,assay=assay,layer=slot)
    stopifnot(identical(x,methods::slot(object[[assay]],"data")))
    x
}
sys.source(source_file,envir=sc)
logfile <- file.path(out,"leiden.tsv")
writeLines("seed\tresolution",logfile)
options(checked_seed=seed,leiden_log=logfile)
trace("RunLeiden",where=asNamespace("Seurat"),print=FALSE,tracer=quote({
    stopifnot(as.integer(random.seed)==getOption("checked_seed"))
    cat(random.seed,"\t",resolution.parameter,"\n",file=getOption("leiden_log"),append=TRUE,sep="")
}))
objects <- sc$identifyNeighbors(objects,nDims.pca=40,nDims.knn=40,k.param=20,prune.SNN=1/15)
objects <- sc$identifyClusters(objects,method="matrix",algorithm=4,clustering.method="hierarchical",
                             graph.name="RNA_snn",random.seed=seed)
calls <- read.delim(logfile)
stopifnot(nrow(calls)==10*nrow(blocks),all(calls$seed==seed))
features <- sc$identifyIntegrationFeatures(objects,selection.method="vst",nfeatures=2000,
                                         mean.cutoff=c(.01,5),dispersion.cutoff=c(.25,Inf))
stopifnot(length(features)==2000)
writeLines(features,file.path(out,"features.txt"))
objects <- sc$identifyConfidentCells(objects,features,quantile.cutoff=.75,assay="RNA")
stopifnot(all(sapply(objects,function(o)length(Misc(o,slot="confident.cells")))>0))
objects <- sc$identifyMarkers(objects,features=NULL,test.use="wilcox",only.pos=TRUE,
                             min.pct=.25,logfc.threshold=.25)
mat <- sc$learnTechnicalVariation(objects,features,similarity.cutoff=.6,assay="RNA")
joint <- merge(x=objects[[1]],y=objects[-1],add.cell.ids=NULL)
VariableFeatures(joint) <- features
stopifnot(identical(VariableFeatures(joint),features))
X <- scale(t(as.matrix(mat$X)),center=TRUE,scale=FALSE)
Y <- scale(mat$Y,center=TRUE,scale=FALSE)
D <- as.matrix(sc$GetAssayData(joint,"RNA","data")[features,])
stopifnot(nrow(X)==nrow(Y),ncol(X)==nrow(D),!anyDuplicated(colnames(D)),setequal(colnames(D),ids$uid))
writeLines(colnames(D),file.path(out,"order.txt"))
writeLines(as.character(c(nrow(X),ncol(X),ncol(Y),ncol(D))),file.path(out,"shape.txt"))
for (name in c("X","Y","D")) {
    writeBin(as.double(get(name)),file.path(out,paste0(name,".bin")),size=8,endian="little")
}
