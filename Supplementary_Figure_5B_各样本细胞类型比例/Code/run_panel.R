# Inputs: a directory of six count matrices, an annotated Seurat RDS and an empty output directory.
suppressPackageStartupMessages({library(Seurat);library(ggplot2)})
args <- commandArgs(TRUE)
if(length(args)!=3L) stop("Usage: Rscript run_panel.R SIX_LIBRARY_DIR ANNOTATED_RDS EMPTY_OUTPUT_DIR")
code_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=",commandArgs(),value=TRUE)[1])))
library_root <- normalizePath(args[1], mustWork=TRUE); reference_path <- normalizePath(args[2], mustWork=TRUE); out <- args[3]
if(dir.exists(out) && length(list.files(out))) stop("Use a fresh output directory.")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"environment.txt"))
samples <- c("C1","C2","C3","T1","T2","T3")
locations <- setNames(file.path(library_root,samples), samples)
for (d in locations) stopifnot(all(file.exists(file.path(d,c("matrix.mtx.gz","features.tsv.gz","barcodes.tsv.gz")))))
set.seed(42)
counts <- Read10X(data.dir=locations)
barcode_counts <- table(sub("_.*","",colnames(counts)))
stopifnot(setequal(names(barcode_counts),samples), !anyDuplicated(colnames(counts)))
options(Seurat.object.assay.version="v3")
x <- CreateSeuratObject(counts, min.features=200, min.cells=3)
rm(counts); invisible(gc())
stopifnot(inherits(x[["RNA"]],"Assay"))
x[["percent.mt"]] <- PercentageFeatureSet(x,pattern="^mt-")
x <- subset(x,subset=nFeature_RNA>200 & nFeature_RNA<8000 & percent.mt<15)
write.csv(data.frame(sample=samples,input_barcodes=as.integer(barcode_counts[samples]),post_qc=as.integer(table(x$orig.ident)[samples])),file.path(out,"qc.csv"),row.names=FALSE)
message("Post-QC cells: ",ncol(x))
ref <- readRDS(reference_path)
xcounts <- LayerData(x,assay="RNA",layer="counts"); rcounts <- LayerData(ref,assay="RNA",layer="counts")
stopifnot(setequal(colnames(xcounts),colnames(rcounts)),setequal(rownames(xcounts),rownames(rcounts)))
# Compare sparse counts in batches to avoid densification and control peak memory.
for(ix in split(seq_len(ncol(xcounts)),ceiling(seq_len(ncol(xcounts))/1000))){
 cols <- colnames(xcounts)[ix]
 stopifnot(Matrix::nnzero(xcounts[,ix,drop=FALSE]-rcounts[rownames(xcounts),cols,drop=FALSE])==0)
}
reference_classes <- setNames(as.character(ref$ALLTYPE),Cells(ref))
rm(ref,xcounts,rcounts);invisible(gc())
source(file.path(code_dir,"s5b_plot.R"))
stopifnot(!anyNA(reference_classes[Cells(x)]))
dt <- as.data.frame(table(sample=sub("_.*","",Cells(x)), celltype=unname(reference_classes[Cells(x)])))
names(dt)[3] <- "count"
dt$denominator <- ave(dt$count,dt$sample,FUN=sum)
dt$percent <- 100 * dt$count / dt$denominator
write.csv(dt,file.path(out,"S5B_all_six.csv"),row.names=FALSE)
composition <- s5b_plot(dt$sample,dt$celltype,dt$count,dt$denominator)
save_s5b(composition,file.path(out,"S5B_from_10x.pdf"))
save_s5b(composition,file.path(out,"S5B_from_10x.png"))
