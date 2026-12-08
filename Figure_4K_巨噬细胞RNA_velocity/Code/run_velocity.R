# Six-library, two-condition RNA velocity analysis.
suppressPackageStartupMessages({library(Seurat);library(velocyto.R);library(Matrix);library(glue)})
args <- commandArgs(trailingOnly=TRUE)
if (!length(args) %in% 3:5) {
  stop("Usage: Rscript run_velocity.R LOOM_DIR ANNOTATED_RDS EMPTY_OUTPUT_DIR [strict|historical] [cores]")
}
code_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=",commandArgs(),value=TRUE)[1])))
loom_dir <- normalizePath(args[1], mustWork=TRUE)
annotated_rds <- normalizePath(args[2], mustWork=TRUE)
outdir <- args[3]
policy <- if (length(args)>=4L) match.arg(args[4],c("strict","historical")) else "strict"
cores <- if (length(args)==5L) as.integer(args[5]) else 2L
stopifnot(!is.na(cores),cores>=1)
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
stopifnot(!length(list.files(outdir,all.files=TRUE,no..=TRUE)))
set.seed(2025)
seu <- readRDS(annotated_rds)
idents_col <- "celltype"; group_col <- "group"
Idents(seu) <- idents_col
sample_names <- as.character(seu$old.ident)
stopifnot(all(sample_names %in% c("C1","C2","C3","T1","T2","T3")))
seu$group <- factor(ifelse(startsWith(sample_names,"C"),"Control","1A4_Antibody"),
                    levels=c("Control","1A4_Antibody"))
cells <- Cells(seu); emb_umap <- Embeddings(seu,"umap")[cells,,drop=FALSE]
barcode <- function(x) sub("\\.1$","",sub("-1$","", sub("x$","",sub("^.*[:_]","",x))))
sample_id <- function(x) sub("[:_].*$","",x)
cb <- barcode(cells); cell_key <- paste(sample_names,cb,sep="|")
stopifnot(!anyDuplicated(cell_key),identical(sample_names,sample_id(cells)))
dup <- duplicated(cb) | duplicated(cb,fromLast=TRUE)
files <- list.files(loom_dir,"\\.loom$",full.names=TRUE,recursive=TRUE)
stopifnot(length(files)==6L)
parts <- lapply(files,function(file){
  h <- hdf5r::H5File$new(file,"r"); on.exit(h$close_all())
  ids <- h[["col_attrs/CellID"]][]
  genes <- h[["row_attrs/Gene"]][]
  sid <- tools::file_path_sans_ext(basename(file))
  stopifnot(all(sample_id(ids)==sid),!anyDuplicated(ids))
  bc <- barcode(ids)
  m <- match(paste(sid,bc,sep="|"),cell_key)
  if(policy=="historical"){
    guesses <- match(bc,cb)
    add <- is.na(m) & !is.na(guesses) & !dup[guesses]
    m[add] <- guesses[add]
  }
  ix <- which(!is.na(m)); ix <- ix[!duplicated(m[ix])]
  stopifnot(length(ix)>0)
  message(sid," mapped=",length(ix)," cross_sample=",sum(sample_names[m[ix]]!=sid))
  read_layer <- function(name){
    layer <- h[[paste0("layers/",name)]]
    # Reading contiguous column blocks avoids materializing any full dense loom layer.
    # HDF5r presents cell as the first dimension for these loom files.
    blocks <- split(ix,(ix-1L)%/%512L)
    mat <- lapply(blocks,function(rows){
      first <- min(rows); last <- max(rows)
      counts <- layer[first:last, ,drop=FALSE]
      as(t(counts[rows-first+1L,,drop=FALSE]),"dgCMatrix")
    })
    merged <- Reduce(Matrix::cbind2,mat)
    dimnames(merged) <- list(genes,cells[m[ix]])
    merged
  }
  list(spliced=read_layer("spliced"),unspliced=read_layer("unspliced"))
})
combine <- function(layer){
  mats <- lapply(parts,`[[`,layer)
  stopifnot(all(vapply(mats,function(m)identical(rownames(m),rownames(mats[[1]])),logical(1))))
  # The archived merge used character indexing over a union of gene symbols.
  # Duplicates therefore use the first occurrence of that symbol in each loom.
  genes <- unique(rownames(mats[[1]]))
  mats <- lapply(mats,function(m)m[genes,,drop=FALSE])
  merged <- Reduce(Matrix::cbind2,mats)
  stopifnot(all(cells %in% colnames(merged)))
  merged[,cells,drop=FALSE]
}
em <- combine("spliced"); nu <- combine("unspliced")
rm(parts);invisible(gc())
for(g in sort(unique(as.character(seu$group)))){
  sel <- cells[as.character(seu$group)==g]
  cl <- Idents(seu)[sel]
  e <- filter.genes.by.cluster.expression(em[,sel,drop=FALSE],cl,min.max.cluster.average=.05)
  n <- filter.genes.by.cluster.expression(nu[,sel,drop=FALSE],cl,min.max.cluster.average=.02)
  fit <- gene.relative.velocity.estimates(emat=e,nmat=n,deltaT=1,kCells=30,fit.quantile=.02,
                                          n.cores=cores,cell.emb=emb_umap[sel,,drop=FALSE])
  saveRDS(fit,file.path(outdir,paste0("velocity_rvel_group_",g,".rds")))
}
source(file.path(code_dir, "plot_velocity.R"), local=environment())
writeLines(capture.output(sessionInfo()),file.path(outdir,"sessionInfo.txt"))
