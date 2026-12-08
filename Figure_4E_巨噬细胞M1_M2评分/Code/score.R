#!/usr/bin/env Rscript
# Figure 4E macrophage reanalysis / Figure 4E 巨噬细胞的独立重分析
# Inputs: the complete annotated Seurat object and its final macrophage object,
# both with integer RNA counts; a mouse signature TSV with columns module, gene.
# Optional final manifest: cell_id, sample. The default uses final-object metadata.
# The published reconstruction explicitly compares the two archived cell selections.
args <- commandArgs(TRUE)
usage <- paste(
    "Usage: Rscript score.R WHOLE.rds FINAL_MACROPHAGE.rds GENES.tsv NEW_OUTDIR [FINAL_CELLS.tsv]",
    "GENES.tsv has columns module and gene; the filename stem labels the signature.",
    "输入带 RNA counts 的两个 Seurat 对象和小鼠基因集；可选终版细胞清单。",
    sep="\n"
)
if (identical(args, "--help")) {
    cat(usage, "\n")
    quit(status=0L)
}
if (!(length(args) %in% 4:5)) stop(usage,call.=FALSE)
suppressPackageStartupMessages(library(Seurat))
whole_file <- args[1]
final_file <- args[2]
genes_file <- args[3]
root <- args[4]
sig <- tools::file_path_sans_ext(basename(genes_file))
if (dir.exists(root) && length(list.files(root,all.files=TRUE,no..=TRUE))>0L) {
    stop("Use a new or empty output directory: ",root)
}
genes <- read.delim(genes_file,stringsAsFactors=FALSE)
object_final <- readRDS(final_file)
final <- if (length(args)==5L) {
    read.delim(args[5], stringsAsFactors=FALSE)
} else {
    data.frame(cell_id=colnames(object_final),sample=as.character(object_final[[]]$orig.ident))
}
stopifnot(all(c("cell_id","sample") %in% names(final)),!anyDuplicated(final$cell_id))
libs <- c("C1","C2","C3","T1","T2","T3")
stopifnot(identical(names(genes),c("module","gene")),!anyDuplicated(genes),setequal(genes$module,c("M1","M2")),nrow(final)==6127L)
dir.create(root,showWarnings=FALSE,recursive=TRUE)
tsv <- function(x,path) write.table(x,path,sep="\t",quote=FALSE,row.names=FALSE)
met <- c("M1","M2","signed_quotient")
whole <- readRDS(whole_file)
meta <- whole[[]]
ids_parent <- rownames(meta)[meta$ALLTYPE=="Macrophage"]
ids_final <- final$cell_id
stopifnot(ncol(whole)==71027L,length(ids_parent)==8368L,all(ids_final %in% ids_parent),
          all(meta[ids_final,"orig.ident"]==final$sample),setequal(as.character(meta$orig.ident),libs))
score <- function(obj,bg) {
    DefaultAssay(obj) <- "RNA"
    obj <- NormalizeData(obj,assay="RNA",normalization.method="LogNormalize",scale.factor=10000,verbose=FALSE)
    coverage <- transform(genes,in_assay=gene %in% rownames(obj[["RNA"]]))
    tsv(coverage,file.path(root,paste0("gene_coverage_",bg,".tsv")))
    present <- subset(coverage,in_assay)
    markers <- lapply(c("M1","M2"), function(m) sort(present$gene[present$module==m], method="radix"))
    stopifnot(all(lengths(markers)>2L))
    obj <- AddModuleScore(obj,assay="RNA",slot="data",features=markers,name="audit",nbin=24,ctrl=100,seed=1)
    obj[[]][,c("orig.ident","audit1","audit2")]
}
evaluate <- function(scored,ids,branch) {
    stopifnot(all(ids %in% rownames(scored)),!anyDuplicated(ids))
    folder <- file.path(root,branch)
    dir.create(folder,showWarnings=FALSE)
    sm <- scored[ids,]
    d <- data.frame(cell_id=ids,sample=as.character(sm$orig.ident),group=ifelse(sm$orig.ident %in% libs[1:3],"IgG2b","SLC7A11-Ab"),M1=sm$audit1,M2=sm$audit2)
    d$signed_quotient <- ifelse(d$M2==0,NA_real_,d$M1/d$M2)
    stopifnot(all(is.finite(d$M1)),all(is.finite(d$M2)))
    g <- gzfile(file.path(folder,"per_cell.csv.gz"),"wt")
    write.csv(d,g,row.names=FALSE); close(g)
    lib <- aggregate(d[met],by=d[c("sample","group")],median,na.rm=TRUE)
    lib$n <- as.integer(table(d$sample)[lib$sample])
    tsv(lib,file.path(folder,"sample_medians.tsv"))
    stats <- list(); loo <- list()
    for (k in seq_along(met)) {
        m <- met[k]
        C <- d[[m]][d$group=="IgG2b"]; T <- d[[m]][d$group=="SLC7A11-Ab"]
        C <- C[is.finite(C)]; T <- T[is.finite(T)]
        c_lib <- lib[[m]][lib$group=="IgG2b"]; t_lib <- lib[[m]][lib$group=="SLC7A11-Ab"]
        delta <- vapply(libs,function(i) {
            z <- lib[lib$sample!=i,]
            median(z[z$group=="SLC7A11-Ab",m])-median(z[z$group=="IgG2b",m])},numeric(1))
        loo[[k]] <- data.frame(signature=sig,branch=branch,metric=m,removed=libs,lib_delta=unname(delta))
        stats[[k]] <- data.frame(signature=sig,branch=branch,metric=m,C_n=length(C),T_n=length(T),C=median(C),T=median(T),delta=median(T)-median(C),cell_p=wilcox.test(C,T,exact=FALSE)$p.value,lib_C=median(c_lib),lib_T=median(t_lib),lib_delta=median(t_lib)-median(c_lib),lib_p=wilcox.test(c_lib,t_lib,exact=TRUE)$p.value,loo_up=sum(delta>0),min=min(C,T),max=max(C,T))
    }
    rr <- do.call(rbind,stats)
    tsv(rr,file.path(folder,"results.tsv"))
    tsv(do.call(rbind,loo),file.path(folder,"leave_one_library.tsv"))
    diag <- do.call(rbind,lapply(split(d,d$group),function(x) {
         q <- x$signed_quotient
         data.frame(group=x$group[1],n=nrow(x),nonpositive_M2=sum(x$M2<=0),zero_M2=sum(x$M2==0),abs_M2_below_0.01=sum(abs(x$M2)<.01),quotient_abs_gt10=sum(abs(q)>10,na.rm=TRUE),quotient_abs_gt100=sum(abs(q)>100,na.rm=TRUE),abs_quotient_max=max(abs(q),na.rm=TRUE))}))
    tsv(diag,file.path(folder,"ratio_diagnostics.tsv"))
    return(rr)
}
whole_sc <- score(whole,"whole71027")
allres <- list(evaluate(whole_sc,ids_final,"whole_final6127"),evaluate(whole_sc,ids_parent,"whole_parent8368"))
rm(whole_sc); gc()
parent <- subset(whole,cells=ids_parent)
rm(whole); gc()
parent_sc <- score(parent,"within8368")
allres[[3]] <- evaluate(parent_sc,ids_parent,"within_parent8368")
rm(parent,parent_sc); gc()
stopifnot(setequal(colnames(object_final),ids_final),all(object_final[[]][ids_final,"orig.ident"]==final$sample))
allres[[4]] <- evaluate(score(object_final,"within6127"),ids_final,"within_final6127")
tsv(do.call(rbind,allres),file.path(root,"all_results.tsv"))
writeLines(capture.output(sessionInfo()),file.path(root,"sessionInfo.txt"))
