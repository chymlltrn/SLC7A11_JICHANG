# Figure 4B · Cell-type enrichment / 细胞类型富集

六个样本中的 71,027 个细胞产生 13 个细胞类型的计数与总数。按样本拟合二项混合模型，处理效应换算为 log₂ 优势比。重建图与稿图的 13 行顺序和 13 个显著性标记逐一一致。归档中旧版 11 类脚本提供了模型依据；本入口在最终版注释上重新计算。输入可以是作者持有的最终 Seurat 对象，也可以是审核归档中图 4A 的逐细胞 CSV。[运行和版本](Code/README.md)

The reconstructed analysis fits a binomial mixed model to six samples containing 71,027 annotated cells. The order and significance annotations of all 13 cell types match the manuscript image. The archived 11-type analysis supplied the model specification. This workflow applies it to the final annotations. Use the authors’ final Seurat object or the Figure 4A per-cell CSV in the controlled review archive. [Commands and versions](Code/README.md)
