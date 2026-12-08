# Mouse cell-cycle genes and cell-type markers from originaldata/1030code.R.
s_genes_mouse <- c("Mcm5","Pcna","Tyms","Fen1","Mcm2","Mcm4","Rrm1","Ung","Gins2",
                   "Mcm6","Cdca7","Dtl","Prim1","Uhrf1","Mlf1ip","Hells","Rfc2",
                   "Rpa2","Nasps","Rad51ap1","Gmnn","Wdr76","Slbp","Ccne2","Ubr7",
                   "Pold3","Msh2","Atad2","Rad51","Rrm2","Cdc45","Cdc6","Exo1",
                   "Tipin","Dscc1","Blm","Casp8ap2","Uhrf1bp1","H2afx","Cdc7","Ddx11")

g2m_genes_mouse <- c("Hmgb2","Cdc20","Gtse1","Top2a","Nusap1","Birc5","Tpx2",
                     "Cdc25c","Kif11","Anp32e","Tubb4b","Cks2","Nuf2","Ckap2l",
                     "Ckap2","Kif20b","Hjurp","Cdca3","Kif2c","Cks1b","Cdca8",
                     "Kif23","Ttk","Bub1","Cenpe","Kif18b","Cenpf","Kif4","Smc4",
                     "Ndc80","Ckap5","Cdca2","Cenpa")

markers<-c(
  "Mki67","Top2a","Birc5",#Tumor cells
  "Col1a2", "Col3a1", "Dcn",#Fibroblasts
  "Ereg", "Krt18","Btc",#Epithelial
  "Cdh5", "Pecam1", "Esm1",#Endothelial
  "Ctss", "C1qa","C1qb",#Macrophage
  "Cd68","Adgre4","Treml4",#Monocyte
  "Cd3d", "Cd3e", "Cd3g",#T
  "Nkg7", "Gzma", "Gzmb",#NK
  "Csf3r","S100a9","S100a8",#Neutrophil
  "Clec9a", "Xcr1", "Cd24a",#DC
  "Cd79a", "Cd79b", "Ms4a1",#B cell
  "Cpa3", "Mcpt4", "Tpsb2",#Mast cells
  "Dclk1","Col1a1","Col5a1"#Tuft cells
)
