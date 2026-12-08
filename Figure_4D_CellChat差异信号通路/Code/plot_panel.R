# Run the CellChat plotting workflow for Figure 4D.
s <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
panel_dir <- dirname(dirname(normalizePath(s)))
# Use the same panel directory names under SLC7A11_SOURCE_DATA_ROOT.
data_root <- Sys.getenv("SLC7A11_SOURCE_DATA_ROOT", unset="")
source_dir <- if(nzchar(data_root)) file.path(data_root, basename(panel_dir), "Source_data") else file.path(panel_dir, "Source_data")
if(!dir.exists(source_dir)) stop("Source_data directory missing. Set SLC7A11_SOURCE_DATA_ROOT to the input archive directory.")
rscript <- file.path(R.home('bin'),'Rscript')
args <- c(shQuote(file.path(panel_dir,'Code','plot_cellchat_networks.R')),
          shQuote(file.path(source_dir,'aggregate_networks_NO_SINGLE_CELL_EXPRESSION.rds')),
          shQuote(file.path(panel_dir,'plots')), 'D')
status <- system2(rscript,args)
if(status != 0) stop('CellChat plotting failed. This workflow requires CellChat 2.1.2.')
