# Figure 4I

巨噬细胞至肿瘤细胞的相对信息流。 / Plot relative pathway information flow from macrophages to tumor cells.

```sh
Rscript ../../upstream/cellchat/plot_cellchat_panels.R aggregate.rds results I
python3 plot_relative_information_flow.py --input results/F4I_target14_rankNet_return.csv --output results/Figure_4I.png
```
