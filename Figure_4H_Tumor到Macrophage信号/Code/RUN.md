# Figure 4H

肿瘤细胞至巨噬细胞的相对信息流。 / Plot relative pathway information flow from tumor cells to macrophages.

```sh
Rscript ../../upstream/cellchat/plot_cellchat_panels.R aggregate.rds results H
python3 plot_relative_information_flow.py --input results/F4H_rankNet_return.csv --output results/Figure_4H.png
```
