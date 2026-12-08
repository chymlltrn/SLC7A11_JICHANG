# Code availability / 代码可用性

This repository contains archived scripts and independent analyses for 18 single-cell and bulk RNA-seq panels. The table lists agreement with the manuscript and missing original materials for each panel. Available plot-level source data are held in a private archive. Editors and reviewers may request access from the corresponding author. [Run guide](RUN_GUIDE.md) · [Data access and GEO records](DATA_AVAILABILITY.md)

本库公开 18 个单细胞及 bulk RNA-seq 子图的归档脚本和独立分析代码。下表列出各图与稿图的吻合程度及缺失的原始材料。现存的图级源数据保存在私有档案，编辑和审稿人可向通讯作者申请查阅。[运行指南](RUN_GUIDE.md) · [数据访问及 GEO 条目](DATA_AVAILABILITY.md)

## Panel-level verification / 逐图核验

| Panel / 子图 | Verified result and limitations | 核验结果与限制 |
|---|---|---|
| [4A](Figure_4A_全细胞UMAP/README.md) | Saved UMAP coordinates and 13 labels agree for all 71,027 cells. Independent six-library clustering yielded 27 clusters versus 28 archived (adjusted Rand index 0.719). | 71,027 个细胞的归档坐标和 13 类注释一致。六库独立聚类得到 27 簇，归档为 28 簇，调整兰德指数为 0.719。 |
| [4B](Figure_4B_细胞类型富集log2OR/README.md) | The six-library mixed models match all 13 ranks and significance marks. The largest difference from log₂ odds ratios estimated from the color scale is 0.0262. The final coefficient table and exact P values are missing. | 六库混合模型得到的 13 项排序和显著性标记与稿图一致，重算 log₂ OR 与色标估读最大相差 0.0262。终稿系数表和精确 P 值缺失。 |
| [4C](Figure_4C_各细胞类型差异基因数量/README.md) | With archived cell types and a Bonferroni correction across genes tested within each type, all 26 up/down counts from the six libraries match the manuscript. The final per-gene lists are missing. | 沿用归档细胞类型，对各类实际检验的基因做 Bonferroni 校正，六库重算的 26 个上、下调计数均吻合。未找回终版逐基因名单。 |
| [4D](Figure_4D_CellChat差异信号通路/README.md) | The 20 displayed pathways match those ranked by CellChat relative information flow. The largest difference from the plotted proportions is 0.427 percentage points. The original selection rule is unknown. The preprint caption describes KEGG enrichment. | CellChat 相对信息流分析得到的 20 条通路与稿图一致，与稿图估读最大差 0.427 个百分点。原筛选规则缺失，预印本图注写作 KEGG 富集。 |
| [4E](Figure_4E_巨噬细胞M1_M2评分/README.md) | With the mouse MSigDB Coates gene sets, all three measures increase in the antibody group (cell-level P < 0.001 for each). The median shifts reach only 24–28% of the shifts estimated from the manuscript. The original score distributions and scoring specification remain unresolved. | 使用 MSigDB 小鼠 Coates 基因集，抗体组三项指标均升高，细胞级检验均为 P < 0.001，中位数升幅仅为稿图估计值的 24%–28%。原始分数分布和评分参数仍缺失。 |
| [4F](Figure_4F_巨噬细胞KEGG/README.md) | After testing all pathways, 12/14 displayed terms pass the threshold with v4-compatible settings and 14/14 with v5 settings. Independent top-14 rankings share only 1/14 and 2/14 terms. The original keyword list and ordering are missing. | 先检验全部通路，v4 兼容与 v5 设置下分别有稿图所列 12/14、14/14 条通过阈值。独立按 P 值取前 14 条只重合 1/14、2/14，原关键词清单及筛后顺序缺失。 |
| [4G](Figure_4G_CellChat通讯强度圈图/README.md) | All 338 directed CellChat edge counts agree with the archive. The maximum absolute weight difference is 1.39 × 10⁻¹⁷. Original line-width mapping and layout settings are missing. | 338 条有向边的通讯计数与归档一致，权重最大绝对差为 1.39 × 10⁻¹⁷。原图的线宽映射及布局参数缺失。 |
| [4H](Figure_4H_Tumor到Macrophage信号/README.md) | Tumor-to-macrophage signaling matches all 20 displayed pathways. The largest difference from proportions read from the image is 0.253 percentage points. | 肿瘤细胞至巨噬细胞方向的 20 条通路均匹配，与稿图估读最大差 0.253 个百分点。 |
| [4I](Figure_4I_Macrophage到Tumor信号/README.md) | Macrophage-to-tumor signaling matches all 14 displayed pathways within 0.189 percentage points of the image. The full result has 17 pathways. The rule excluding three pathways is missing. | 巨噬细胞至肿瘤细胞方向的 14 条展示通路均匹配，占比与稿图估读最大差 0.189 个百分点。完整结果有 17 条，缺少排除三条的原始记录。 |
| [4J](Figure_4J_巨噬细胞亚群UMAP/README.md) | For the 6,127 retained macrophages, refitting gives the same eight clusters (adjusted Rand index 1). Exact cell positions require the archived UMAP. | 沿用终版 6,127 个巨噬细胞重新聚类得到相同的 8 簇，调整兰德指数为 1。精确点位依赖归档 UMAP。 |
| [4K](Figure_4K_巨噬细胞RNA_velocity/README.md) | The velocity models and both sets of arrow endpoints match the archive under the historical barcode rule. It assigns 48/6,127 macrophages across libraries. Requiring within-library matching changes some directions. | 按历史规则匹配条码，两组速度模型与箭头端点均与归档一致，其中 48/6,127 个巨噬细胞跨库匹配。强制同库匹配后，部分箭头改变方向。 |
| [5A](Figure_5A_T细胞亚群UMAP/README.md) | For the 2,946 retained T cells, the same 10 clusters are found (adjusted Rand index 1). The nine biological labels and exact plotted positions come from the archived annotation and UMAP. | 沿用终版 2,946 个 T 细胞重新聚类得到相同的 10 簇，调整兰德指数为 1。9 个亚型标签和原图点位来自归档注释与 UMAP。 |
| [5B](Figure_5B_T细胞亚群比例/README.md) | The columns match individual libraries C1 (183 T cells) and T2 (826), within 0.176 percentage points of the image. Three-library means differ by up to 7.15 and 11.04 percentage points, respectively. | 两柱分别对应 C1 的 183 个及 T2 的 826 个 T 细胞，占比与稿图估读最大差 0.176 个百分点。按组三库取均值，两柱与原图最大分别差 7.15、11.04 个百分点。 |
| [5G](Figure_5G_GO富集/README.md) | For bulk CD4 and CD8 T cells, GEO counts match 5/10 displayed GO terms each. Independently generated fragment counts match 3/10 and 2/10, respectively. The original final enrichment table and selection code are missing. | bulk CD4、CD8 T 细胞使用 GEO 计数各匹配 5/10 个 GO 术语，独立片段计数分别匹配 3/10 和 2/10。原终版富集表与筛选脚本缺失。 |
| [5H](Figure_5H_KEGG富集/README.md) | The CD4 KEGG analysis matches 17/20 pathways from GEO counts and 14/20 from independently generated counts. Both rank the same three pathways first, in manuscript order. Only 6/20 and 4/20 positions agree overall, and the bar lengths differ. | CD4 KEGG 以 GEO 计数、独立计数分别匹配 17/20、14/20 条通路。两者前三条顺序均吻合，全部 20 个位置中分别仅 6 个和 4 个原名次一致，柱长仍有差异。 |
| [5I](Figure_5I_T细胞RNA_velocity/README.md) | Both T-cell velocity models and sets of arrows match the archive under historical barcode matching. Cross-library assignments affect 43/2,946 cells. Arrows alone do not quantify changes in subtype proportions. | 按历史规则匹配条码，两组 T 细胞速度模型与箭头均与归档一致，43/2,946 个细胞存在跨库匹配。单凭箭头无法量化亚型比例的变化。 |
| [S5A](Supplementary_Figure_5A_细胞标记基因气泡图/README.md) | With the archived 28 clusters, all three expression statistics agree for all 39 genes × 28 clusters (1,092 rows). Independent clustering gave 27 clusters in this analysis. | 沿用归档 28 簇，39 个基因 × 28 簇共 1,092 行的三项表达统计量均吻合。独立聚类为 27 簇。 |
| [S5B](Supplementary_Figure_5B_各样本细胞类型比例/README.md) | Across six libraries all 78 cell-type counts and their denominators agree. For C1 and T2 all 24 printed percentages match at one decimal. The denominators include epithelial cells. | 六库 78 个细胞类型计数及其分母均吻合。C1、T2 在稿图显示的 24 个百分比保留一位小数后全部一致，分母均包含上皮细胞。 |

### Figure 4E · MSigDB sensitivity / 基因集敏感性分析

In the primary analysis, expression-matched background genes were selected using all 71,027 cells before extracting 6,127 final macrophages. M1, M2 and the signed per-cell M1/M2 ratio had exact two-sided library-level P values of 0.10, 0.20 and 0.70 (three libraries per group). With the human GSE5099 signatures mapped to mouse orthologues, none of these three outcomes reached cell-level P < 0.001. The earlier 7,611-cell object contains categorical polarization labels. The original continuous scores, gene lists and ratio formula are unavailable. Both the gene sets and the choice of scoring background affect the results. [Figure 4E code](Figure_4E_巨噬细胞M1_M2评分/Code/)

主分析先用全体 71,027 个细胞选择表达匹配的背景基因，再提取终版 6,127 个巨噬细胞。按文库比较，每组 3 个文库，M1、M2 和逐细胞有符号 M1/M2 比值的双侧精确 P 分别为 0.10、0.20、0.70。将人 GSE5099 签名映射为小鼠同源基因后，三项均未达到细胞级 P < 0.001。早期 7,611 细胞对象保留了极化分类标签，原连续分数、基因名单及比值公式仍缺失。基因集和评分背景均影响结果。[4E 分析代码](Figure_4E_巨噬细胞M1_M2评分/Code/)

### RNA velocity · Historical and library-aware matching / 历史与同库条码匹配

With strict library matching, the numbers of arrows changing direction by more than 90° among comparable grid positions were 6/488 and 23/490 for 4K, and 71/397 and 103/616 for 5I (control, antibody). With historical barcode matching, the fits match every archived arrow, 489 control and 495 antibody arrows for 4K, and 401 and 621 for 5I. [Barcode matching and comparison methods](upstream/velocity/README.md)

按同库匹配，在可比网格点中，4K 对照组和抗体组分别有 6/488 和 23/490 支箭头方向变化超过 90°，5I 分别为 71/397 和 103/616。按历史规则，对照组和抗体组的箭头均与归档一致，4K 分别为 489 支和 495 支，5I 分别为 401 支和 621 支。[条码处理与比较方法](upstream/velocity/README.md)

### Bulk RNA-seq · Counts and read processing / 计数和读段处理

Both bulk routes use 12 libraries. With DESeq2, GEO integer counts yield 476 CD4 and 155 CD8 differentially expressed genes. Independent featureCounts counts yield 297 and 51. The FASTQ workflow aligns the 24 input files and produces one fragment-count file per library for differential expression and enrichment. The original FASTQ processing commands, final GO/KEGG tables and manuscript selection settings are missing. [Read processing](upstream/bulk_alignment/README.md) · [Count-based comparison](upstream/bulk_alignment/README_gene_counts.md) · [Multiple-testing sensitivity](upstream/bulk_alignment/README_enrichment_families.md)

两条 bulk 路线均使用 12 个文库。DESeq2 从 GEO 整数计数得到 CD4、CD8 差异基因分别为 476、155 个，独立 featureCounts 片段计数分别得到 297、51 个。FASTQ 流程从 24 份输入文件比对并计数，每个文库生成一份片段计数表，用于差异与富集分析。研究原始 FASTQ 处理命令、终版 GO/KEGG 表及稿图筛选参数仍缺失。[读段处理](upstream/bulk_alignment/README.md) · [两条计数路线](upstream/bulk_alignment/README_gene_counts.md) · [多重检验敏感性](upstream/bulk_alignment/README_enrichment_families.md)
