# 蜥蜴视网膜单细胞转录因子/调控子分析（pySCENIC）

本仓库给出一套可直接改路径运行的蜥蜴视网膜 SCENIC 分析代码。你的对象为 `combined_clean`，并且细胞类型分布类似：

```r
table(combined_clean$cell_type)
# AC 6172; BC 19955; HC 69; MG 6353; Microglia 543; OL 1173; RCVRN 13112; RGC 410; RPE 377
```

## 为什么这里优先用 pySCENIC

SCENIC 的 R 实现只内置支持 `hgnc`、`mgi`、`dmel` 三类物种参数；蜥蜴不是内置物种，因此不应直接套用人/鼠数据库。蜥蜴数据应使用与蜥蜴基因符号一致的转录因子列表、motif 注释表和为蜥蜴基因组构建的 cisTarget ranking feather 数据库。pySCENIC 对自定义物种数据库更适合，也更适合约 4.8 万细胞的大数据集。

## 文件说明

- `scripts/01_export_lizard_retina_for_pyscenic.R`：从 Seurat 对象导出 pySCENIC 所需的表达矩阵、细胞注释和基因过滤信息。
- `scripts/02_run_lizard_retina_pyscenic.sh`：运行 pySCENIC 的 `grn`、`ctx`、`aucell` 三步。
- `scripts/03_summarize_lizard_retina_regulons.R`：汇总 regulon AUC、二值化 regulon 活性，输出各细胞类型的候选转录因子排名。

## 依赖安装示例

```bash
conda create -n lizard_scenic -c conda-forge -c bioconda python=3.10 pyscenic pandas numpy scipy loompy -y
conda activate lizard_scenic
R -q -e 'install.packages(c("optparse", "Matrix", "pheatmap"), repos="https://cloud.r-project.org")'
R -q -e 'if (!requireNamespace("Seurat", quietly=TRUE)) install.packages("Seurat", repos="https://cloud.r-project.org")'
```

## 必备输入

1. `combined_clean.rds`：保存了 `combined_clean` 的 Seurat RDS，或 RDS 本身就是 Seurat 对象。
2. `resources/lizard_tf_symbols.txt`：蜥蜴 TF gene symbol，每行一个，必须和表达矩阵行名一致。
3. 蜥蜴 cisTarget ranking databases，例如：
   - `resources/cistarget/lizard_10kbp_up_10kbp_down.feather`
   - `resources/cistarget/lizard_500bp_up_100bp_down.feather`
4. motif-to-TF 注释，例如：
   - `resources/cistarget/motifs-v10nr_clust-nr.lizard-m0.001-o0.0.tbl`

如果暂时没有蜥蜴专属数据库，可以先用同源基因把蜥蜴 gene symbol 映射到鸡/人/鼠做探索性分析，但这只能作为假设生成，不能作为严格的蜥蜴调控网络结论。

## 完整运行流程

### 1. 导出表达矩阵和 metadata

```bash
Rscript scripts/01_export_lizard_retina_for_pyscenic.R \
  --seurat_rds data/combined_clean.rds \
  --outdir results/lizard_retina_scenic \
  --assay RNA \
  --slot counts \
  --cell_type_col cell_type \
  --min_counts_per_gene 144 \
  --min_cells_per_gene 482
```

默认过滤阈值对应教程中的思路：基因总 counts 至少相当于“1% 细胞中每个细胞 3 个 reads/UMI”，并且至少在 1% 细胞中被检测到。你的数据总细胞数约为 48,164，因此默认值为 `144` 和 `482`。如果希望加速试跑，可加入 `--max_cells_per_type 3000` 做分层下采样；正式结果建议尽量使用全量细胞。

### 2. 运行 pySCENIC

```bash
bash scripts/02_run_lizard_retina_pyscenic.sh \
  results/lizard_retina_scenic/expr_matrix.cells_x_genes.tsv \
  resources/lizard_tf_symbols.txt \
  resources/cistarget/lizard_10kbp_up_10kbp_down.feather,resources/cistarget/lizard_500bp_up_100bp_down.feather \
  resources/cistarget/motifs-v10nr_clust-nr.lizard-m0.001-o0.0.tbl \
  results/lizard_retina_scenic \
  16
```

主要输出：

- `results/lizard_retina_scenic/adjacencies.tsv`：GRNBoost2 推断得到的 TF-target 共表达边。
- `results/lizard_retina_scenic/regulons.csv`：经过 motif 富集和 cis-regulatory pruning 的 regulons。
- `results/lizard_retina_scenic/regulon_auc.csv`：每个细胞的 regulon AUC 活性矩阵。
- `results/lizard_retina_scenic/lizard_retina_pyscenic.loom`：可用于 SCope/loom 生态的结果文件。

### 3. 二值化 regulon 活性并找各细胞类型关键 TF

```bash
Rscript scripts/03_summarize_lizard_retina_regulons.R \
  --auc_csv results/lizard_retina_scenic/regulon_auc.csv \
  --metadata results/lizard_retina_scenic/cell_metadata.tsv \
  --outdir results/lizard_retina_scenic/summary \
  --cell_type_col cell_type \
  --top_n 20
```

主要输出：

- `binary_regulon_activity_cells_x_regulons.csv`：类似教程中 `binaryRegulonActivity` 的 0/1 regulon 活性矩阵。
- `mean_regulon_auc_by_cell_type.csv`：各细胞类型平均 regulon AUC。
- `active_fraction_by_cell_type.csv`：各细胞类型中 regulon 开启比例。
- `regulon_specificity_score_by_cell_type.csv`：各 regulon 对各细胞类型的特异性分数。
- `top_regulons_by_cell_type.csv`：AC、BC、HC、MG、Microglia、OL、RCVRN、RGC、RPE 的候选关键 TF/regulon 排名。
- `top_regulons_mean_auc_heatmap.pdf` 和 `top_regulons_active_fraction_heatmap.pdf`：若安装了 `pheatmap`，会自动生成热图。

## 结果解读建议

- 对每个细胞类型优先看 `top_regulons_by_cell_type.csv` 中同时具有高 `rss`、高 `mean_auc`、高 `active_fraction` 的 regulon。
- 视网膜神经元类群（AC、BC、HC、RCVRN、RGC）建议结合已知 marker 和发育 TF 验证；MG、Microglia、OL、RPE 建议分别与胶质、免疫、少突胶质和色素上皮 marker 联合解释。
- HC 只有 69 个细胞，RGC 410 个、RPE 377 个、Microglia 543 个，二值化比例和 RSS 容易受细胞数影响；应检查这些小群的 QC、doublet、marker 表达和批次分布。

## 参考链接

- SCENIC suite: https://scenic.aertslab.org/
- SCENIC R GitHub: https://github.com/aertslab/SCENIC
- pySCENIC documentation: https://pyscenic.readthedocs.io/
- 原始方法论文：Aibar et al. 2017, Nature Methods, https://www.nature.com/articles/nmeth.4463
