Figure 5
================

``` r
library(reticulate)
library(gtools)
library(tidyverse)
library(ggplot2)
library(circlize)
library(ComplexHeatmap)
library(magrittr)
library(glue)
library(gtools)
library(janitor)
library(ggpubr)
library(ggforestplot)
library(lme4)

use_python("/projects/home/nealpsmith/.conda/envs/updated_pegasus/bin/python")
```

``` python

import pegasus as pg
import pandas as pd
import scanpy as sc
import numpy as np
import os
from matplotlib.lines import Line2D
import matplotlib as mpl
import matplotlib.pyplot as plt

mpl.rcParams['axes.spines.right'] = False
mpl.rcParams['axes.spines.top'] = False
mpl.rcParams['pdf.fonttype'] = 42

cd4_colors = {'1. Th1 : Ifng, Cxcr3' :  '#1f77b4',
                '2. Naive_Tcm : Ccr7, Sell' : '#ff7f0e',
                '3. Th2 : Gata3, Il13' : '#279e68',
                '4. Th2 : Gata3, Cxcr3' : '#d62728',
                '5. Th1 : Klf2, Itga4' : '#aa40fc',
                '6. Treg : Foxp3, Il2ra' : '#8c564b',
                '7. Tfh : Cxcr5, Pdcd1' : '#e377c2',
                '8. CD4T mito high' : '#b5bd61',
                '9. CD4T Obp-high : Obp1a, Obp2a' : '#17becf',
                '10. Th1 : Klrb1c, Zfp683' : '#aec7e8',
                '12. CD4T ISG : Isg15, Ifit1' : '#ffbb78',
                '14. CD4T proliferating : Mki67, Stmn1' : '#98df8a',
                '13. Th17 : Rorc, Il17a' : '#ff9896',
                '11. doublets' : '#c5b0d5'}


cd4_data =  pg.read_input("/projects/home/nealpsmith/projects/moon_juliana/data/cd4_data_with_tcr_expanded_info.zarr")
plot_adata = cd4_data.to_anndata()
c = "updated_annotation"
# sc.pl.umap(plot_adata, color = "updated_annots")
plot_adata.uns["cluster_number_colors"] = [cd4_colors[cl] for cl in sorted(set(plot_adata.obs[c]),
                                                                           key=lambda x : int(x.split(". ")[0]))]
plot_adata.uns[f"{c}_colors"] = plot_adata.uns["cluster_number_colors"]
plot_adata.obs["cluster_number"] = [n.split(". ")[0] for n in plot_adata.obs["updated_annotation"]]
fig, ax = plt.subplots(1)
col_dict = dict(zip(sorted(set(plot_adata.obs[c]), key=lambda x : int(x.split(". ")[0])),
                    plot_adata.uns[f"{c}_colors"]))
legend_elements = [Line2D([0], [0], marker='o', color=col_dict[cl], label=cl,
                          markerfacecolor=col_dict[cl], markersize=7, lw=0) for cl in
                   sorted(set(plot_adata.obs[c]), key=lambda x : int(x.split(". ")[0]))]
plot = sc.pl.umap(plot_adata, color="cluster_number",
                  legend_loc="on data", show=False, ax=ax,
                  title="", legend_fontoutline=5)
lgd = ax.legend(handles=legend_elements, loc='center left', fontsize=15,
                bbox_to_anchor=(1, 0.5), frameon=False, ncol=1)
fig = plt.gcf()
fig.set_size_inches(10, 6)
fig.tight_layout()
fig
```

<img src="figure_5_files/figure-gfm/fig_5b_cd4-1.png" width="960" />

``` python

cd8_colors = {'1. Naive : Ccr7, Klf2' :  '#1f77b4',
                '2. CD8T : Gzmk, Tnfaip3-lo' : '#ff7f0e',
                '3. CD8T : Gzmk, Tnfaip3-hi' : '#279e68',
                '4. CD8T : Cd7, Klrg1' : '#d62728',
                '5. CD8T : Lgals3, Cish' : '#aa40fc',
                '6. CD8T : mito high' : '#8c564b',
                '7. CD8T : Ly6c2, Gzmm' : '#e377c2',
                '8. CD8T ISG : Isg15, Ifit3' : '#b5bd61',
                '9. CD8T OBP-high : Obp1a, Obp2a' : '#17becf',
                '10. CD8T proliferating : Mki67, Stmn1' : '#aec7e8',
                '11. doublets' : '#ffbb78'}
cd8_data = pg.read_input('/projects/home/nealpsmith/projects/moon_juliana/data/cd8_data_with_tcr_expanded_info.zarr')

plot_adata = cd8_data.to_anndata()
c = "updated_annotation"
# sc.pl.umap(plot_adata, color = "updated_annots")
plot_adata.uns["cluster_number_colors"] = [cd8_colors[cl] for cl in sorted(set(plot_adata.obs[c]),
                                                                           key=lambda x : int(x.split(". ")[0]))]
plot_adata.uns[f"{c}_colors"] = plot_adata.uns["cluster_number_colors"]
plot_adata.obs["cluster_number"] = [n.split(". ")[0] for n in plot_adata.obs["updated_annotation"]]
fig, ax = plt.subplots(1)
col_dict = dict(zip(sorted(set(plot_adata.obs[c]), key=lambda x : int(x.split(". ")[0])),
                    plot_adata.uns[f"{c}_colors"]))
legend_elements = [Line2D([0], [0], marker='o', color=col_dict[cl], label=cl,
                          markerfacecolor=col_dict[cl], markersize=7, lw=0) for cl in
                   sorted(set(plot_adata.obs[c]), key=lambda x : int(x.split(". ")[0]))]
plot = sc.pl.umap(plot_adata, color="cluster_number",
                  legend_loc="on data", show=False, ax=ax,
                  title="", legend_fontoutline=5)
lgd = ax.legend(handles=legend_elements, loc='center left', fontsize=15,
                bbox_to_anchor=(1, 0.5), frameon=False, ncol=1)
fig = plt.gcf()
fig.set_size_inches(10, 6)
fig.tight_layout()
fig
```

<img src="figure_5_files/figure-gfm/fig_5b_cd8-3.png" width="960" />

``` r
dset_list <- list("cd4" = list("meta" = "/projects/home/nealpsmith/projects/moon_juliana/data/cd4_pseudobulk_by_expanded_tcr_clone_and_tissue_meta.csv",
                               "mtx" = "/projects/home/nealpsmith/projects/moon_juliana/data/cd4_pseudobulk_by_expanded_tcr_clone_and_tissue_mtx.csv",
                               "perc" = "/projects/home/nealpsmith/projects/moon_juliana/data/cd4_perc_by_tissue_expanded_clones.csv"),
                  "cd8" = list("meta" = "/projects/home/nealpsmith/projects/moon_juliana/data/cd8_pseudobulk_by_expanded_tcr_clone_and_tissue_meta.csv",
                               "mtx" = "/projects/home/nealpsmith/projects/moon_juliana/data/cd8_pseudobulk_by_expanded_tcr_clone_and_tissue_mtx.csv",
                               "perc" = "/projects/home/nealpsmith/projects/moon_juliana/data/cd8_perc_by_tissue_expanded_clones.csv"))

all_de_res <- read.csv("/projects/home/nealpsmith/projects/moon_juliana/data/tcr/all_de_res_expanded_true_by_tissue.csv")

label_genes <- list("cd4" = list("NM" = c("Obp1a", "Egr1", "Ifit3", "P2rx7", "Xcl1", "Gzmk"),
                                 "lung" = c("Lgals1", "Vim", "Bag3", "Cxcr4", "Il2ra", "Il5"),
                                 "Sp" = c("S1pr1", "Tcf7", "Lef1", "Itga4", "Il7r", "Klf2")),
                    "cd8" = list("NM" = c("Obp1a", "Xcl1", "Gzma", "Cd160", "Ifit3"),
                                 "lung" = c("Bag3", "Vim", "Klf7", "Cxcr4", "Il2ra"),
                                 "Sp" = c("Gzmm", "S1pr1", "Klf2", "Ccr7", "Lef1", "Il7r")))

color_list <- c("NM" = "#6965a5",
                "lung" = "#019f73",
                "Sp" = "#d85f02")

for (lin in c("cd4", "cd8")){
  tissue_order <- c("NM", "lung", "Sp")
  all_de_res$tissue <- factor(all_de_res$tissue, levels = tissue_order)
  gene_order <- all_de_res %>%
    dplyr::filter(sig == "TRUE", lineage == lin, log2FoldChange > 0) %>%
    group_by(tissue) %>%
    arrange(tissue, pvalue) %>%
    dplyr::filter(percent_Sp > 5 | percent_lung > 5 | percent_NM > 5) %>%
    # top_n(500, pvalue) %>%
    # View()
    .$gene

  meta <- read.csv(dset_list[[lin]]$meta,
                       row.names = 1)
  mtx <- read.csv(dset_list[[lin]]$mtx,
                      row.names = 1)
  norm_mtx <- apply(mtx, 2, function(c){
    n_total <- sum(c)
    per_100k <- (c * 1000000) / n_total
    return(per_100k)
  })
  norm_mtx <- log1p(norm_mtx)

  mean_exp_mtx <- norm_mtx %>%
    as.data.frame() %>%
    rownames_to_column("gene") %>%
    reshape2::melt(id.vars = c("gene")) %>%
    `colnames<-`(c("gene", "rowname", "value")) %>%
    dplyr::left_join(meta %>% rownames_to_column(), by = "rowname") %>%
    group_by(tissue, gene) %>%
    summarise(mean_exp = mean(value)) %>%
    reshape2::dcast(gene~tissue, value.var = "mean_exp") %>%
    column_to_rownames("gene")

  heatmap_df <- mean_exp_mtx[gene_order, tissue_order]
  heatmap_df <- t(scale(t(heatmap_df)))
  heatmap_label_genes <- label_genes[[lin]]


  hmap_label_genes <- unlist(heatmap_label_genes, use.names = FALSE)


  gene_cols <- c()
  for (ts in names(heatmap_label_genes)){
    colors <- rep(color_list[[ts]], length(heatmap_label_genes[[ts]]))
    gene_cols <- c(gene_cols, colors)
  }

  hmap <- Heatmap(heatmap_df, cluster_rows = FALSE, cluster_columns = FALSE, name = "z-score",
                  column_title = glue("{lin} T cells")) +
    rowAnnotation(link = anno_mark(at = match(hmap_label_genes, rownames(heatmap_df)),labels = hmap_label_genes,
                                   labels_gp = gpar(col = gene_cols, fontsize = 12, fontface = "bold")))
  draw(hmap)
}
```

![](figure_5_files/figure-gfm/fig_5c_hmaps-5.png)<!-- -->![](figure_5_files/figure-gfm/fig_5c_hmaps-6.png)<!-- -->

``` python

exp_tcr_data = cd4_data[cd4_data.obs["expanded_t"] == "True"].copy()

# Lets filter doublets/obp-high
exp_tcr_data = exp_tcr_data[np.logical_not(exp_tcr_data.obs["updated_annotation"].isin(['9. CD8T OBP-high : Obp1a, Obp2a', '11. doublets']))].copy()

label_genes = {"NM" : ["Obp1a", "Egr1", "Ifit3", "P2rx7", "Xcl1", "Gzmk"],
                    "lung" : ["Lgals1", "Vim", "Bag3", "Cxcr4", "Il2ra", "Il5"],
                    "Sp" : ["S1pr1", "Tcf7", "Lef1", "Itga4", "Il7r", "Klf2"]}


label_genes_collapse = [label_genes[cl] for cl in label_genes]
label_genes_collapse = [item for sublist in label_genes_collapse for item in sublist]

plot = sc.pl.dotplot(exp_tcr_data.to_anndata(), var_names=label_genes_collapse,
                     groupby="tissue", cmap="Blues", standard_scale="var",
                     categories_order=["Sp", "lung", "NM"],
                     return_fig=True, show=False)
axes_dict = plot.get_axes()
axes_dict["mainplot_ax"].set_axisbelow(True)
axes_dict["mainplot_ax"].grid()
fig = plt.gcf()
fig.set_size_inches(len(label_genes_collapse)*0.3, 3)
plt.subplots_adjust(left=0.15, bottom=0.2)
fig
```

<img src="figure_5_files/figure-gfm/fig_5c_dotplot_cd4-1.png" width="518" />

``` python

exp_tcr_data_cd8 = cd8_data[cd8_data.obs["expanded_t"] == "True"].copy()

# Lets filter doublets/obp-high
exp_tcr_data_cd8 = exp_tcr_data_cd8[np.logical_not(exp_tcr_data_cd8.obs["annotation_v1"].isin(['OBP-high', 'doublets']))].copy()


label_genes = {"NM" : ["Obp1a", "Xcl1", "Gzma", "Cd160", "Ifit3"],
                    "lung" : ["Bag3", "Vim", "Klf7", "Cxcr4", "Il2ra"],
                    "Sp" : ["Gzmm", "S1pr1", "Klf2", "Ccr7", "Lef1", "Il7r"]}

label_genes_collapse = [label_genes[cl] for cl in label_genes]
label_genes_collapse = [item for sublist in label_genes_collapse for item in sublist]

plot = sc.pl.dotplot(exp_tcr_data_cd8.to_anndata(), var_names=label_genes_collapse,
                     groupby="tissue", cmap="Blues", standard_scale="var",
                     categories_order=["Sp", "lung", "NM"],
                     return_fig=True, show=False)
axes_dict = plot.get_axes()
axes_dict["mainplot_ax"].set_axisbelow(True)
axes_dict["mainplot_ax"].grid()
fig = plt.gcf()
fig.set_size_inches(len(label_genes_collapse)*0.3, 3)
plt.subplots_adjust(left=0.15, bottom=0.22)
fig
```

<img src="figure_5_files/figure-gfm/fig_5c_dotplot_cd8-3.png" width="460" />

``` r
## heatmap for cytokines ##
heatmap_gene_list <- list("cytokines" = c("Il5", "Il10", "Il13", "Il15", "Il16", "Ifng",
                                          "Tnf", "Tgfb1", "Ccl3", "Ccl4", "Ccl5", "Cxcl10", "Gzma", "Gzmb", "Gzmk"),
                     "chemokine_receptors" = c("Ccr1","Ccr2","Ccr3","Ccr4","Ccr5","Ccr6","Ccr7","Ccr8","Ccr9","Ccr10",
                                               "Cxcr1","Cxcr2","Cxcr3","Cxcr4","Cxcr5","Cxcr6","Cx3cr1","Xcr1",
                                               "Ackr1","Ackr3"),
                          "transcription_factors" = c("Tbx21", "Gata3", "Rorc", "Foxp3", "Bcl6"))

gset <- "cytokines"
genes <- heatmap_gene_list[[gset]]

hmap_list <- NULL
for (lin in c("cd4", "cd8")){
    lin_de_res <- all_de_res %>%
      dplyr::filter(lineage == lin)
    heatmap_logfc <- data.frame(gene = genes)
    heatmap_pval <- data.frame(gene = genes)

    # Get the logfc, padjs
    logfc_info <- lin_de_res %>%
      dplyr::filter(gene %in% genes) %>%
      dplyr::select(contrast, log2FoldChange, gene) %>%
      complete(contrast, gene, fill = list(log2FoldChange = 0)) %>%
      reshape2::dcast(contrast~gene, data = ., value.var = "log2FoldChange") %>%
      column_to_rownames("contrast") %>%
      t() %>%
      `colnames<-`(sub("_vs_other", "", colnames(.)))
    heatmap_logfc <- heatmap_logfc %>%
      dplyr::left_join(logfc_info %>% as.data.frame() %>% rownames_to_column("gene"), by = "gene") %>%
      replace(is.na(.), 0) %>%
      column_to_rownames("gene") %>%
      dplyr::select(NM, lung, Sp)

    pval_info <- lin_de_res %>%
      dplyr::filter(gene %in% genes) %>%
      dplyr::select(contrast, padj, gene) %>%
      complete(contrast, gene, fill = list(padj = 1)) %>%
      reshape2::dcast(contrast~gene, data = ., value.var = "padj") %>%
      column_to_rownames("contrast") %>%
      t() %>%
      `colnames<-`(sub("_vs_other", "", colnames(.)))
    heatmap_pval <- heatmap_pval %>%
      dplyr::left_join(pval_info %>% as.data.frame() %>% rownames_to_column("gene"), by = "gene") %>%
      replace(is.na(.), 1) %>%
      column_to_rownames("gene") %>%
      dplyr::select(NM, lung, Sp)

    heatmap_col_fun = colorRamp2(c(min(heatmap_logfc), 0, max(heatmap_logfc)), c("purple", "black", "yellow"))
    fdr_func <- function(j, i, x, y, width, height, fill){
        if (heatmap_pval[i,j] < 0.1 & heatmap_logfc[i,j] > 0){
          grid.circle(x = x, y = y, r = unit(1.5, "mm"),
                      gp = gpar(fill = 'grey', col = NA))
        }
      }

    hmap <- Heatmap(heatmap_logfc, name = "log2FC", col = heatmap_col_fun,cell_fun = fdr_func,
                    column_title = lin, cluster_rows = FALSE, cluster_columns = FALSE)
    hmap_list <- hmap_list + hmap
}
draw(hmap_list)
```

![](figure_5_files/figure-gfm/fig_5e-5.png)<!-- -->
