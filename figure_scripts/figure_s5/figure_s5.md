Figure S5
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
import pseudobulk
import matplotlib.pyplot as plt
import matplotlib as mpl
import matplotlib.colors as clr
from pylab import cm
from matplotlib.lines import Line2D
from mpl_toolkits.axes_grid1 import make_axes_locatable
from scipy.sparse import csr_matrix
import pegasusio as io
from collections import Counter
import seaborn as sns
from sklearn.mixture import GaussianMixture
from sklearn.cluster import KMeans

mpl.rcParams['axes.spines.right'] = False
mpl.rcParams['axes.spines.top'] = False
mpl.rcParams['pdf.fonttype'] = 42

colormap = clr.LinearSegmentedColormap.from_list('gene_cmap', ["#e0e0e1", '#4576b8', '#02024a'], N=200)

samps = ["lung_tet_neg", "lung_tet_pos", "NM_tet_neg", "NM_tet_pos", "Sp_tet_neg", "Sp_tet_pos"]
# Waiting on last sample, this is what we have now
# samps = ["lung_tet_neg", "lung_tet_pos", "NM_tet_neg", "NM_tet_pos", "Sp_tet_pos"]

adata_dict = {}
# Also want to make QC plots along the way
fig, ax = plt.subplots(nrows = 3, ncols = 2, figsize = (4, 6))
ax = ax.ravel()
fig.subplots_adjust(wspace=0.3, hspace=0.5)
for num, s in enumerate(samps) :
    print(s)
    gex = pg.read_input(f"/projects/home/nealpsmith/projects/moon_juliana/data/{s}_GEX/raw_feature_bc_matrix.h5")
    pg.qc_metrics(gex, mito_prefix="mt-", min_genes=500, percent_mito=10)
    qc_anndata = gex.copy()
    qc_anndata = qc_anndata[qc_anndata.obs["n_genes"] > 100]
    data = qc_anndata.obs
    x = data["n_genes"]
    y = data["percent_mito"]
    ax[num].hexbin(x, y, mincnt=1, xscale="log", edgecolors="none")
    ax[num].set_xticks([10, 100, 1000])
    ax[num].get_xaxis().set_major_formatter(mpl.ticker.ScalarFormatter())
    ax[num].axvline(500, color="red")
    ax[num].axhline(10, color="red")
    ax[num].set_ylim([0, 40])
    ax[num].set(title=s)
fig.text(0.5, 0.03, 'number of genes', ha='center', size=12)
fig.text(0.01, 0.5, 'percent mitochondrial UMIs', va='center', rotation='vertical', size=12)
fig
```

<img src="figure_s5_files/figure-gfm/figure_s5a-1.png" width="384" />

``` python

all_data = pg.read_input("/projects/home/nealpsmith/projects/moon_juliana/data/all_data_concatenated.zarr")

fig, ax = plt.subplots(nrows=2, ncols=1, figsize=(3, 6))
ax = ax.ravel()
for num, ab in enumerate(["CD4_protein", "CD8a_protein"]):
    plot_df = all_data.obs[[ab, "sample"]]

    sns.histplot(data=plot_df, x=ab, hue="sample", ax=ax[num], bins=100)
    ax[num].set_xlabel(f"log({ab})")
    ax[num].set_ylabel("# of cells")
    if num != 0:
        ax[num].get_legend().remove()
fig.tight_layout()
fig
```

<img src="figure_s5_files/figure-gfm/fig_s5b-3.png" width="288" />

``` r
file_dict = list("cd4" = list("obs" = "/projects/home/nealpsmith/projects/moon_juliana/data/cd4_updated_obs.csv",
                              "colors" = c('1. Th1 : Ifng, Cxcr3' =  '#1f77b4',
                                             '2. Naive_Tcm : Ccr7, Sell' = '#ff7f0e',
                                             '3. Th2 : Gata3, Il13' = '#279e68',
                                             '4. Th2 : Gata3, Cxcr3' = '#d62728',
                                             '5. Th1 : Klf2, Itga4' = '#aa40fc',
                                             '6. Treg : Foxp3, Il2ra' = '#8c564b',
                                             '7. Tfh : Cxcr5, Pdcd1' = '#e377c2',
                                             '8. mito high' = '#b5bd61',
                                             '9. Obp-high : Obp1a, Obp2a' = '#17becf',
                                             '10. Th1 : Klrb1c, Zfp683' = '#aec7e8',
                                             '12. ISG : Isg15, Ifit1' = '#ffbb78',
                                             '14. proliferating : Mki67, Stmn1' = '#98df8a',
                                             '13. Th17 : Rorc, Il17a' = '#ff9896',
                                             '11. doublets' = '#c5b0d5')),
                 "cd8" = list("obs" = "/projects/home/nealpsmith/projects/moon_juliana/data/cd8_updated_obs.csv",
                              "colors" = c("1. Naive : Ccr7, Klf2" =  '#1f77b4',
                                           "2. CD8T : Gzmk, Tnfaip3-lo" = '#ff7f0e',
                                           "3. CD8T : Gzmk, Tnfaip3-hi" = '#279e68',
                                           "4. CD8T : Cd7, Klrg1" = '#d62728',
                                           "5. CD8T : Lgals3, Cish" = '#aa40fc',
                                           "6. high_mito" = '#8c564b',
                                           "7. CD8T : Ly6c2, Gzmm" = '#e377c2',
                                           "8. ISG : Isg15, Ifit3" = '#b5bd61',
                                           "9. OBP-high : Obp1a, Obp2a" = "#17becf",
                                           "10. proliferating : Mki67, Stmn1" = "#aec7e8",
                                           "11. doublets" = '#ffbb78')))

plot_list <- lapply(names(file_dict), function(lin){
  obs <- read.csv(file_dict[[lin]]$obs)

  perc_in_clust <- obs %>%
    dplyr::group_by(tissue, updated_annotation) %>%
    summarise(n_cells = n()) %>%
    group_by(tissue) %>%
    mutate(total_cells = sum(n_cells)) %>%
    mutate(perc_cells = n_cells / total_cells * 100)
  perc_in_clust$updated_annotation <- factor(perc_in_clust$updated_annotation, levels = mixedsort(unique(perc_in_clust$updated_annotation)))
  perc_in_clust$tissue <- factor(perc_in_clust$tissue, levels = c("Sp", "lung", "NM"))
  colors <- file_dict[[lin]]$colors
  p <- ggplot(perc_in_clust, aes(x = perc_cells, y = tissue, fill = updated_annotation)) +
    geom_bar(position = "stack", stat = "identity") +
    scale_fill_manual(values = colors) +
    xlab("% cells") +
    theme_classic(base_size = 20) +
    theme(legend.title = element_blank())
  return(p)
})

ggarrange(plotlist = plot_list)
```

![](figure_s5_files/figure-gfm/fig_s5d-5.png)<!-- -->

``` r
draw_heatmap <- function(mtx, meta, gene_list, width = 15, height = 3.8){
  plot_genes <- unlist(gene_list, use.names = FALSE)

  heatmap_data <- mtx[plot_genes,names(gene_list)]
  heatmap_data <- scale(t(heatmap_data))
  heatmap_data[heatmap_data > 2] <- 2

  heatmap_col_fun = colorRamp2(c(min(heatmap_data), 0, max(heatmap_data)), c("purple", "black", "yellow"))
  heatmap_lgd = Legend(col_fun = heatmap_col_fun, title = "z-score", legend_height = unit(4, "cm"), title_position = "topcenter")

  mean_genes <- meta[rownames(heatmap_data),] %>% .$n_genes
  mean_genes[mean_genes > 2000] <- 2000
  percent_mito <-  meta[rownames(heatmap_data),] %>% .$percent_mito
  gene_col_fun <- colorRamp2(c(min(mean_genes), max(mean_genes)), c("#1d111d", "#bbe7c8"))
  mito_col_fun <- colorRamp2(c(0, 3), c("white", "#FF0000"))
  gene_bar <-  rowAnnotation("mean # genes" = as.numeric(mean_genes),
                             "mean % mito" = as.numeric(percent_mito),
                             col = list("mean # genes" = gene_col_fun, "mean % mito" = mito_col_fun), show_legend = FALSE)
  gene_lgd <- Legend(col_fun = gene_col_fun, title = "# genes", legend_height = unit(4, "cm"), title_position = "topcenter")
  mito_lgd <- Legend(col_fun = mito_col_fun, title = "% mito", legend_height = unit(4, "cm"), title_position = "topcenter")

  lgd_list <- packLegend(heatmap_lgd, gene_lgd, mito_lgd, column_gap = unit(0.5,"cm"), direction = "horizontal")


  hmap <- Heatmap(heatmap_data, col = heatmap_col_fun, cluster_columns = FALSE, cluster_rows = FALSE,
          show_heatmap_legend = FALSE, right_annotation = gene_bar)

  draw(hmap, heatmap_legend_list =lgd_list)
}



mtx_list <- list("cd4" = list("mtx" = "/projects/home/nealpsmith/projects/moon_juliana/subcluster/cd4_harmonized/data/cd4_data_harmonized_pseudobulk_counts_by_updated_annotations.csv",
                              "meta" = "/projects/home/nealpsmith/projects/moon_juliana/subcluster/cd4_harmonized/data/cd4_data_harmonized_pseudobulk_meta_by_updated_annotations.csv",
                              "gene_list" = list('1. Th1 : Ifng, Cxcr3' = c("Nkg7", "Ccl5", "Cxcr3", "Ifng", "Tbx21"),
                                                 '2. Naive_Tcm : Ccr7, Sell' = c("Lef1", "Ccr7", "Sell"),
                                                 '3. Th2 : Gata3, Il13' = c("Bhlhe40","Fosl2", "Gata3", "Il13"),
                                                 '4. Th2 : Gata3, Cxcr3' = c("Ccr4","Ccr8"),
                                                 '5. Th1 : Klf2, Itga4' = c("Klf2", "Itga4"),
                                                 '6. Treg : Foxp3, Il2ra' = c("Foxp3", "Ctla4", "Il2ra"),
                                                 "7. Tfh : Cxcr5, Pdcd1" = c("Cxcr5", "Pdcd1", "Tox2"),
                                                 "8. mito high" = c(),
                                                 "9. Obp-high : Obp1a, Obp2a" = c("Obp1a", "Obp2a"),
                                                 "10. Th1 : Klrb1c, Zfp683" = c("Cd160", "Klrb1c", "Zfp683"),
                                                 "11. doublets" = c("Epcam", "Cd68"),
                                                 "12. ISG : Isg15, Ifit1" = c("Isg15", "Ifit1", "Isg20"),
                                                 "13. Th17 : Rorc, Il17a" = c( "Rorc", "Il17a", "Ccr6"),
                                                 "14. proliferating : Mki67, Stmn1" = c("Mki67", "Stmn1"))),
                 "cd8" = list("mtx" = "/projects/home/nealpsmith/projects/moon_juliana/subcluster/cd8_harmonized/data/cd8_data_harmonized_pseudobulk_counts_by_updated_annotations.csv",
                              "meta" = "/projects/home/nealpsmith/projects/moon_juliana/subcluster/cd8_harmonized/data/cd8_data_harmonized_pseudobulk_meta_by_updated_annotations.csv",
                              "gene_list" = list("1. Naive : Ccr7, Klf2" = c("Ccr7", "Sell", "Klf2"),
                                                 '2. CD8T : Gzmk, Tnfaip3-lo' = c("Ccl5", "Cxcr3", "Gzmk"),
                                                 '3. CD8T : Gzmk, Tnfaip3-hi' = c("Dusp5", "Tnfaip3"),
                                                 '4. CD8T : Cd7, Klrg1' = c("Klrg1", "Cd7","Xcl1"),
                                                 '5. CD8T : Lgals3, Cish' = c("Lgals3", "Cish"),
                                                 '6. high_mito' = c(),
                                                 '7. CD8T : Ly6c2, Gzmm' = c("Ly6c2", "Gzmm"),
                                                 "8. ISG : Isg15, Ifit3" = c("Isg15", "Ifit3", "Ifit1"),
                                                 "9. OBP-high : Obp1a, Obp2a" = c("Obp1a", "Obp2a"),
                                                 "10. proliferating : Mki67, Stmn1" = c("Mki67", "Stmn1"),
                                                 "11. doublets" = c("Gfy", "Epcam", "Cd81"))))

for(lin in names(mtx_list)){
  mtx <- read.csv(mtx_list[[lin]]$mtx, row.names = 1)
  meta <- read.csv(mtx_list[[lin]]$meta, row.names = 1)

  plot_genes_list <- mtx_list[[lin]]$gene_list

  # Sketchy, but works for now
  colnames(mtx) <- rownames(meta)

  norm_counts <- apply(mtx, 2, function(c){
    n_total <- sum(c)
    per_100k <- (c * 1000000) / n_total
    return(per_100k)
  })
  norm_counts <- log1p(norm_counts)

  draw_heatmap(norm_counts, meta, gene_list = plot_genes_list,
               width = 10, height = 3.8)
}
```

![](figure_s5_files/figure-gfm/fig_s5e_f-1.png)<!-- -->![](figure_s5_files/figure-gfm/fig_s5e_f-2.png)<!-- -->
