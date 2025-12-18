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
library(alakazam)
library(fgsea)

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

``` r
cd4_data <- read.csv("/projects/home/nealpsmith/projects/moon_juliana/data/cd4_updated_obs.csv")

filter_annots <- c("11. doublets", "9. Obp-high : Obp1a, Obp2a")
cd4_data <- cd4_data %>%
  dplyr::filter(!updated_annotation %in% filter_annots)

## Okay originally defined expanded clones based on tissue, but want to include all tissues for bars ##
expanded_cd4_tcrs <- cd4_data %>%
  dplyr::filter(expanded_t == "True") %>%
  dplyr::select(TRB_cdr3) %>%
  distinct() %>%
  .$TRB_cdr3

tissue_cols <- c("NM" = "#6965a5",
                "lung" = "#019f73",
                "Sp" = "#d85f02")

clust_cols = c('1. Th1 : Ifng, Cxcr3' =  '#1f77b4',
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
                '11. doublets' = '#c5b0d5')

cd4_expanded_tissue_clust_perc <- cd4_data %>%
  dplyr::filter(TRB_cdr3 %in% expanded_cd4_tcrs) %>%
  # dplyr::filter(TRB_cdr3 %in% tet_assignments$TRB_cdr3) %>%
  group_by(TRB_cdr3, tissue, updated_annotation) %>%
  summarise(n_cells = n()) %>%
  ungroup() %>%
  complete(TRB_cdr3, tissue, updated_annotation, fill = list(n_cells = 0)) %>%
  group_by(TRB_cdr3, tissue) %>%
  mutate(total_cells = sum(n_cells)) %>%
  mutate(percent_cells = n_cells / total_cells * 100) %>%
  dplyr::filter(!updated_annotation %in% filter_annots)

cd4_expanded_tissue_clust_perc$tissue <- factor(cd4_expanded_tissue_clust_perc$tissue, levels = c("NM", "lung", "Sp"))

prop_df <- cd4_data %>%
  dplyr::filter(TRB_cdr3 %in% expanded_cd4_tcrs) %>%
  group_by(TRB_cdr3, tissue) %>%
  summarise(n_cells = n()) %>%
  group_by(TRB_cdr3) %>%
  mutate(total_cells = sum(n_cells)) %>%
  mutate(percent_cells = n_cells / total_cells * 100)
prop_df$tissue <- factor(prop_df$tissue,levels = c("NM", "lung", "Sp"))

# Now total clone size
clone_size_df <- cd4_data %>%
  dplyr::filter(TRB_cdr3 %in% expanded_cd4_tcrs) %>%
  group_by(TRB_cdr3) %>%
  summarise(n_cells = n())

# Set the order
order <- clone_size_df %>%
  arrange(desc(n_cells)) %>%
  .$TRB_cdr3
clone_size_df$TRB_cdr3 <- factor(clone_size_df$TRB_cdr3, levels = rev(order))
prop_df$TRB_cdr3 <- factor(prop_df$TRB_cdr3, levels = rev(order))

cd4_expanded_tissue_clust_perc$TRB_cdr3 <- factor(cd4_expanded_tissue_clust_perc$TRB_cdr3, levels = rev(order))

p_prop <- ggplot(prop_df, aes(x = percent_cells, y = TRB_cdr3, fill = tissue)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(values = tissue_cols) +
  xlab("% of clone") +
  ylab("TCR-beta") +
  theme_classic(base_size = 20)

p_size <- ggplot(clone_size_df, aes(x = n_cells, y = TRB_cdr3)) +
  geom_bar(stat = "identity") +
  theme_classic(base_size = 20) +
  ylab("") + xlab("Clone size (# cells)") +
  theme(axis.text.y = element_blank(),
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
        panel.background = element_rect(fill = "transparent", colour = NA),
        plot.background = element_rect(fill = "transparent", colour = NA))

tissue_plots <- lapply(unique(cd4_expanded_tissue_clust_perc$tissue), function(tis){
  p <- ggplot(cd4_expanded_tissue_clust_perc %>% dplyr::filter(tissue == tis),
              aes(x = percent_cells, y = TRB_cdr3, fill = updated_annotation)) +
    geom_bar(stat = "identity") +
    scale_fill_manual(values = clust_cols) +
    # facet_wrap(~tissue) +
    xlab("% of clone") +
    ylab("") +
    ggtitle(tis) +
    theme_classic(base_size = 20) +
     theme(axis.text.y = element_blank(),
           axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
           legend.position = "bottom", legend.title = element_blank(),
           panel.background = element_rect(fill = "transparent", colour = NA),
     plot.background = element_rect(fill = "transparent", colour = NA))
  if (tis != "NM"){
    p <- p +
      guides(fill = "none")
  }

  return(p)
})

plot_list <- c(list(p_prop), tissue_plots, list(p_size))

ggarrange(plotlist = plot_list, align = "h", legend = "bottom", ncol = 5,
          common.legend = FALSE, widths = c(0.3, 0.18, 0.18, 0.18, 0.16))
```

![](figure_s5_files/figure-gfm/fig_s5g-1.png)<!-- -->

``` r
cd8_data <- read.csv("/projects/home/nealpsmith/projects/moon_juliana/data/cd8_updated_obs.csv")
cd8_data$updated_annotation <- factor(cd8_data$updated_annotation, levels = mixedsort(unique(cd8_data$updated_annotation)))
filter_annots <- c("11. doublets", "9. CD8T OBP-high : Obp1a, Obp2a")

cd8_data <- cd8_data %>%
  dplyr::filter(!updated_annotation %in% filter_annots)

expanded_cd8_tcrs <- cd8_data %>%
  dplyr::filter(expanded_t == "True") %>%
  dplyr::select(TRB_cdr3) %>%
  distinct() %>%
  .$TRB_cdr3

clust_cols_cd8 <- c('1. Naive : Ccr7, Klf2' =  '#1f77b4',
                '2. CD8T : Gzmk, Tnfaip3-lo' = '#ff7f0e',
                '3. CD8T : Gzmk, Tnfaip3-hi' = '#279e68',
                '4. CD8T : Cd7, Klrg1' = '#d62728',
                '5. CD8T : Lgals3, Cish' = '#aa40fc',
                '6. mito high' ='#8c564b',
                '7. CD8T : Ly6c2, Gzmm' = '#e377c2',
                '8. ISG : Isg15, Ifit3' = '#b5bd61',
                '9. OBP-high : Obp1a, Obp2a' = '#17becf',
                '10. proliferating : Mki67, Stmn1' = '#aec7e8',
                '11. doublets' = '#ffbb78')



cd8_expanded_tissue_clust_perc <- cd8_data %>%
  dplyr::filter(TRB_cdr3 %in% expanded_cd8_tcrs) %>%
  # dplyr::filter(TRB_cdr3 %in% tet_assignments$TRB_cdr3) %>%
  group_by(TRB_cdr3, tissue, updated_annotation) %>%
  summarise(n_cells = n()) %>%
  ungroup() %>%
  complete(TRB_cdr3, tissue, updated_annotation, fill = list(n_cells = 0)) %>%
  group_by(TRB_cdr3, tissue) %>%
  mutate(total_cells = sum(n_cells)) %>%
  mutate(percent_cells = n_cells / total_cells * 100) %>%
  dplyr::filter(!updated_annotation %in% filter_annots)

cd8_expanded_tissue_clust_perc$tissue <- factor(cd8_expanded_tissue_clust_perc$tissue, levels = c("NM", "lung", "Sp"))

# CD8
prop_df <- cd8_data %>%
  dplyr::filter(TRB_cdr3 %in% expanded_cd8_tcrs) %>%
  group_by(TRB_cdr3, tissue) %>%
  summarise(n_cells = n()) %>%
  group_by(TRB_cdr3) %>%
  mutate(total_cells = sum(n_cells)) %>%
  mutate(percent_cells = n_cells / total_cells * 100)
prop_df$tissue <- factor(prop_df$tissue,levels = c("NM", "lung", "Sp"))

# Now total clone size
clone_size_df <- cd8_data %>%
  dplyr::filter(TRB_cdr3 %in% expanded_cd8_tcrs) %>%
  group_by(TRB_cdr3) %>%
  summarise(n_cells = n())

# Set the order
order <- clone_size_df %>%
  arrange(desc(n_cells)) %>%
  .$TRB_cdr3
clone_size_df$TRB_cdr3 <- factor(clone_size_df$TRB_cdr3, levels = rev(order))
prop_df$TRB_cdr3 <- factor(prop_df$TRB_cdr3, levels = rev(order))
cd8_expanded_tissue_clust_perc$TRB_cdr3 <- factor(cd8_expanded_tissue_clust_perc$TRB_cdr3, levels = rev(order))


p_prop <- ggplot(prop_df, aes(x = percent_cells, y = TRB_cdr3, fill = tissue)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(values = tissue_cols) +
  xlab("% of clone") +
  theme_classic(base_size = 20) +
  theme(panel.background = element_rect(fill = "transparent", colour = NA),
           plot.background = element_rect(fill = "transparent", colour = NA))

p_size <- ggplot(clone_size_df, aes(x = n_cells, y = TRB_cdr3)) +
  geom_bar(stat = "identity") +
  theme_classic(base_size = 20) +
  ylab("") + xlab("Clone size (# cells)") +
  theme(axis.text.y = element_blank(),
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
        panel.background = element_rect(fill = "transparent", colour = NA),
        plot.background = element_rect(fill = "transparent", colour = NA))

tissue_plots <- lapply(unique(cd8_expanded_tissue_clust_perc$tissue), function(tis){
  p <- ggplot(cd8_expanded_tissue_clust_perc %>% dplyr::filter(tissue == tis),
              aes(x = percent_cells, y = TRB_cdr3, fill = updated_annotation)) +
    geom_bar(stat = "identity") +
    scale_fill_manual(values = clust_cols_cd8) +
    # facet_wrap(~tissue) +
    xlab("% of clone") +
    ylab("") +
    ggtitle(tis) +
    theme_classic(base_size = 20) +
     theme(axis.text.y = element_blank(),
           axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
           legend.position = "bottom", legend.title = element_blank(),
           panel.background = element_rect(fill = "transparent", colour = NA),
           plot.background = element_rect(fill = "transparent", colour = NA))
  if (tis != "NM"){
    p <- p +
      guides(fill = "none")
  }

  return(p)
})

plot_list <- c(list(p_prop), tissue_plots, list(p_size))

ggarrange(plotlist = plot_list, align = "h", legend = "bottom", ncol = 5,
          common.legend = FALSE, widths = c(0.3, 0.18, 0.18, 0.18, 0.16))
```

![](figure_s5_files/figure-gfm/fig_s5h-1.png)<!-- -->

``` r
lin_df_list <- list("CD4" = cd4_data, "CD8" = cd8_data)
plot_list <- lapply(names(lin_df_list), function(x){

  div_df <- lin_df_list[[x]] %>%
    dplyr::select(tissue, TRB_cdr3) %>%
    dplyr::filter(TRB_cdr3 != "") %>%
    `colnames<-`(c("tissue", "clone_id"))
  div <- alphaDiversity(div_df, group = "tissue", nboot = 100, min_n = 100)

  p <- ggplot(div@diversity, aes(x = q, y = d, group = tissue, color = tissue)) +
    geom_line() +
    # facet_wrap(~subj) +
    # scale_color_manual(values = c("red", "blue")) +
    ggtitle("Hill diversity index") + baseTheme() +
    xlab("q") + ylab("d") +
    ggtitle(x) +
    theme_classic(base_size = 20) +
    scale_color_manual(values = tissue_cols)
    theme(legend.title = element_blank())
  return(p)
})

ggarrange(plotlist = plot_list)
```

![](figure_s5_files/figure-gfm/fig_s5i-1.png)<!-- -->

``` r
all_gsea_res <- read.csv("/projects/home/nealpsmith/projects/moon_juliana/data/tcr/all_gsea_res_expanded_true_by_tissue.csv")

all_gsea_res %>%
  dplyr::filter(pathway == "KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION")
```

    ##                                       pathway         pval        padj
    ## 1 KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION 0.1796861528 0.418223428
    ## 2 KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION 0.1705750977 0.460049717
    ## 3 KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION 0.0003527337 0.007970104
    ## 4 KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION 0.0033483768 0.040515359
    ## 5 KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION 0.2803347280 0.513947001
    ## 6 KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION 0.0006042296 0.007311178
    ##           ES       NES nMoreExtreme size
    ## 1  0.2942739  1.171616         1041   93
    ## 2  0.2818252  1.167045          610   91
    ## 3 -0.5756914 -2.453731            0   80
    ## 4  0.4167620  1.623713           22   88
    ## 5 -0.2853410 -1.104501         2009   88
    ## 6 -0.4433708 -1.803379            1   88
    ##                                                                                                                                                                                                                                                                                 leadingEdge
    ## 1                                                                                                                              TNFRSF18|XCL2|XCL1|TNFSF10|IL10RA|TNFRSF1A|IFNGR1|VEGFB|CXCL10|IL2RB|FASLG|TNFRSF4|IL20RB|IL17RB|TNFRSF9|IL10|PDGFB|BMP7|IL12RB1|IL2|IFNG|CRLF2|TNFSF13B|LTB
    ## 2                                                                                                                                                       CXCR4|TNFSF9|CD40LG|IL2RG|IL18R1|CSF1|CSF2|IL2RA|TNFRSF1B|CCR2|IL5|TNFSF11|IL15|TGFB1|CXCR6|BMPR1A|IL7R|IL10RB|CCR8|OSM|IL13|TGFBR1
    ## 3                                         CXCR6|CCR8|IFNGR1|XCL1|XCL2|FASLG|CCL4|CCL4L2|CXCR3|IFNG|IL10RB|TNFRSF1B|CSF1|TNF|CD40LG|TNFRSF18|CCL18|CCL3|CCL3L1|CCL3L3|IL21R|IL4R|CCR5|IFNAR2|TGFB1|TNFSF11|TNFRSF9|TNFSF9|CRLF2|CXCR4|IL13|IL2|IL2RB|IL12RB2|TNFSF10|IL10RA|TNFRSF1A|TNFRSF4
    ## 4                                                                                         XCL2|XCL1|CRLF2|FASLG|CXCL10|CCL4L2|CCL4|TNFRSF9|CCL3L3|CCL3L1|CCL3|CCL18|IFNG|TNFSF10|IL10RA|CSF2|TNFRSF14|CSF2RA|ACVR1B|IL21R|IL11RA|ACVR2A|TNFRSF10D|CCR8|TNFRSF18|CCR9|CXCR5|CCL27|IL10|IL2RB
    ## 5                                                                                        IL10RA|XCL1|XCL2|CXCL10|RELT|TNFRSF9|IL6R|TNFRSF14|TNFSF8|IL20RB|CXCR5|CCL27|IL17RA|FASLG|TNFRSF13C|CCL18|CCL3|CCL3L1|CCL3L3|IL18|CCL4|CCL4L2|CCR7|CSF2RA|CRLF2|CSF2|TNFSF13B|IL2RB|IL11RA|IL18RAP
    ## 6 CXCR6|TNF|CCL4|CCL4L2|IL21R|CSF1|XCL1|XCL2|TNFSF11|TNFSF10|IFNG|CCL18|CCL3|CCL3L1|CCL3L3|TNFRSF1B|LTA|FASLG|CCR8|TGFB1|IFNAR2|CD40LG|IL4R|CRLF2|CCR5|TNFSF9|PLEKHO2|CXCR3|CSF2|TGFBR2|BMPR2|IFNGR1|TNFRSF18|CXCL10|TNFRSF9|IL12RB2|BMPR1A|CCR9|VEGFB|FAS|TNFRSF1A|IL2|ACVR1B|ACVR2A|CXCR4
    ##   lineage tissue gset_source
    ## 1     cd4     NM        KEGG
    ## 2     cd4   lung        KEGG
    ## 3     cd4     Sp        KEGG
    ## 4     cd8     NM        KEGG
    ## 5     cd8   lung        KEGG
    ## 6     cd8     Sp        KEGG

``` r
plot_pathways = c("HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE",
                  "KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION", "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
                  "KEGG_LEUKOCYTE_TRANSENDOTHELIAL_MIGRATION",
                  "HALLMARK_IL2_STAT5_SIGNALING", "KEGG_CELL_ADHESION_MOLECULES_CAMS",
                  "KEGG_T_CELL_RECEPTOR_SIGNALING_PATHWAY", "HALLMARK_APOPTOSIS",
                  "KEGG_WNT_SIGNALING_PATHWAY", "HALLMARK_WNT_BETA_CATENIN_SIGNALING",
                  "seumois_Th1", "seumois_IFN", "seumois_Th17", "scott_immunity_cd8_trm", "Swarnalekha_sci_imm_cd4_trm")


order <- c("HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE","seumois_IFN",
           "KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION",
           "seumois_Th1", "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
           "HALLMARK_IL2_STAT5_SIGNALING", "HALLMARK_APOPTOSIS",
           "KEGG_CELL_ADHESION_MOLECULES_CAMS",
           "KEGG_LEUKOCYTE_TRANSENDOTHELIAL_MIGRATION", "KEGG_T_CELL_RECEPTOR_SIGNALING_PATHWAY", "seumois_Th17",
           "scott_immunity_cd8_trm", "Swarnalekha_sci_imm_cd4_trm",
           "HALLMARK_WNT_BETA_CATENIN_SIGNALING", "KEGG_WNT_SIGNALING_PATHWAY")
hmap_list <- NULL
for (lin in c("cd4", "cd8")){
  nes_mtx <- all_gsea_res %>%
    dplyr::filter(pathway %in% plot_pathways, lineage == lin) %>%
    dplyr::select(pathway, NES, tissue) %>%
    reshape2::dcast(pathway~tissue, value.var = "NES") %>%
    column_to_rownames("pathway") %>%
    dplyr::select(NM, lung, Sp)
  nes_mtx <- nes_mtx[order,]
  pval_mtx <- all_gsea_res %>%
    dplyr::filter(pathway %in% plot_pathways, lineage == lin) %>%
    dplyr::select(pathway, padj, tissue) %>%
    reshape2::dcast(pathway~tissue, value.var = "padj") %>%
    column_to_rownames("pathway") %>%
    dplyr::select(NM, lung, Sp)
  pval_mtx <- pval_mtx[order,]


  heatmap_col_fun = colorRamp2(c(min(nes_mtx), 0, max(nes_mtx)), c("#762A83", "white", "#1B7837"))
  fdr_func <- function(j, i, x, y, width, height, fill){
      if (pval_mtx[i,j] < 0.1 & nes_mtx[i,j] > 0){
        grid.circle(x = x, y = y, r = unit(1.5, "mm"),
                    gp = gpar(fill = 'grey', col = NA))
      }
    }
  hmap <- Heatmap(nes_mtx, name = "NES", col = heatmap_col_fun,cell_fun = fdr_func,
          cluster_rows = FALSE, cluster_columns = FALSE, column_title = lin,
                  row_names_gp = gpar(fontsize = 8), row_names_max_width = unit(15, "cm"))
  hmap_list <- hmap_list + hmap

}

draw(hmap_list)
```

![](figure_s5_files/figure-gfm/fig_sj-1.png)<!-- -->

``` r
multi_gsea_plot <- function(ranks, fgsea_res, gene_sets, title = "", color_list = NULL){

  # Perform the GSEA
  # fgsea_res <- fgsea(gene_sets, stats = ranks, nperm = 10000)

  # Plots
  plot_df <- data.frame()
  pathway_df <- data.frame()
  annot <- c()
  for (gset in names(gene_sets)){
    nes <- round(fgsea_res$NES[fgsea_res$pathway == gset], 3)
    pval <- round(fgsea_res$pval[fgsea_res$pathway == gset], 3)
    n_genes <- fgsea_res$size[fgsea_res$pathway == gset]
    annot <- c(annot, glue("{gset}\n NES : {nes}\n pval : {pval}"))

    rnk <- rank(-ranks)
    ord <- order(rnk)

    statsAdj <- ranks[ord]
    statsAdj <- sign(statsAdj) * (abs(statsAdj) ^ 1)
    statsAdj <- statsAdj / max(abs(statsAdj))

    pathway <- unname(as.vector(na.omit(match(gene_sets[[gset]], names(statsAdj)))))
    pathway <- sort(pathway)
    pathway_df <- rbind(pathway_df, data.frame(x = pathway, gs = gset))

    gseaRes <- calcGseaStat(statsAdj, selectedStats = pathway,
                              returnAllExtremes = TRUE)

    bottoms <- gseaRes$bottoms
    tops <- gseaRes$tops

    n <- length(statsAdj)
    xs <- as.vector(rbind(pathway - 1, pathway))
    ys <- as.vector(rbind(bottoms, tops))
    toPlot <- data.frame(x=c(0, xs, n + 1), y=c(0, ys, 0))
    toPlot$gset <- gset
    plot_df <- rbind(plot_df, toPlot)

  }
  # col_list <- c("red", "blue")
  # names(col_list) <- names(gset_list)
  p <-ggplot(plot_df, aes(x = x, y = y, group = gset, color = gset)) +
      # geom_point(color="blue", size=0.1) +
      geom_line() +
      geom_hline(yintercept=0, colour="black") +
      scale_y_continuous(expand = c(0.05,0.05)) +
      xlab("Rank") + ylab("Enrichment score") +
      # ggtitle(cl) +
      theme_classic(base_size = 20)
  if (is.null(color_list)){
    color_list <- scales::hue_pal()(length(gene_sets))
    names(color_list) <- names(gene_sets)
  }
  p <- p + scale_color_manual(values= color_list)

  y = max(plot_df$y) + 0.2
  for(an in annot){
    p <- p + annotate("text", label = an, x = length(ranks) - 5000, y  =y, hjust = 0)
    y <- y - 0.2
  }
  line_plots = list()
  for (gset in unique(pathway_df$gs)){
    p1 <- ggplot(pathway_df %>% dplyr::filter(gs == gset)) +
      geom_segment(mapping=aes(x=x, y=-0.15,
                               xend=x, yend=-0.25, color = gset),
                   size=0.4) +
      scale_color_manual(values= color_list[[gset]]) +
      theme_classic(base_size = 20) +
      theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank(),
            legend.text = element_blank(), legend.title = element_blank()) +
      guides(color = guide_legend(override.aes = list(linetype = 0))) # Funky way to totally hide legend

    line_plots <- c(line_plots, list(p1))
  }
  plot_list <- c(list(p), line_plots)
  all_plots = ggarrange(plotlist = plot_list, ncol = 1, align = "hv", heights = c(1, rep(0.35, length(gene_sets))))
  return(all_plots)
}

lung_vs_nm_res <- read.csv("/projects/home/nealpsmith/projects/moon_juliana/data/tcr/all_de_res_expanded_true_lung_vs_NM.csv")
lung_vs_nm_gsea <- read.csv("/projects/home/nealpsmith/projects/moon_juliana/data/tcr/lung_vs_nm_trm_gsea_res_expanded_true.csv")

## Trm gene set that we need to convert to human ##
mouse_to_human <- read.csv("/projects/home/nealpsmith/data/useful/human_to_mouse_genes.csv")

scott_immunity <- c("2900026A02Rik", "Cdh1", "Fgl2", "Xcl1", "Itgae", "Spsb1", "Chn2", "Styk1",
                    "Lzts1", "Isg20", "Tjp1", "Osgin1", "Krt83", "Calca", "Irf4", "Rgs1", "Pde4a",
                    "Rgs16", "Tnfsf11", "B4galnt4", "Csf1", "Ikzf2", "Igflr1", "Lyn", "Litaf",
                    "B3galt5", "Ppp2r2c", "AA467197", "Zswim4", "Ier5l", "Rhoq", "Gzma", "Rgs2",
                    "Pdcd1", "Tnfrsf9", "Bcl2a1d", "Isg15", "Smim3", "Itga1", "Tesc", "Cxcr6",
                    "Icos", "Uhrf2", "Rbpj", "Il21r", "Cmtm7", "Itgav")
Swarnalekha_sci_imm <- c("Tnfrsf4", "Crem", "Vps37b", "Cstb", "Nkg7", "Hspa1a", "Ccl5", "Areg", "H2afz", "Sub1",
                         "Ctla2a", "Ramp3", "Fth1", "Tnfrsf18", "Mt1", "H3f3b", "Hif1a", "Mmd", "Fam07b",
                         "Hilpda")

scott_immunity_human <- mouse_to_human %>%
  dplyr::filter(MGI.symbol %in% scott_immunity) %>% .$HGNC.symbol
Swarnalekha_sci_imm_human <-  mouse_to_human %>%
  dplyr::filter(MGI.symbol %in% Swarnalekha_sci_imm) %>% .$HGNC.symbol
trm_genes_sets <- list("cd8_Trm" = scott_immunity_human,
                       "cd4_Trm" = Swarnalekha_sci_imm_human)

gset_colors <- c("blue", "blue")
names(gset_colors) <- names(trm_genes_sets)
gsea_plot_list <- list()
for (lin in c("cd4", "cd8")){
  res <- lung_vs_nm_res %>%
      dplyr::filter(lineage == lin) %>%
      dplyr::select(gene, stat) %>%
      arrange(desc(stat)) %>%
      `colnames<-`(c("MGI.symbol", "stat")) %>%
      dplyr::left_join(mouse_to_human, by = "MGI.symbol") %>%
      dplyr::select(HGNC.symbol, stat) %>%
      na.omit() %>% deframe(.)

  p <- multi_gsea_plot(gene_sets = trm_genes_sets[glue("{lin}_Trm")],
                  fgsea_res = lung_vs_nm_gsea %>% dplyr::filter(lineage == lin),
                  ranks = res, color_list = gset_colors,
                  title = glue("{lin} lung vs NM"))
  gsea_plot_list <- c(gsea_plot_list, list(p))
  # ggsave(glue("/projects/home/nealpsmith/projects/moon_juliana/figures/tcr/{lin}/{lin}_lung_vs_NM_trm_gsea.pdf"),
  #        width = 10, height = 7, useDingbats = FALSE)

}

ggarrange(plotlist= gsea_plot_list)
```

![](figure_s5_files/figure-gfm/fig_s5k-1.png)<!-- -->

``` r
### DESeq2 on pseudobulk by clone ###
dset_list <- list("cd4" = list("meta" = "/projects/home/nealpsmith/projects/moon_juliana/data/cd4_pseudobulk_by_expanded_tcr_clone_and_tissue_meta.csv",
                               "mtx" = "/projects/home/nealpsmith/projects/moon_juliana/data/cd4_pseudobulk_by_expanded_tcr_clone_and_tissue_mtx.csv",
                               "perc" = "/projects/home/nealpsmith/projects/moon_juliana/data/cd4_perc_by_tissue_expanded_clones.csv"),
                  "cd8" = list("meta" = "/projects/home/nealpsmith/projects/moon_juliana/data/cd8_pseudobulk_by_expanded_tcr_clone_and_tissue_meta.csv",
                               "mtx" = "/projects/home/nealpsmith/projects/moon_juliana/data/cd8_pseudobulk_by_expanded_tcr_clone_and_tissue_mtx.csv",
                               "perc" = "/projects/home/nealpsmith/projects/moon_juliana/data/cd8_perc_by_tissue_expanded_clones.csv"))

full_meta <- data.frame()
full_mtx <- data.frame()

for (lin in c("cd4", "cd8")){
  print(lin)
  meta <- read.csv(dset_list[[lin]]$meta,
                 row.names = 1) %>%
    dplyr::select(n_cells, TRB_cdr3, tissue) %>%
    mutate("lineage" = lin)
  mtx <- read.csv(dset_list[[lin]]$mtx,
                row.names = 1)

  full_meta <- rbind(full_meta, meta)

  if (lin == "cd4"){
    full_mtx <- mtx
  } else {
    full_mtx <- full_mtx %>% rownames_to_column() %>%
      dplyr::left_join(mtx %>% rownames_to_column()) %>%
      column_to_rownames()
  }

}
```

    ## [1] "cd4"
    ## [1] "cd8"

``` r
full_mtx <- full_mtx %>%
  na.omit()


norm_mtx_full <- apply(full_mtx, 2, function(c){
  n_total <- sum(c)
  per_100k <- (c * 1000000) / n_total
  return(per_100k)
})
norm_mtx_full <- log1p(norm_mtx_full)

trm_genes <- c("Itgae", "Cd69", "Cxcr6", "Itga1", "Rgs1", "Zfp683", "P2rx7", "Bhlhe40")

plot_df <- norm_mtx_full[trm_genes,] %>% t() %>% as.data.frame() %>%
  rownames_to_column() %>%
  reshape2::melt(id.vars = "rowname") %>%
  dplyr::left_join(full_meta %>% rownames_to_column(), by = "rowname")

tissue_colors <- list("NM" = '#646197', "Sp" = '#d56328', "lung" = '#019d75')

ggplot(plot_df, aes(x = value, y = lineage, fill = tissue)) +
  geom_boxplot(alpha = 0.8) +
  geom_point(pch = 21, position = position_jitterdodge(jitter.width = 0.1)) +
  scale_fill_manual(values = tissue_colors) +
  facet_wrap(~variable, scales = "free_x") +
  xlab(glue("logCPM")) +
  theme_classic(base_size = 20)
```

![](figure_s5_files/figure-gfm/fig_s5l-1.png)<!-- -->
