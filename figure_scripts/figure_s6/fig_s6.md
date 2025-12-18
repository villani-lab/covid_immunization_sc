Figure S6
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
library(ggalluvial)
library(alakazam)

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


def cite_kmeans(cite_dat, marker_name) :
    km = KMeans(n_clusters=2).fit(cite_dat.to_numpy().reshape(-1, 1))
    pred = km.labels_
    # pred = np.array(gmm.predict_proba(cite_dat.to_numpy().reshape(-1, 1)).round(3)[:,0] > threshold).astype(bool)
    # Define pos/neg
    pos_val = pd.DataFrame({"cite": cite_dat, "pred": pred}).\
        groupby("pred").\
        mean("cite").\
        idxmax()[0]
    call = [f"{marker_name}_pos" if n==pos_val else f"{marker_name}_neg" for n in pred]
    return(call)

cd4_tetramers = ["S301", "S63", "S1104"]
all_data = pg.read_input("/projects/home/nealpsmith/projects/moon_juliana/data/all_data_concatenated.zarr")

cutoff_vals = {}
for num, ab in enumerate(["S301", "S63", "S1104"]):
    cd4_data = all_data[(all_data.obs["cd4_cd8_call"] == "CD4_pos_CD8_neg")].copy()
    df = cd4_data.obs[[ab, "tissue"]]
    for t in set(all_data.obs["tissue"]):
        samp_df = df[df["tissue"] == t]
        # Get the cutoff value for the plot
        calls = cite_kmeans(samp_df[ab], marker_name=ab)
        samp_df["call"] = calls
        neg_data = samp_df[samp_df["call"] == f"{ab}_neg"]
        cutoff_vals[f"{t}_{ab}"] = max(neg_data[ab])
        # Okay now add to the data object
        all_data.obs.loc[all_data.obs['tissue'] == t, f"{ab}_call"] = cite_kmeans(
            all_data.obs.loc[all_data.obs["tissue"] == t, ab], marker_name=ab)

t = "S63"
# Get the max value for the tetramer
max_val = np.max(all_data.obs[t])
fig, ax = plt.subplots(nrows=3, ncols=2, figsize=(5, 8))
ax = ax.ravel()
fig.subplots_adjust(wspace=0.3, hspace=0.5)
for num, samp in enumerate(sorted(set(all_data.obs["sample"]))):
    s_dat = all_data[(all_data.obs["sample"] == samp) & (all_data.obs["cd4_cd8_call"] == "CD4_pos_CD8_neg")]
    tissue = samp.split("_")[0]
    cval = cutoff_vals[f"{tissue}_{t}"]
    x = s_dat.obs[t]
    y = s_dat.obs["CD4_protein"]
    ax[num].hexbin(x, y, mincnt=1, edgecolors="none")
    # ax[num].set_xticks([10, 100, 1000])
    # ax[num].get_xaxis().set_major_formatter(mpl.ticker.ScalarFormatter())
    # ax[num].axvline(500, color="red")
    # ax[num].axhline(10, color="red")
    ax[num].set_xlim([0, max_val])
    ax[num].set(title=samp)
    ax[num].axvline(x=cval, color="red")
for noplot in range(num + 1, len(ax)):
    ax[noplot].axis("off")
fig.text(0.5, 0.03, f'log({t} FBC counts)', ha='center', size=15)
fig.text(0.03, 0.5, 'log(CD4 FBC counts)', va='center', rotation='vertical', size=15)
fig.suptitle(f"{t} MHC-II tetramer vs CD4")
fig
```

<img src="fig_s6_files/figure-gfm/figure_s6a-1.png" width="480" />

``` python

t = "S301"
# Get the max value for the tetramer
max_val = np.max(all_data.obs[t])
fig, ax = plt.subplots(nrows=3, ncols=2, figsize=(5, 8))
ax = ax.ravel()
fig.subplots_adjust(wspace=0.3, hspace=0.5)
for num, samp in enumerate(sorted(set(all_data.obs["sample"]))):
    s_dat = all_data[(all_data.obs["sample"] == samp) & (all_data.obs["cd4_cd8_call"] == "CD4_pos_CD8_neg")]
    tissue = samp.split("_")[0]
    cval = cutoff_vals[f"{tissue}_{t}"]
    x = s_dat.obs[t]
    y = s_dat.obs["CD4_protein"]
    ax[num].hexbin(x, y, mincnt=1, edgecolors="none")
    # ax[num].set_xticks([10, 100, 1000])
    # ax[num].get_xaxis().set_major_formatter(mpl.ticker.ScalarFormatter())
    # ax[num].axvline(500, color="red")
    # ax[num].axhline(10, color="red")
    ax[num].set_xlim([0, max_val])
    ax[num].set(title=samp)
    ax[num].axvline(x=cval, color="red")
for noplot in range(num + 1, len(ax)):
    ax[noplot].axis("off")
fig.text(0.5, 0.03, f'log({t} FBC counts)', ha='center', size=15)
fig.text(0.03, 0.5, 'log(CD4 FBC counts)', va='center', rotation='vertical', size=15)
fig.suptitle(f"{t} MHC-II tetramer vs CD4")
fig
```

<img src="fig_s6_files/figure-gfm/fig_s6a_2-3.png" width="480" />

``` python

t = "S1104"
# Get the max value for the tetramer
max_val = np.max(all_data.obs[t])
fig, ax = plt.subplots(nrows=3, ncols=2, figsize=(5, 8))
ax = ax.ravel()
fig.subplots_adjust(wspace=0.3, hspace=0.5)
for num, samp in enumerate(sorted(set(all_data.obs["sample"]))):
    s_dat = all_data[(all_data.obs["sample"] == samp) & (all_data.obs["cd4_cd8_call"] == "CD4_pos_CD8_neg")]
    tissue = samp.split("_")[0]
    cval = cutoff_vals[f"{tissue}_{t}"]
    x = s_dat.obs[t]
    y = s_dat.obs["CD4_protein"]
    ax[num].hexbin(x, y, mincnt=1, edgecolors="none")
    # ax[num].set_xticks([10, 100, 1000])
    # ax[num].get_xaxis().set_major_formatter(mpl.ticker.ScalarFormatter())
    # ax[num].axvline(500, color="red")
    # ax[num].axhline(10, color="red")
    ax[num].set_xlim([0, max_val])
    ax[num].set(title=samp)
    ax[num].axvline(x=cval, color="red")
for noplot in range(num + 1, len(ax)):
    ax[noplot].axis("off")
fig.text(0.5, 0.03, f'log({t} FBC counts)', ha='center', size=15)
fig.text(0.03, 0.5, 'log(CD4 FBC counts)', va='center', rotation='vertical', size=15)
fig.suptitle(f"{t} MHC-II tetramer vs CD4")
fig
```

<img src="fig_s6_files/figure-gfm/fig_s6a_3-5.png" width="480" />

``` r
cd4_data <- read.csv("/projects/home/nealpsmith/projects/moon_juliana/data/cd4_updated_obs.csv")

filter_annots <- c("11. doublets", "9. Obp_high")
cd4_data <- cd4_data %>%
  dplyr::filter(!updated_annotation %in% filter_annots)


expanded_data <- cd4_data %>%
  dplyr::filter(expanded_t == "True") %>%
  dplyr::select(updated_annotation, TRB_cdr3, tissue, tetramer_case_long)

expanded_data$tet_pos <- ifelse(grepl("pos", expanded_data$tetramer_case_long), "yes", "no")
cd4_data$tet_pos <- ifelse(grepl("pos", cd4_data$tetramer_case_long), "yes", "no")

tet_pos_clones <- expanded_data %>%
  dplyr::filter(tet_pos == "yes") %>% .$TRB_cdr3 %>% unique()

## Groupby clones and see how often they are pos/neg ##
exp_tet_pos_counts <- cd4_data %>%
  dplyr::filter(TRB_cdr3 %in% tet_pos_clones) %>%
  group_by(tet_pos, TRB_cdr3) %>%
  summarise(n_cells = n()) %>%
  ungroup() %>%
  complete(TRB_cdr3, tet_pos, fill = list(n_cells=0)) %>%
  group_by(TRB_cdr3) %>%
  mutate(n_total = sum(n_cells)) %>%
  mutate(perc_clone = n_cells / n_total * 100)

order <- exp_tet_pos_counts %>% dplyr::filter(tet_pos == "yes") %>% arrange(perc_clone) %>% .$TRB_cdr3
exp_tet_pos_counts$TRB_cdr3 <- factor(exp_tet_pos_counts$TRB_cdr3, levels = order)
ggplot(exp_tet_pos_counts, aes(x = perc_clone, y = TRB_cdr3, fill = tet_pos)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = c("red", "blue")) +
  xlab("% of cells") +
  ggtitle("tet+ expanded clones") +
  theme_classic(base_size = 20)
```

![](fig_s6_files/figure-gfm/fig_s6d-7.png)<!-- -->

``` r
## Lets limit to just the clones that were >50% tet+ ##
true_tet_pos <- exp_tet_pos_counts %>% dplyr::filter(tet_pos == "yes", perc_clone > 50) %>% .$TRB_cdr3

## Now lets figure out which tetramer they are specific for ##
tets <- c("S301", "S63", "S1104")
tet_call_df <- data.frame(matrix(nrow = length(true_tet_pos), ncol = length(tets)), row.names = true_tet_pos) %>%
  `colnames<-`(tets)

tet_pos_clones_tet_counts <- lapply(c("S301_call", "S63_call", "S1104_call"), function(x){
  t <- strsplit(x, "_")[[1]][1]
  cd4_data %>%
    dplyr::filter(TRB_cdr3 %in% true_tet_pos, !!as.symbol(x) == glue("{t}_pos")) %>%
    dplyr::group_by(TRB_cdr3, !!as.symbol(x)) %>%
    summarise(n_cells = n()) %>%
    dplyr::select(TRB_cdr3, n_cells) %>%
    `colnames<-`(c("TRB_cdr3", glue("{t}_pos")))
}) %>%
  purrr::reduce(full_join, by = "TRB_cdr3") %>%
  replace(is.na(.), 0) %>%
  reshape2::melt(id.vars = c("TRB_cdr3"))
tet_pos_clones_tet_counts$variable <- factor(tet_pos_clones_tet_counts$variable, levels = rev(c("S63_pos", "S301_pos", "S1104_pos")))

order <- tet_pos_clones_tet_counts %>%
  group_by(variable) %>%
  arrange(variable, value) %>%
  dplyr::filter(value > 5) %>%
  .$TRB_cdr3 %>% unique()
tet_pos_clones_tet_counts$TRB_cdr3 <- factor(tet_pos_clones_tet_counts$TRB_cdr3, levels = rev(order))
ggplot(tet_pos_clones_tet_counts, aes(x = value, y = variable, fill = variable)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = c("S63_pos" = "#fde953", "S301_pos" = "#f15f6b",
                                "S1104_pos" = "#406792")) +
  facet_wrap(~TRB_cdr3, scales = "free_x") +
  xlab("# of cells") + ylab("") +
  theme_classic(base_size = 20)
```

![](fig_s6_files/figure-gfm/fig_s6e-1.png)<!-- -->

``` r
tet_assignments <- tet_pos_clones_tet_counts %>%
  group_by(variable) %>%
  arrange(variable, value) %>%
  dplyr::filter(value > 5) %>%
  dplyr::select(TRB_cdr3, variable)
tet_assignments$tcr_assign <- paste(tet_assignments$TRB_cdr3, tet_assignments$variable, sep = ":")



alluvial_data <- cd4_data %>%
  dplyr::filter(TRB_cdr3 %in% tet_assignments$TRB_cdr3) %>%
  group_by(TRB_cdr3, tissue) %>%
  summarise(n_cells = n()) %>%
  group_by(tissue) %>%
  mutate(total_cells = sum(n_cells)) %>%
  mutate(percent_cells = n_cells / total_cells * 100) %>%
  dplyr::left_join(tet_assignments %>% dplyr::select(TRB_cdr3, tcr_assign), by = "TRB_cdr3") %>%
  arrange(variable)
alluvial_data$variable <- factor(alluvial_data$variable, levels = c("S63_pos", "S301_pos", "S1104_pos"))
order <- alluvial_data %>%
  ungroup() %>%
  arrange(variable) %>%
  dplyr::select(TRB_cdr3, tcr_assign) %>%
  distinct() %>%
  .$TRB_cdr3
alluvial_data$TRB_cdr3 <- factor(alluvial_data$TRB_cdr3, levels = order)
alluvial_data$tissue <- factor(alluvial_data$tissue,levels = c("NM", "lung", "Sp"))
ggplot(alluvial_data, aes(x = tissue, y = percent_cells, stratum = TRB_cdr3, alluvium = TRB_cdr3, fill = variable)) +
  geom_flow(stat = "alluvium", lode.guidance = "frontback",
            color = "darkgray") +
  geom_stratum() +
  scale_fill_manual(values = c("S63_pos" = "#fde953", "S301_pos" = "#f15f6b", "S1104_pos" = "#406792")) +
  ylab("% cells") +
  xlab("") +
  # stat_stratum() +
  theme_classic(base_size = 20)
```

![](fig_s6_files/figure-gfm/fig_s6f-1.png)<!-- -->

``` r
cd4_data <- read.csv("/projects/home/nealpsmith/projects/moon_juliana/data/cd4_updated_obs.csv")
cd8_data <- read.csv("/projects/home/nealpsmith/projects/moon_juliana/data/cd8_updated_obs.csv")

div_df <- cd4_data %>%
  dplyr::select(tetramer_case_short, TRB_cdr3) %>%
  dplyr::filter(TRB_cdr3 != "") %>%
  `colnames<-`(c("tetramer_case_short", "clone_id"))
div <- alphaDiversity(div_df, group = "tetramer_case_short", nboot = 100, min_n = 100)

ggplot(div@diversity, aes(x = q, y = d, group = tetramer_case_short, color = tetramer_case_short)) +
  geom_line(size = 1.5) +
  # facet_wrap(~subj) +
  scale_color_manual(values = c("S63_pos" = "#fde953", "S301_pos" = "#f15f6b",
                                "S1104_pos" = "#406792", "tetramer_neg" = "grey")) +
  ggtitle("Hill diversity index") + baseTheme() +
  xlab("q") + ylab("d") +
  theme_classic(base_size = 20) +
  theme(legend.title = element_blank())
```

![](fig_s6_files/figure-gfm/fig_s6g-1.png)<!-- -->

``` r
clust_cols <- c('1. Th1 : Ifng, Cxcr3' =  '#1f77b4',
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

filter_annots <- c("11. doublets", "9. Obp-high : Obp1a, Obp2a")
cd4_data <- cd4_data %>%
  dplyr::filter(!updated_annotation %in% filter_annots)

tet_assignments <- read.csv("/projects/home/nealpsmith/projects/moon_juliana/data/expanded_tet_assignments.csv")


# Get list of non-tet expanded clones
tet_neg_expanded <- cd4_data %>%
  dplyr::filter(expanded_t == "True") %>%
  dplyr::filter(!TRB_cdr3 %in% tet_assignments$TRB_cdr3) %>%
  dplyr::select(TRB_cdr3) %>%
  distinct() %>%
  mutate(variable = "tet_negative") %>%
  mutate(tcr_assign = paste(TRB_cdr3, "tet_negative", sep = ":"))

tet_pos_and_neg_assignments <- rbind(tet_assignments, tet_neg_expanded)

perc_tet_call_in_clust_tissue <- cd4_data %>%
  dplyr::filter(TRB_cdr3 %in% tet_pos_and_neg_assignments$TRB_cdr3) %>%
  dplyr::select(TRB_cdr3, updated_annotation, tissue) %>%
  left_join(tet_pos_and_neg_assignments, by = "TRB_cdr3") %>%
  replace(is.na(.), "tet_negative") %>%
  group_by(variable, tissue, updated_annotation) %>%
  summarise(n_cells = n()) %>%
  group_by(variable, tissue) %>%
  mutate(total_cells = sum(n_cells)) %>%
  mutate(perc_cells = n_cells / total_cells * 100)

perc_tet_call_in_clust_tissue$tissue <- factor(perc_tet_call_in_clust_tissue$tissue, levels = c("NM", "lung", "Sp"))
perc_tet_call_in_clust_tissue$variable <- factor(perc_tet_call_in_clust_tissue$variable,
                                                 levels = c("tet_negative", "S1104_pos", "S301_pos", "S63_pos"))
perc_tet_call_in_clust_tissue$updated_annotation <- factor(perc_tet_call_in_clust_tissue$updated_annotation,
                                                           levels = mixedsort(unique(perc_tet_call_in_clust_tissue$updated_annotation)))
ggplot(perc_tet_call_in_clust_tissue, aes(x = perc_cells, y = variable, fill = updated_annotation)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = clust_cols) +
  facet_wrap(~tissue) +
  xlab("% expanded cells") +
  ylab("") +
  theme_classic(base_size = 15) +
  guides(fill=guide_legend(ncol=2))
```

![](fig_s6_files/figure-gfm/fig_s6h-1.png)<!-- -->
