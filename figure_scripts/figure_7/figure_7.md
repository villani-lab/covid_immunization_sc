Figure 7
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

``` r
cd4_data <- read.csv("/projects/home/nealpsmith/projects/moon_juliana/data/cd4_updated_obs.csv")

clust_cols = c('1. Th1 : Ifng, Cxcr3' =  '#1f77b4',
                '2. Naive_Tcm : Ccr7, Sell' = '#ff7f0e',
                '3. Th2 : Gata3, Il13'= '#279e68',
                '4. Th2 : Gata3, Cxcr3' = '#d62728',
                '5. Th1 : Klf2, Itga4' = '#aa40fc',
                '6. Treg : Foxp3, Il2ra' = '#8c564b',
                '7. Tfh : Cxcr5, Pdcd1' = '#e377c2',
                '8. mito high' = '#b5bd61',
                '9. Obp-high = Obp1a, Obp2a' = '#17becf',
                '10. Th1 : Klrb1c, Zfp683' = '#aec7e8',
                '12. ISG : Isg15, Ifit1' = '#ffbb78',
                '14. proliferating : Mki67, Stmn1' = '#98df8a',
                '13. Th17 : Rorc, Il17a' = '#ff9896',
                '11. doublets' = '#c5b0d5')

expanded_data <- cd4_data %>%
  dplyr::filter(expanded_t == "True") %>%
  dplyr::select(updated_annotation, TRB_cdr3, tissue, tetramer_case_long)

expanded_data$tet_pos <- ifelse(grepl("pos", expanded_data$tetramer_case_long), "yes", "no")
cd4_data$tet_pos <- ifelse(grepl("pos", cd4_data$tetramer_case_long), "yes", "no")

tet_pos_clones <- expanded_data %>%
  dplyr::filter(tet_pos == "yes") %>% .$TRB_cdr3 %>% unique()


exp_tet_pos_counts <- cd4_data %>%
  dplyr::filter(TRB_cdr3 %in% tet_pos_clones) %>%
  group_by(tet_pos, TRB_cdr3) %>%
  summarise(n_cells = n()) %>%
  ungroup() %>%
  complete(TRB_cdr3, tet_pos, fill = list(n_cells=0)) %>%
  group_by(TRB_cdr3) %>%
  mutate(n_total = sum(n_cells)) %>%
  mutate(perc_clone = n_cells / n_total * 100)


true_tet_pos <- exp_tet_pos_counts %>% dplyr::filter(tet_pos == "yes", perc_clone > 50) %>% .$TRB_cdr3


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

tet_assignments <- tet_pos_clones_tet_counts %>%
  group_by(variable) %>%
  arrange(variable, value) %>%
  dplyr::filter(value > 5) %>%
  dplyr::select(TRB_cdr3, variable)
tet_assignments$tcr_assign <- paste(tet_assignments$TRB_cdr3, tet_assignments$variable, sep = ":")

## How about by tissue and cluster ##
true_tet_pos_tissue_clust_perc <- cd4_data %>%
  dplyr::filter(TRB_cdr3 %in% tet_assignments$TRB_cdr3) %>%
  group_by(TRB_cdr3, tissue, updated_annotation) %>%
  summarise(n_cells = n()) %>%
  group_by(TRB_cdr3, tissue) %>%
  mutate(total_cells = sum(n_cells)) %>%
  mutate(percent_cells = n_cells / total_cells * 100) %>%
  dplyr::left_join(tet_assignments %>% dplyr::select(TRB_cdr3, tcr_assign), by = "TRB_cdr3")
true_tet_pos_tissue_clust_perc$tissue <- factor(true_tet_pos_tissue_clust_perc$tissue, levels = c("NM", "lung", "Sp"))
true_tet_pos_tissue_clust_perc$variable <- factor(true_tet_pos_tissue_clust_perc$variable,
                                                 levels = c("S63_pos", "S301_pos","S1104_pos"))
true_tet_pos_tissue_clust_perc$updated_annotation <- factor(true_tet_pos_tissue_clust_perc$updated_annotation,
                                                            levels = mixedsort(unique(true_tet_pos_tissue_clust_perc$updated_annotation)))
ggplot(true_tet_pos_tissue_clust_perc, aes(x = percent_cells, y = TRB_cdr3, fill = updated_annotation)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = clust_cols) +
  facet_grid(variable~tissue, scales = "free", space = "free") +
  xlab("% of clone") +
  ylab("TCR-beta") +
  theme_classic(base_size = 20)
```

![](figure_7_files/figure-gfm/figure_7a-1.png)<!-- -->

``` r
meta <- read.csv("/projects/home/nealpsmith/projects/moon_juliana/data/pseudobulk_by_expanded_tet_pos_tcr_clone_and_tissue_meta.csv",
                 row.names = 1)
mtx <- read.csv("/projects/home/nealpsmith/projects/moon_juliana/data/pseudobulk_by_expanded_tet_pos_tcr_clone_and_tissue_mtx.csv",
                row.names = 1)
percentages <- read.csv("/projects/home/nealpsmith/projects/moon_juliana/data/perc_by_tissue_tet_call.csv")
colnames(percentages)[colnames(percentages) == "featurekey"] <- "gene"

norm_mtx <- apply(mtx, 2, function(c){
  n_total <- sum(c)
  per_100k <- (c * 1000000) / n_total
  return(per_100k)
})
norm_mtx <- log1p(norm_mtx)

gene_list <- list("th_genes" = c("Il5", "Il13", "Gata3", "Tbx21", "Ifng", "Tnf", "Bcl6", "Cxcr5", "Pdcd1"),
                  "trm_genes" = c("Itgae", "Cd69", "Cxcr6", "Itga1", "Rgs1", "Zfp683", "P2rx7", "Bhlhe40"))

gs <- "th_genes"
genes <- gene_list[[gs]]
plot_data <- norm_mtx[genes,] %>%
    t() %>% as.data.frame %>% rownames_to_column() %>%
    reshape2::melt(id.vars = c("rowname")) %>%
    `colnames<-`(c("rowname", "gene", "value")) %>%
    dplyr::left_join(meta %>% rownames_to_column(), by = "rowname")
plot_data$variable <- factor(plot_data$variable, levels = rev(c("S63_pos", "S301_pos", "S1104_pos")))
plot_list <- list()
for (ts in unique(plot_data$tissue)){
p <- ggplot(plot_data %>% dplyr::filter(tissue == ts), aes(x = value, y = gene, fill = variable)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.9) +
  geom_point(pch = 21, position = position_jitterdodge()) +
  xlab("logCPM") +
  ggtitle(ts) +
  scale_fill_manual(values = c("S63_pos" = "#fde953", "S301_pos" = "#f15f6b", "S1104_pos" = "#406792")) +
  scale_x_continuous(limits = c(0, max(plot_data$value) + 0.5)) +
  theme_classic(base_size = 20)

  plot_list <- c(plot_list, list(p))

}

ggarrange(plotlist = plot_list, common.legend = TRUE, ncol = 3)
```

![](figure_7_files/figure-gfm/fig_7b-1.png)<!-- -->
