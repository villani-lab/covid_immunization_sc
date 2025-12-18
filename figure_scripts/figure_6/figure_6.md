Figure 6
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

cd8_data = pg.read_input('/projects/home/nealpsmith/projects/moon_juliana/data/cd8_data_with_tcr_expanded_info.zarr')
exp_tcr_data_cd8 = cd8_data[cd8_data.obs["expanded_t"] == "True"].copy()

# Lets filter doublets/obp-high
exp_tcr_data_cd8 = exp_tcr_data_cd8[np.logical_not(exp_tcr_data_cd8.obs["annotation_v1"].isin(['OBP-high', 'doublets']))].copy()

cd4_data = pg.read_input('/projects/home/nealpsmith/projects/moon_juliana/data/cd4_data_with_tcr_expanded_info.zarr')
exp_tcr_data = cd4_data[cd4_data.obs["expanded_t"] == "True"].copy()
# Lets filter doublets/obp-high
exp_tcr_data = exp_tcr_data[np.logical_not(exp_tcr_data.obs["updated_annotation"].isin(['9. Obp_high', '11. doublets']))].copy()

gene_cats = {"cytokines" : ["Il2", "Il4", "Il5", "Il10", "Il13", "Il15", "Il16", "Il17f", "Ifng", "Tnf", "Tgfb1",
                            "Ccl3", "Ccl4", "Ccl5", "Cxcl10", "Gzma", "Gzmb", "Gzmk"],
                     "chemokine_receptors" : ["Ccr2","Ccr4","Ccr5","Ccr6","Ccr7","Ccr8",
                                               "Cxcr3","Cxcr4","Cxcr5","Cxcr6","Cx3cr1"],
                          "transcription_factors" : ["Tbx21", "Gata3", "Rorc", "Foxp3", "Bcl6"]}

category = "chemokine_receptors"
genes =  gene_cats[category]
simple_cd8_data = exp_tcr_data_cd8.copy()
simple_cd8_data.obsm.clear()
simple_cd8_data.obsp.clear()
simple_cd8_data.varm.clear()
simple_cd8_data.uns.clear()
simple_cd8_data.var = simple_cd8_data.var[["featureid"]]
simple_cd8_data.obs = simple_cd8_data.obs[["tissue", "Channel"]]
simple_cd8_data.obs["lineage"] = "cd8"
simple_cd8_data = simple_cd8_data[:,genes].copy()

simple_cd4_data = exp_tcr_data.copy()
simple_cd4_data.obsm.clear()
simple_cd4_data.obsp.clear()
simple_cd4_data.varm.clear()
simple_cd4_data.uns.clear()
simple_cd4_data.var = simple_cd4_data.var[["featureid"]]
simple_cd4_data.obs = simple_cd4_data.obs[["tissue", "Channel"]]
simple_cd4_data.obs["lineage"] = "cd4"
simple_cd4_data = simple_cd4_data[:,genes].copy()

combined_data = simple_cd4_data.to_anndata().concatenate(simple_cd8_data.to_anndata())
combined_data.obs["tissue_lineage"] = [f"{t}_{l}" for t, l in zip(combined_data.obs["tissue"], combined_data.obs["lineage"])]
plot = sc.pl.dotplot(combined_data, var_names=genes,
                     groupby="tissue_lineage", cmap="Blues", standard_scale="var",
                     categories_order=["NM_cd4", "lung_cd4", "Sp_cd4", "NM_cd8", "lung_cd8", "Sp_cd8"],
                     return_fig=True, show=False)
axes_dict = plot.get_axes()
axes_dict["mainplot_ax"].set_axisbelow(True)
axes_dict["mainplot_ax"].grid()
fig = plt.gcf()
fig.set_size_inches(len(genes) * 0.4, 3)
plt.subplots_adjust(left=0.2, bottom=0.2)
fig
```

<img src="figure_6_files/figure-gfm/figure_6a-1.png" width="422" />
