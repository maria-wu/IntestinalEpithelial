import scanpy as sc
import pandas as pd
import anndata as ad
import numpy as np
import mygene
from Ensembl_converter import EnsemblConverter
from pangi import *

full_healthy, Epi_LI_FT, Epi_LI_ST, Epi_LI_AP, Epi_SI_FT, Epi_SI_ST, Epi_SI_AP = make_full_healthy()
slcs_only, slcs_only_adata = subset_slcs_only(full_healthy)

sc.pp.neighbors(slcs_only_adata, n_neighbors=15, n_pcs=30)
sc.tl.leiden(slcs_only_adata, resolution=1.0)

# Option 1: UMAP visualization (most common)
sc.tl.umap(slcs_only_adata)  # Compute UMAP coordinates
sc.pl.umap(slcs_only_adata, color='leiden')  # Draw it