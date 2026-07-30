import scanpy as sc
import pandas as pd
import anndata as ad
import numpy as np
from Ensembl_converter import EnsemblConverter

Epi_LI_FT = sc.read_h5ad('C:/Users/maria/Downloads/objects_pangi/h5ad/healthy_reference/31_Healthy_Pan-GI_atlas_Epi_LI_FT_20241119.h5ad')
Epi_LI_ST = sc.read_h5ad('C:/Users/maria/Downloads/objects_pangi/h5ad/healthy_reference/32_Healthy_Pan-GI_atlas_Epi_LI_ST_20241119.h5ad')
Epi_LI_AP = sc.read_h5ad('C:/Users/maria/Downloads/objects_pangi/h5ad/healthy_reference/28_Healthy_Pan-GI_atlas_Epi_LI_AP_20241119.h5ad')

Epi_SI_FT = sc.read_h5ad('C:/Users/maria/Downloads/objects_pangi/h5ad/healthy_reference/26_Healthy_Pan-GI_atlas_Epi_SI_FT_20241119.h5ad')
Epi_SI_ST = sc.read_h5ad('C:/Users/maria/Downloads/objects_pangi/h5ad/healthy_reference/27_Healthy_Pan-GI_atlas_Epi_SI_ST_20241119.h5ad')
Epi_SI_AP = sc.read_h5ad('C:/Users/maria/Downloads/objects_pangi/h5ad/healthy_reference/23_Healthy_Pan-GI_atlas_Epi_SI_AP_20241119.h5ad')

