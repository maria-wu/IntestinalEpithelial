import scanpy as sc
import pandas as pd
import anndata as ad
import numpy as np
from Ensembl_converter import EnsemblConverter
from pangi import *



def make_full():
    full_healthy, Epi_LI_FT, Epi_LI_ST, Epi_LI_AP, Epi_SI_FT, Epi_SI_ST, Epi_SI_AP = make_full_healthy()

    Disease_Epi_SI_AP = sc.read_h5ad('C:/Users/maria/Downloads/objects_pangi/h5ad/disease_extension/24_Extended_Pan-GI_atlas_Epi_SI_AP_20241119.h5ad')
    Disease_Epi_LI_AP = sc.read_h5ad('C:/Users/maria/Downloads/objects_pangi/h5ad/disease_extension/29_Extended_Pan-GI_atlas_Epi_LI_AP_20241119.h5ad')

    full = ad.concat([full_healthy, Disease_Epi_LI_AP, Disease_Epi_SI_AP], join='outer',
                             label='dataset', keys=['healthy', 'disease_LI', 'disease_SI'])
    print(full)
    full_healthy.var['gene_ids'] = Epi_LI_FT.var['gene_ids']

    #print(Disease_Epi_LI_AP.obs['disease'])
    #print(Disease_Epi_LI_AP.obs['donor_disease'])
    #print(Disease_Epi_SI_AP.obs['disease'])
    #print(Disease_Epi_SI_AP.obs['donor_disease'])
    return full, Epi_LI_FT, Epi_LI_ST, Epi_LI_AP, Epi_SI_FT, Epi_SI_ST, Epi_SI_AP, Disease_Epi_LI_AP, Disease_Epi_SI_AP