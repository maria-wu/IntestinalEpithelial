import scanpy as sc
import pandas as pd
import anndata as ad

Epi_SI_AP = sc.read_h5ad('C:/Users/maria/Downloads/objects_pangi/h5ad/healthy_reference/23_Healthy_Pan-GI_atlas_Epi_SI_AP_20241119.h5ad')
Epi_LI_AP = sc.read_h5ad('C:/Users/maria/Downloads/objects_pangi/h5ad/healthy_reference/28_Healthy_Pan-GI_atlas_Epi_LI_AP_20241119.h5ad')

print(Epi_SI_AP)

print(Epi_SI_AP.obs['organ_unified'].value_counts())
print(Epi_LI_AP.obs['organ_unified'].value_counts())

print("Level 1 annotations:")
print(Epi_SI_AP.obs['level_1_annot'].value_counts())

print("\nLevel 2 annotations:")
print(Epi_SI_AP.obs['level_2_annot'].value_counts())

print("\nLevel 3 annotations:")
print(Epi_SI_AP.obs['level_3_annot'].value_counts())

print(Epi_LI_AP.layers['counts'].max())