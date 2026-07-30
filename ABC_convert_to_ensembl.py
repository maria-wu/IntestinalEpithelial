import scanpy as sc
import pandas as pd
import anndata as ad
import numpy as np
import mygene
from Ensembl_converter import EnsemblConverter

#converter = EnsemblConverter()
abc_csv = pd.read_csv("C:/Users/maria/Downloads/ABC_genes.csv", header=None)
print(abc_csv)
print(type(abc_csv))
abc_list = abc_csv.values.tolist()
abc_list_flat = [item for sublist in abc_list for item in sublist]
#print(abc_list_flat)

Epi_LI_AP = sc.read_h5ad('C:/Users/maria/Downloads/objects_pangi/h5ad/healthy_reference/28_Healthy_Pan-GI_atlas_Epi_LI_AP_20241119.h5ad')
#print(Epi_LI_AP)
#print(Epi_LI_AP.var['gene_ids'])

Epi_LI_AP_df = Epi_LI_AP.to_df()
#print(Epi_LI_AP_df['ABCD1'])

def find_ABC(anndata, abc):
    converter = EnsemblConverter()
    mg = mygene.MyGeneInfo()
    cols = []
    missed = []
    new_names = {}
    dataframe = anndata.to_df()
    print(dataframe.columns)
    converted_gene_names = []
    for gene in abc:
        if gene in dataframe.columns:
            cols.append(gene)
        else:
            print("No "+gene)
            missed.append(gene)
    if not cols:
        raise ValueError("No selected genes found")
    #print(cols)
   #missed_ensembl_ids = mg.querymany(missed, scopes="symbol", fields="ensembl.gene", species="human",qterms='list')
    remainder = ['TAP1', 'TAP2', 'CFTR']
    for gene in remainder:
        if gene in dataframe.columns:
            cols.append(gene)
        else:
            print("No " + gene)
    cols.append('EPCAM')
    abcs_only = anndata[:, cols].to_df()
    return abcs_only

abcs_df = find_ABC(Epi_LI_AP, abc_list_flat)
print(abcs_df)
