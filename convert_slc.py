import scanpy as sc
import pandas as pd
import anndata as ad
import numpy as np
from Ensembl_converter import EnsemblConverter

def convert_slc():
    slc_csv = pd.read_csv("C:/Users/maria/Downloads/SLC_annotation.csv", skiprows = 1)
    slc_csv = slc_csv.drop('sort id', axis = 1)
    slc_csv.set_index('HGNC symbol', inplace = True)
    #print(slc_csv)
    slc_dict = slc_csv.to_dict() #in the format dict[column][index]
    return slc_csv, slc_dict

if __name__ == "__main__":
    slc_csv, slc_dict = convert_slc()
