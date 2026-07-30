import scanpy as sc
import pandas as pd
import anndata as ad
import numpy as np
from convert_slc import convert_slc
from Ensembl_converter import EnsemblConverter

slc_csv = pd.read_csv("C:/Users/maria/Downloads/SLC_annotation.csv", skiprows = 1)

#print(slc_csv.head())
#print(slc_csv.columns)

slc_genes = slc_csv['HGNC symbol']
#print(slc_genes)
slc_dict = {}
for row in slc_csv.itertuples():
    slc_dict[row[37]] = row[2]
def make_slc_dict():
    slc_csv = pd.read_csv("C:/Users/maria/Downloads/SLC_annotation.csv", skiprows = 1)

def retrieve(backed=None):
    Epi_LI_FT = sc.read_h5ad(
        'C:/Users/maria/Downloads/objects_pangi/h5ad/healthy_reference/31_Healthy_Pan-GI_atlas_Epi_LI_FT_20241119.h5ad', backed=backed)
    Epi_LI_ST = sc.read_h5ad(
        'C:/Users/maria/Downloads/objects_pangi/h5ad/healthy_reference/32_Healthy_Pan-GI_atlas_Epi_LI_ST_20241119.h5ad',backed=backed)
    Epi_LI_AP = sc.read_h5ad(
        'C:/Users/maria/Downloads/objects_pangi/h5ad/healthy_reference/28_Healthy_Pan-GI_atlas_Epi_LI_AP_20241119.h5ad',backed=backed)

    Epi_SI_FT = sc.read_h5ad(
        'C:/Users/maria/Downloads/objects_pangi/h5ad/healthy_reference/26_Healthy_Pan-GI_atlas_Epi_SI_FT_20241119.h5ad',backed=backed)
    Epi_SI_ST = sc.read_h5ad(
        'C:/Users/maria/Downloads/objects_pangi/h5ad/healthy_reference/27_Healthy_Pan-GI_atlas_Epi_SI_ST_20241119.h5ad',backed=backed)
    Epi_SI_AP = sc.read_h5ad(
        'C:/Users/maria/Downloads/objects_pangi/h5ad/healthy_reference/23_Healthy_Pan-GI_atlas_Epi_SI_AP_20241119.h5ad',backed=backed)
    Disease_Epi_SI_AP = sc.read_h5ad(
        'C:/Users/maria/Downloads/objects_pangi/h5ad/disease_extension/24_Extended_Pan-GI_atlas_Epi_SI_AP_20241119.h5ad',backed=backed)
    Disease_Epi_LI_AP = sc.read_h5ad(
        'C:/Users/maria/Downloads/objects_pangi/h5ad/disease_extension/29_Extended_Pan-GI_atlas_Epi_LI_AP_20241119.h5ad',backed=backed)

    return Epi_LI_FT, Epi_LI_ST, Epi_LI_AP, Epi_SI_FT, Epi_SI_ST, Epi_SI_AP, Disease_Epi_SI_AP, Disease_Epi_LI_AP

def make_full_healthy():
    Epi_LI_FT, Epi_LI_ST, Epi_LI_AP, Epi_SI_FT, Epi_SI_ST, Epi_SI_AP, Disease_Epi_SI_AP, Disease_Epi_LI_AP = retrieve()

    print(Epi_LI_AP)

    #print(Epi_LI_FT)



    Epi_LI_FT_df = Epi_LI_FT.to_df()
    #print(Epi_LI_FT_df.head())

    FT_LI = ['First Trimester']*len(Epi_LI_FT)
    #print(len(Epi_LI_FT))
    Epi_LI_FT.obs['Developmental Stage'] = FT_LI
    #print(Epi_LI_FT.obs['Developmental Stage'])

    ST_LI = ['Second Trimester']*len(Epi_LI_ST)
    Epi_LI_ST.obs['Developmental Stage'] = ST_LI

    AP_LI = ['Adult/Pediatric']*len(Epi_LI_AP)
    Epi_LI_AP.obs['Developmental Stage'] = AP_LI

    FT_SI = ['First Trimester']*len(Epi_SI_FT)
    Epi_SI_FT.obs['Developmental Stage'] = FT_SI

    ST_SI = ['Second Trimester']*len(Epi_SI_ST)
    Epi_SI_ST.obs['Developmental Stage'] = ST_SI

    AP_SI = ['Adult/Pediatric']*len(Epi_SI_AP)
    Epi_SI_AP.obs['Developmental Stage'] = AP_SI

    datasets = [Epi_LI_FT, Epi_LI_ST, Epi_LI_AP, Epi_SI_FT, Epi_SI_ST, Epi_SI_AP]
    names = ['LI_FT', 'LI_ST', 'LI_AP', 'SI_FT', 'SI_ST', 'SI_AP']

    for name, adata in zip(names, datasets):
        print(f"{name}: shape={adata.shape}, X.shape={adata.X.shape if hasattr(adata.X, 'shape') else 'no shape'}")
        print(f"  n_obs={adata.n_obs}, n_vars={adata.n_vars}")
    for name, adata in zip(names, datasets):
        print(f"{name}: X type={type(adata.X)}")

    full_healthy = ad.concat([Epi_LI_FT, Epi_LI_ST, Epi_LI_AP, Epi_SI_FT, Epi_SI_ST, Epi_SI_AP], join='outer', label='dataset', keys=['LI_FT', 'LI_ST', 'LI_AP', 'SI_FT', 'SI_ST', 'SI_AP'])
    print(full_healthy)
    full_healthy.var['gene_ids'] = Epi_LI_FT.var['gene_ids']

    return full_healthy, Epi_LI_FT, Epi_LI_ST, Epi_LI_AP, Epi_SI_FT, Epi_SI_ST, Epi_SI_AP
full_healthy, Epi_LI_FT, Epi_LI_ST, Epi_LI_AP, Epi_SI_FT, Epi_SI_ST, Epi_SI_AP = make_full_healthy()
#FT_LI = pd.Series(FT_LI, name="Developmental Stage", index=Epi_LI_FT_df.index)
#print(FT_LI)
#Epi_LI_FT_df = pd.concat([FT_LI, Epi_LI_FT_df], axis=1)
#print(Epi_LI_FT_df.head)
#Epi_LI_ST_df = Epi_LI_ST.to_df()
#Epi_LI_AP_df = Epi_LI_AP.to_df()
#Epi_SI_FT_df = Epi_SI_FT.to_df()
#Epi_SI_ST_df = Epi_SI_ST.to_df()
#Epi_SI_AP_df = Epi_SI_AP.to_df()
#print(Epi_LI_FT_df)



#Full_df = pd.concat([Epi_LI])

#print("Level 1 annotations:")
#print(Epi_LI_ST.obs['level_1_annot'].value_counts())

#print("\nLevel 2 annotations:")
#print(Epi_LI_ST.obs['level_2_annot'].value_counts())

#print("\nLevel 3 annotations:")
#print(Epi_LI_ST.obs['level_3_annot'].value_counts())

#level_3 = Epi_LI_ST.obs['level_3_annot'].unique()
#print(level_3)

#Epi_LI_ST_genes = Epi_LI_ST.var['gene_ids']
Epi_LI_FT_genes = Epi_LI_FT.var['gene_ids']
#Epi_LI_AP_genes = Epi_LI_AP.var['gene_ids']

#Epi_SI_FT_genes = Epi_SI_FT.var['gene_ids']
#Epi_SI_ST_genes = Epi_SI_ST.var['gene_ids']
#Epi_SI_AP_genes = Epi_SI_AP.var['gene_ids']



Epi_LI_FT_genes.to_csv("C:/Users/maria/Downloads/all_genes.csv")
genes_dict = Epi_LI_FT_genes.to_dict()
reverse_genes_dict = {value: key for key, value in genes_dict.items()}



#print(len(Epi_LI_ST_genes))
print(len(Epi_LI_FT_genes))
#print(len(Epi_LI_AP_genes))

#print(len(Epi_SI_FT_genes))
#print(len(Epi_SI_ST_genes))
#print(len(Epi_SI_AP_genes))
#print(Epi_LI_FT_genes.columns)

slcs_epi = {}# slcs_epi

for x in Epi_LI_FT_genes:
    if x in slc_dict:
        slcs_epi[x] = slc_dict[x]



def make_csv(dataframe, anndata, name):
    slcs_only = pd.DataFrame()
    original_gene_names = []
    converted_gene_names = []
    for column in Epi_LI_FT_genes:
        if column in slcs_epi:
            #print(column)
            slcs_only = pd.concat([slcs_only, dataframe[reverse_genes_dict[column]]], axis=1)
            slcs_only.rename(columns={reverse_genes_dict[column]:slcs_epi[column]}, inplace=True)
            converted_gene_names.append(reverse_genes_dict[column])
            original_gene_names.append(slcs_epi[column])
    print(slcs_only.head())


    cell_types = anndata.obs['level_3_annot']
    slcs_only = pd.concat([cell_types, slcs_only], axis=1)
    #print(slcs_only)

    organ_unified = anndata.obs['organ_unified']
    #print(organ_unified)
    slcs_only = pd.concat([organ_unified, slcs_only], axis=1)
    print(slcs_only)

    organ = anndata.obs['organ_groups']
    slcs_only = pd.concat([organ, slcs_only], axis=1)

    average_organ = slcs_only.groupby(['organ_groups', 'organ_unified', 'level_3_annot']).mean()
    #print(average_per_category)
    #average_organ_unified = slcs_only.groupby(['organ_unified']).mean()

    #average_cell = slcs_only.groupby(['level_3_annot']).mean()

    #slcs_only.to_csv("C:/Users/maria/Downloads/slcs_epi_test.csv")
    filepath = "C:/Users/maria/Downloads/"+name
    #average_per_category.to_csv(filepath)
    average_organ.to_csv(filepath, index=False)
    dp = sc.pl.dotplot(anndata, var_names=original_gene_names,groupby='level_3_annot', return_fig=True)
    # Access the underlying data
    dot_data = dp.dot_color_df  # Mean expression
    dot_size = dp.dot_size_df  # Fraction of cells expressing

    # Export to Excel
    with pd.ExcelWriter('C:/Users/maria/Downloads/dotplot_data.xlsx') as writer:
        dot_data.to_excel(writer, sheet_name='Mean_Expression')
        dot_size.to_excel(writer, sheet_name='Fraction_Expressing')
    return slcs_only
def top_ten_expression(anndata):
    slc_csv, slc_dict = convert_slc()
    cell_types = anndata.obs['level_3_annot']
    anndata_df = anndata.to_df()
    summary = anndata_df.groupby(cell_types).mean()
    #print(summary.head())
    all_series = []
    for index, row in summary.iterrows():
        largest = row.sort_values(ascending = False)
        largest = largest[:10]
        all_series.append(largest)
        #print(largest)
    top_10 = pd.concat(all_series,axis=1)
    print(top_10.head())
    top_10["annotation"] = top_10.index.map(lambda x: slc_dict.get("assigned cluster", {}).get(x, 0))
    top_10.to_csv("C:/Users/maria/Downloads/top_10_genes.csv")

def subset_slcs_only(anndata):
    cols = []
    new_names = {}
    dataframe = anndata.to_df()
    converted_gene_names = []
    for column in Epi_LI_FT_genes:
        if column in slcs_epi:
            g = reverse_genes_dict[column]
            if g is not None and g in anndata.var['gene_ids']:
                cols.append(g)
                new_names[g] = slcs_epi[column]
            # print(column)
    if not cols:
        raise ValueError("No selected genes found")
    # print(cols)
    cols.append('EPCAM')
    # print(anndata.var['gene_ids'])
    # if 'EPCAM' in anndata.var['gene_ids']:
    #    print('EPCAM')
    # else:
    #    print('No EPCAM')
    # if 'ENSG00000119888'in anndata.var['gene_ids']:
    #    print('ENSG00000119888')
    # else:
    #    print('No ENSG00000119888')

    new_names['EPCAM'] = 'EPCAM'
    slcs_only_adata = anndata[:, cols]
    slcs_only = slcs_only_adata.to_df()
    slcs_only.rename(columns=new_names, inplace=True)
    return slcs_only, slcs_only_adata
def cell_type_summary(anndata, average):
    cols = []
    new_names = {}
    dataframe = anndata.to_df()
    converted_gene_names = []
    for column in Epi_LI_FT_genes:
        if column in slcs_epi:
            g = reverse_genes_dict[column]
            if g is not None and g in anndata.var['gene_ids']:
                cols.append(g)
                new_names[g] = slcs_epi[column]
            # print(column)
    if not cols:
        raise ValueError("No selected genes found")
    #print(cols)
    cols.append('EPCAM')
    #print(anndata.var['gene_ids'])
    #if 'EPCAM' in anndata.var['gene_ids']:
    #    print('EPCAM')
    #else:
    #    print('No EPCAM')
    #if 'ENSG00000119888'in anndata.var['gene_ids']:
    #    print('ENSG00000119888')
    #else:
    #    print('No ENSG00000119888')

    new_names['EPCAM']='EPCAM'
    slcs_only_adata = anndata[:,cols]
    slcs_only = slcs_only_adata.to_df()
    slcs_only.rename(columns=new_names, inplace=True)

    slc_csv, slc_dict = convert_slc()

    #print(slcs_only.head())
    cell_types = anndata.obs['level_3_annot']
    summary = slcs_only.groupby(cell_types).mean()
    print("Summary")
    print(summary.head())
    all_series = []
    for index, row in summary.iterrows():
        largest = row.sort_values(ascending = False)
        largest = largest[:21]
        all_series.append(largest)
        #print(largest)

    top_twenty_SLCS = pd.concat(all_series,axis=1)
    top_twenty_SLCS["annotation"] = top_twenty_SLCS.index.map(lambda x: slc_dict.get("assigned cluster", {}).get(x, 0))
    print("top 20 SLCS before transpose")
    print(top_twenty_SLCS.head())
    top_twenty_SLCS = top_twenty_SLCS.T
    print("top 20 SLCS")
    print(top_twenty_SLCS.head())
    print("Average")
    print(average.head())
    average_df = pd.DataFrame(average)
    average_df = average_df.sort_index()
    average_df.columns = ['Average']
    top_twenty_SLCS = pd.concat([top_twenty_SLCS, average_df], axis=1)
    top_twenty_SLCS.to_csv('C:/Users/maria/Downloads/top_twenty_SLCS_NaN.csv')
    for index, row in top_twenty_SLCS.iterrows():
        if index == "annotation":
            continue
        for column_name, cell_value in row.items():
            if pd.isna(cell_value):
                if column_name != 'Average':
                    top_twenty_SLCS.at[index, column_name] = summary.loc[index,column_name]

    print(top_twenty_SLCS)
    top_twenty_SLCS.to_csv("C:/Users/maria/Downloads/top_twenty_SLCS.csv")
    return summary, slcs_only, slcs_only_adata


def make_average_expressed_cells(anndata, threshold=0.01, annotation='level_3_annot'):
    cell_types = anndata.obs[annotation]
    unique_types = cell_types.unique()
    averages = []
    for ct in unique_types:
        mask = cell_types == ct
        cell_subset = anndata[mask, :].X
        if hasattr(cell_subset, 'toarray'):
            cell_subset = cell_subset.toarray()
        # Average only over cells where gene is expressed above threshold
        expressed_mask = cell_subset > threshold
        gene_averages = np.zeros(cell_subset.shape[1])
        for gene_idx in range(cell_subset.shape[1]):
            expressing_cells = cell_subset[expressed_mask[:, gene_idx], gene_idx]
            if len(expressing_cells) > 0:
                gene_averages[gene_idx] = np.mean(expressing_cells)
            else:
                gene_averages[gene_idx] = 0  # or np.nan
        averages.append(gene_averages)
    all_average = pd.DataFrame(
        averages,
        index=unique_types,
        columns=anndata.var.index
    )

    return all_average
if __name__ == '__main__':
    average_expressed = make_average_expressed_cells(full_healthy)
    average_across_cell_types = average_expressed.mean(axis=1)
    r
    #print(average_expressed)
    #print(average_across_cell_types)
    #print(type(average_across_cell_types))
    cell_summary, slcs_only, slcs_only_adata = cell_type_summary(full_healthy, average_across_cell_types)

    #top_ten_expression(full_healthy)
#print(cell_summary['SLC10A2'])
#cell_types = full_healthy.obs['level_3_annot']
#print(cell_types)

#make_csv(Epi_LI_FT_df, Epi_LI_FT, "LI_FT_avg.csv")
#make_csv(Epi_LI_ST_df, Epi_LI_ST, "LI_ST_avg.csv")
#make_csv(Epi_LI_AP_df, Epi_LI_AP, "LI_AP_avg.csv")
#make_csv(Epi_SI_FT_df, Epi_SI_FT, "SI_FT_avg.csv")
#make_csv(Epi_SI_ST_df, Epi_SI_ST, "SI_ST_avg.csv")
#make_csv(Epi_SI_AP_df, Epi_SI_AP, "SI_AP_avg.csv")
#full_healthy_df = full_healthy.to_df()
#make_csv(Epi_LI_FT, full_healthy, "LI_FT_avg.csv")

#Colonocyte = Epi_LI_ST[Epi_LI_ST.obs['level_3_annot'] == 'Colonocyte']
#print(Colonocyte)

#sc.pl.umap(Epi_LI_FT, color=['level_3_annot'])
#sc.pl.umap(Epi_LI_ST, color=['level_3_annot'])
#sc.pl.umap(Epi_LI_AP, color=['level_3_annot'])

#sc.pl.umap(Epi_SI_FT, color=['level_3_annot'])
#sc.pl.umap(Epi_SI_ST, color=['level_3_annot'])
#sc.pl.umap(Epi_SI_AP, color=['level_3_annot'])

#print(Epi_LI_ST.obsm['X_umap'].shape)
#print(Epi_LI_ST.uns['umap'])

#print(Epi_LI_ST.obs['study'])

#Epi_LI_ST_CM = pd.crosstab(Epi_LI_ST.obs['study'], Epi_LI_ST.obs['level_3_annot'])
#print(Epi_LI_ST_CM)
