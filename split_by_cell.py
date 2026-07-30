import scanpy as sc
from pathlib import Path
import pandas as pd

def make_cell_subsets():
    #files from download=
    healthy_files = ["healthy_reference/31_Healthy_Pan-GI_atlas_Epi_LI_FT_20241119.h5ad","healthy_reference/32_Healthy_Pan-GI_atlas_Epi_LI_ST_20241119.h5ad", "healthy_reference/28_Healthy_Pan-GI_atlas_Epi_LI_AP_20241119.h5ad","healthy_reference/26_Healthy_Pan-GI_atlas_Epi_SI_FT_20241119.h5ad", "healthy_reference/27_Healthy_Pan-GI_atlas_Epi_SI_ST_20241119.h5ad","healthy_reference/23_Healthy_Pan-GI_atlas_Epi_SI_AP_20241119.h5ad"]
    diseased_files = ["disease_extension/24_Extended_Pan-GI_atlas_Epi_SI_AP_20241119.h5ad","disease_extension/29_Extended_Pan-GI_atlas_Epi_LI_AP_20241119.h5ad"]
    all_files = healthy_files + diseased_files

    cell_types = ['Distal_progenitor', 'Distal_progenitor_PRAC1', 'BEST4_enterocyte_colonocyte', 'Epithelial_cycling_S', 'Epithelial_cycling_G2M', 'Colonocyte', 'Enteroendocrine', 'Epithelial_stem', 'Microfold', 'Goblet', 'Enteroendocrine_progenitor', 'Mature_colonocyte', 'DCS_MUC17', 'Tuft', 'Enterocyte', 'TA', 'DCS_MUC17_cycling', 'Proximal_progenitor_ILE', 'Proximal_progenitor_DUO/JEJ', 'NTS', 'CLDN10', 'Goblet_progenitor', 'Paneth', 'Mucous_gland_neck', 'Goblet_cycling', 'Surface_foveolar']

    for file in all_files:
        full_path = "C:/Users/maria/Downloads/objects_pangi/h5ad/" + file
        print(f"Processing {file}...")
        temp = sc.read_h5ad(full_path, backed='r')

        for ct in cell_types:
            print(f"  Extracting {ct}...")
            subset = temp[temp.obs['level_3_annot']==ct].to_memory()

            #subsetted h5ad out

            safe_ct = ct.replace('/', '_')
            out_name = f"{Path(file).stem}_{safe_ct}.h5ad"
            new_path = "C:/Users/maria/Downloads/" + out_name
            subset.write_h5ad(new_path)
            del subset
        del temp
        print(f"Done with {file}\n")
    print("Done with everything!")
def make_cell_pseudobulk(ct):
    safe_ct = ct.replace('/', '_')
    base_path = "C:/Users/maria/Downloads/"

    # Define file lists
    healthy_files = [
        f"31_Healthy_Pan-GI_atlas_Epi_LI_FT_20241119_{safe_ct}.h5ad",
        f"32_Healthy_Pan-GI_atlas_Epi_LI_ST_20241119_{safe_ct}.h5ad",
        f"28_Healthy_Pan-GI_atlas_Epi_LI_AP_20241119_{safe_ct}.h5ad",
        f"26_Healthy_Pan-GI_atlas_Epi_SI_FT_20241119_{safe_ct}.h5ad",
        f"27_Healthy_Pan-GI_atlas_Epi_SI_ST_20241119_{safe_ct}.h5ad",
        f"23_Healthy_Pan-GI_atlas_Epi_SI_AP_20241119_{safe_ct}.h5ad"
    ]
    diseased_files = [
        f"24_Extended_Pan-GI_atlas_Epi_SI_AP_20241119_{safe_ct}.h5ad",
        f"29_Extended_Pan-GI_atlas_Epi_LI_AP_20241119_{safe_ct}.h5ad"
    ]
    all_files = healthy_files + diseased_files

    # Load all files
    print(f"Loading {len(all_files)} files for {ct}...")
    adatas = [sc.read_h5ad(base_path + file) for file in all_files]

    # Concatenate
    adata_combined = adatas[0].concatenate(
        adatas[1:],
        batch_key="dataset",
        batch_categories=[f.replace('.h5ad', '') for f in all_files]
    )

    # Create combined sample identifier (donor + disease)
    #adata_combined.obs['sample_id'] = (
    #    adata_combined.obs['donorID_unified'].astype(str) + '_' +
    #    adata_combined.obs['disease'].astype(str)
    #)

    # Create pseudobulk using sc.get.aggregate
    print(f"Creating pseudobulk for {ct}...")
    pseudobulk = sc.get.aggregate(
        adata_combined,
        by=['donorID_unified','disease'],
        func='sum',
        layer='counts'  # Use the counts layer
    )
    pseudobulk.X = pseudobulk.layers['sum'].copy()
    print(f"Pseudobulk shape: {pseudobulk.shape}")
    print(f"Number of samples: {pseudobulk.n_obs}")
    print(f"Sample check (should be integer): {pseudobulk.X[0, 0]}")

    # Export for DESeq2
    pseudobulk_counts = pseudobulk.to_df().T  # Transpose to genes × samples
    pseudobulk_counts.to_csv(f'{safe_ct}_pseudobulk_counts.csv')

    # Save metadata
    sample_metadata = pseudobulk.obs
    sample_metadata.to_csv(f'{safe_ct}_metadata.csv')

    print(f"✓ Saved {safe_ct}_pseudobulk_counts.csv and {safe_ct}_metadata.csv")

    return pseudobulk
if __name__ == "__main__":
    cell_types = ['Distal_progenitor', 'Distal_progenitor_PRAC1', 'BEST4_enterocyte_colonocyte', 'Epithelial_cycling_S',
                  'Epithelial_cycling_G2M', 'Colonocyte', 'Enteroendocrine', 'Epithelial_stem', 'Microfold', 'Goblet',
                  'Enteroendocrine_progenitor', 'Mature_colonocyte', 'DCS_MUC17', 'Tuft', 'Enterocyte', 'TA',
                  'DCS_MUC17_cycling', 'Proximal_progenitor_ILE', 'Proximal_progenitor_DUO/JEJ', 'NTS', 'CLDN10',
                  'Goblet_progenitor', 'Paneth', 'Mucous_gland_neck', 'Goblet_cycling', 'Surface_foveolar']
    for ct in cell_types:
        make_cell_pseudobulk(ct)
    #make_cell_subsets()
