
### download the source data
echo 'downloading source data'
rm -rf source_data
mkdir source_data

### replacing with Resolute SLC SLC_annotation
echo 'downloading Resolute annotations'
cd ./source_data/
mkdir Resolute_annotations
cd Resolute_annotations
echo "!!! Manual Step !!!"
echo "You will need to manually download the Resolute annotations from https://re-solute.eu/resources/datasets"
echo "copy it into /source_data/Resolute_annotations"
echo "and use Excel to covert it to a TSV"
cd ../..

## download Resolution genetic score and put in /source_data/Resolute_genetic_score
## download from https://re-solute.eu/resources/dashboards/genetic-score
echo 'downloading Resolute genetic scores'
cd ./source_data/
mkdir Resolute_genetic_score
echo "!!! Manual Step !!!"
echo "You will need to manually download the Resolute genetic scores from https://re-solute.eu/#resources/dashboards/genetic-score"
echo "copy it into /source_data/Resolute_genetic_score"
cd ..

# download Resolution compound list and put in /source_data/Resolute_compounds
## download from https://re-solute.eu/resources/dashboards/toolcompounds
echo 'downloading Resolute compound list'
cd ./source_data/
mkdir Resolute_compounds
echo "!!! Manual Step !!!"
echo "You will need to manually download the Resolute tool compounds from https://re-solute.eu/#resources/dashboards/toolcompounds"
echo "copy it into /source_data/Resolute_compounds"
cd ..

## download the stability database
## Supplementary Table 1 from Kalxdorf et al. 2021 (DOI: 10.1038/s41592-020-01022-1)
echo 'downloading stability data'
cd ./source_data/
mkdir stability_data
cd ./stability_data/
curl -s -L https://static-content.springer.com/esm/art%3A10.1038%2Fs41592-020-01022-1/MediaObjects/41592_2020_1022_MOESM3_ESM.xlsx --output 41592_2020_1022_MOESM3_ESM.xlsx
echo "!!! Manual Step !!!"
echo "In excel, export the larger data tab as a CSV with the name 41592_2020_1022_MOESM3_ESM_unenriched_truncated_Quabain_CS_enriched_TPP.csv"
cd ../..

# download localization/substrate/mechanism data
## SLC annotation with ontology terms from Meixner et al. 2020 (DOI: 10.15252/msb.20209652)
echo 'downloading SLC substrate, localization, and mechanism'
cd ./source_data/
mkdir localization_substrate_mechanism
cd localization_substrate_mechanism
#curl -s -L 'https://www.embopress.org/action/downloadSupplement?doi=10.15252%2Fmsb.20209652&file=msb209652-sup-0002-TableEV1.xlsx' --output msb209652-sup-0002-TableEV1.xlsx
echo "You will need to manually download from Supp Table EV1 from Meixner et al 2020 (DOI: 10.15252/msb.20209652)"
echo "copy it into /source_data/localization_substrate_mechanism"
echo "In excel, export the data tab as a TSV named Meixner_supp1.txt"
cd ../..

# download RCSB PDB sequences
echo 'downloading PDB sequences'
cd ./source_data/
mkdir RCSB_PDB_sequences
cd ./RCSB_PDB_sequences/
curl -s -L https://files.rcsb.org/pub/pdb/derived_data/pdb_seqres.txt.gz --output pdb_seqres.txt.gz
gzip -d pdb_seqres.txt.gz
cd ../..

# download cell line expression
echo 'downloading ProteinAtlas data'
cd ./source_data/
mkdir protein_atlas
cd ./protein_atlas/
curl -s -L https://www.proteinatlas.org/download/tsv/rna_celline.tsv.zip --output rna_celline.tsv.zip
unzip rna_celline.tsv.zip
curl -s -L https://www.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip --output rna_tissue_consensus.tsv.zip
unzip rna_tissue_consensus.tsv.zip
curl -s -L https://www.proteinatlas.org/download/tsv/normal_ihc_data.tsv.zip --output normal_ihc_data.tsv.zip
unzip normal_ihc_data.tsv.zip
cd ../..

# download CRISPRa scores
echo 'downloading CRISPRa scores'
cd ./source_data/
mkdir CRISPRa_data
cd ./CRISPRa_data/
curl -s -L https://static-content.springer.com/esm/art%3A10.1038%2Fs41556-024-01402-1/MediaObjects/41556_2024_1402_MOESM8_ESM.xlsx --output 41556_2024_1402_MOESM8_ESM.xlsx
echo "manually convert this to a table of K652 cell RPMI + FBS average phenotype values (easiest in Excel)"
cd ../..

# download Resolute localization
echo 'downloading Resolute localization data'
cd ./source_data/
mkdir Resolute_localization
cd ./Resolute_localization/
curl -s -L https://dataresolute.blob.core.windows.net/public/annotation/SLC_localization.xlsx --output SLC_localization.xlsx
echo "manually convert this to a tsv file (easiest in Excel)"
cd ../..

# download human gene ID mapping
echo 'downloading Human 9606 id mapping'
cd ./source_data/
mkdir Human_9606
cd ./Human_9606/
curl -s -L https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/idmapping/by_organism/HUMAN_9606_idmapping_selected.tab.gz --output HUMAN_9606_idmapping_selected.tab.gz
gzip -d HUMAN_9606_idmapping_selected.tab.gz
cd ../..

# download Resolute KB
echo 'downloading Resolute Knowledge Base'
cd ./source_data/
mkdir Resolute_KB
cd ./Resolute_KB/
echo "!!! Manual Step !!!"
echo "You will need to manually download from the Resolute Knowledgebase as a CSV from https://re-solute.eu/knowledgebase/gene"
echo "copy it into /source_data/Resolute_KB"
cd ../..

# download Resolute SLC tree
echo 'downloading Resolute SLC tree'
cd ./source_data/
mkdir structural_tree
cd ./structural_tree/
echo "!!! Manual Step !!!"
echo "You will need to manually download from the Resolute SLC tree as a SVG from https://re-solute.eu/resources/dashboards/slctree
echo "copy it into /source_data/structural_tree"
echo "download both the unlabeled tree, and a labeled tree by selecting 'symbol' at the top of the table"
cd ../..
