# note: while this script can be run directly. it is probalby best to check the output of each step for errors before proceeding to the next step

environmental_name='main_packages'
source $environmental_name/bin/activate
environmental_name2='tmbed_packages'

cp ../Resolute_yield.tsv .
cp ../PDB_models_oligomer_reviewed_29nov2026.tsv .

name='Resolute_yield'
extension='.tsv'
underscore='_'

# add Resolute annotations
job='KB'
added=$underscore$job
#cp ../raw_data/expression_data/Expression_results_from_D1_6.txt $name$extension
python3 annotation_mapper.py $name$extension ./source_data/Resolute_annotations/SLC_annotation.txt $name$added$extension $job
name=$name$added

# map IDs from Uniprot human genome
job='ID'
added=$underscore$job
python3 ID_mapper.py $name$extension ./source_data/Human_9606/HUMAN_9606_idmapping_selected.tab $name$added$extension $job
name=$name$added

## Data from Uniprot
job='uniprot'
added=$underscore$job
mkdir ./uniprot_files/
mkdir ./pfam_files/
python3 uniprot_featurer.py $name$extension $name$added$extension $job
name=$name$added

## localization/fxn/substrate from Resolute data
job='cemm'
added=$underscore$job
python3 localization_substrate_mechanism_mapper.py $name$extension ./source_data/localization_substrate_mechanism/Meixner_supp1.txt $name$added$extension $job
name=$name$added

job='subcellular'
added=$underscore$job
python3 localization_mapper.py $name$extension ./source_data/Resolute_localization/SLC_localization.txt $name$added$extension
name=$name$added

## Assign Tm from Kalxdorf et al.
job='ts'
added=$underscore$job
python3 stability_cleanup.py ./source_data/stability_data/41592_2020_1022_MOESM3_ESM_unenriched_truncated_Quabain_CS_enriched_TPP.txt
python3 stability_mapper.py $name$extension protein_stability.tsv $name$added$extension $job
name=$name$added

## assign genetic score from Resolute
job='geneticscore'
added=$underscore$job
python3 Resolute_genetic_score_mapper.py $name$extension ./source_data/Resolute_genetic_score/genetic_scores.csv $name$added$extension
name=$name$added

## add compound annotation data
job='cmpds'
added=$underscore$job
python3 compound_cleanup.py ./source_data/Resolute_compounds/tool_compounds.txt
python3 compound_mapper.py $name$extension SLC_compounds.tsv $name$added$extension $job
name=$name$added

## add features from ProteinAtlas
job='ihc'
added=$underscore$job
python3 protein_atlas_mapper_ihc.py $name$extension $name$added$extension $job
name=$name$added
job='cellline'
added=$underscore$job
python3 protein_atlas_mapper_cellline.py $name$extension $name$added$extension $job
name=$name$added
job='tissue'
added=$underscore$job
python3 protein_atlas_mapper_tissue.py $name$extension $name$added$extension $job
name=$name$added

## add features from CRISPRa screen
job='CRISPRa'
added=$underscore$job
python3 CRISPRa_mapper.py $name$extension ./source_data/CRISPRa_data/K562_rich_media.txt $name$added$extension $job
name=$name$added

## find knots ##
job='knots'
added=$underscore$job
python3 knot_mapper.py $name$extension ./source_data/knotted_folds/table1_data_knots_only.tsv $name$added$extension $job
name=$name$added

## search the PDB for the closest structure
job='PDB'
added=$underscore$job
mkdir ./PDB_results/
python3 PDB_miner_local.py $name$extension ./source_data/RCSB_PDB_sequences/ $name$added$extension $job
python3 PDB_oligomer_automatic.py
name=$name$added

## calculate sequence features based on IMProver
deactivate
source $environmental_name2/bin/activate
job='improve'
mkdir ./TMbed
mkdir ./TMbed/sequences
mkdir ./TMbed/results
mkdir ./TMbed/peptides
python3 TMbed.py $name$extension
deactivate

source $environmental_name/bin/activate
added=$underscore$job
python3 IMProve_features.py $name$extension $name$added$extension $job
name=$name$added

echo 'Manually clean up the PDB_model file'
echo 'Then run: python3 PDB_oligomer_mapper.py'
python3 PDB_oligomer_mapper.py Resolute_yield_KB_ID_uniprot_cemm_subcellular_ts_geneticscore_cmpds_ihc_cellline_tissue_CRISPRa_knots_PDB_improve.tsv PDB_models_oligomer_reviewed_29nov2026.tsv Resolute_yield_KB_ID_uniprot_cemm_subcellular_ts_geneticscore_cmpds_ihc_cellline_tissue_CRISPRa_knots_PDB_improve_oligomer.tsv