#from Bio.Blast import NCBIWWW
from Bio.Blast import NCBIXML
from sys import argv
from tqdm import tqdm
import multiprocessing as mp
import time
import random
import os
import getter
import subprocess

output_directory = './PDB_results/'
rcsb_data = argv[2]

print('Blasting for homologous PDB structures')

def PDB_retriever(info):
    (t,SLC_sequence,ID)=info
    #print('Working on '+ID)
    if not(os.path.exists(output_directory+ID+"_blast.xml")):
        with open(output_directory+ID+".faa",'w') as g:
            g.write('>'+ID+'\n'+SLC_sequence+'\n')
        cmd = "./tools/blast/ncbi-blast-2.17.0+/bin/blastp -query "+output_directory+ID+".faa -db "+rcsb_data+"PDB_DB -out "+output_directory+ID+"_blast.xml -outfmt 5 -num_threads 12"
        subprocess.run(cmd, shell=True)
    result_stream = open(output_directory+ID+"_blast.xml", "r")
    blast_records = NCBIXML.parse(result_stream)
    blast_record = list(blast_records)[0]
    #models = [description.title.split('|')[1] for description in blast_records[0].descriptions]

    limit = float('inf') #to catch all hits
    best_models = [limit,0,[]]
    for alignment in blast_record.alignments:
        for hsp in alignment.hsps:
            if hsp.expect<best_models[0]:
                best_models[0]=hsp.expect
                best_models[1]=alignment.length
                best_models[2]=[alignment.title]
            elif hsp.expect==best_models[0] and alignment.length>best_models[1]:
                best_models[0]=hsp.expect
                best_models[1]=alignment.length
                best_models[2]=[alignment.title]
            elif hsp.expect==best_models[0] and alignment.length==best_models[1]:
                best_models[0]=hsp.expect
                best_models[1]=alignment.length
                best_models[2].append(alignment.title)
    best_score = best_models[0]
    best_models = tuple([title.split()[1] for title in best_models[2]])
    return {'target':t,'best':best_models,'score':best_score}

if __name__ ==  '__main__':
    all_data={}
    with open(argv[1],'r') as f:
        line = f.readline()
        header = line.strip().split('\t')
        for line in f.readlines():
            line = line.strip().split('\t')
            data = {x:y for (x,y) in zip(header,line)}
            #all_data[data['UniProt_Accession']]=data
            all_data[data['Target_ID']]=data

    targets = list(all_data.keys())
    targets = [(t,all_data[t]['KB_Protein_Sequence'],all_data[t]['UniProt_ID']) for t in targets if not(all_data[t]['KB_Protein_Sequence'] =='Unknown')]
    #targets = [(t,sequence[1]) for (t,sequence) in targets if sequence[0]]
    blast_results = list(map(PDB_retriever,tqdm(targets)))

    target_PDBs = {x['target']:x['best'] for x in blast_results}
    scores = {x['target']:x['score'] for x in blast_results}

    #write out the output file
    with open(argv[3],'w') as g:
        g.write('\t'.join(header)+'\t'+argv[4]+'_Nearest\t'+argv[4]+'_Nearest_evalue\n')
        for ID in all_data.keys():
            if ID in target_PDBs.keys():
                if len(target_PDBs[ID])>0:
                    g.write('\t'.join([all_data[ID][x] for x in header])+'\t'+','.join(target_PDBs[ID])+'\t'+str(scores[ID])+'\n')
                else:
                    g.write('\t'.join([all_data[ID][x] for x in header])+'\tUnknown\tUnknown\n')
            else:
                g.write('\t'.join([all_data[ID][x] for x in header])+'\tUnknown\tUnknown\n')

    PDB_targets = {}
    for target in target_PDBs.keys():
        if scores[target]<=10**-100:
            models = target_PDBs[target]
            for model in models:
                model=model.split('_')[0]
                if model in PDB_targets:
                    PDB_targets[model].append(target)
                else:
                    PDB_targets[model]=[target]

    with open('PDB_models.tsv','w') as g:
        g.write('PDB\tSLCs\n')
        for model in PDB_targets:
            g.write(model+'\t'+','.join(PDB_targets[model])+'\n')
