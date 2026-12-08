from sys import argv
from tqdm import tqdm
import getter
from Bio.SeqUtils import molecular_weight

# Read in the UOX-Resolute data
print('Retrieving Uniprot features')
all_data={}
with open(argv[1],'r') as f:
    line = f.readline()
    header = line.strip().split('\t')
    for line in tqdm(f.readlines()):
        line = line.strip().split('\t')
        data = {x:y for (x,y) in zip(header,line)}
        all_data[data['Target_ID']]=data

# map UniprotIDs to SwissProt UniprotID
#print('uniprot features retrieval')
for target in tqdm(all_data.keys()):
    TMs= 'Unknown'
    glycans = 'Unknown'
    mass = 'Unknown'
    location = 'Unknown'
    seq_mass = 'Unknown'
    Pfam = 'Unknown'
    oldest_pub = 'Unknown'
    if not(all_data[target]['UniProt_ID'] == 'Unknown'):
        swiss = all_data[target]['UniProt_ID']
        getter.retriever(swiss)
        local_TMs = getter.helices(swiss)
        if local_TMs[0]:
            TMs = local_TMs[1]
        local_glycans = getter.glycans(swiss)
        if local_glycans[0]:
            glycans = local_glycans[1]

        all_pfams = getter.pfam(swiss)
        if all_pfams[0]:
            pfams = all_pfams[1]
        else:
            print('Cannot find the pfam for '+target)
        if len(pfams)>1:
            pfams = getter.match_pfam((pfams,all_data[target]['KB_Pfam_clan']))
            if len(pfams)>1:
                if len(list(set(pfams)))>1:
                    print('Warning: more than one non-identifical Pfam family found for '+target)
                else:
                    print('Warning: more than one identifical Pfam family found for '+target)
        if len(pfams)>0:
            Pfam = ','.join(pfams)

        local_loc = getter.location(swiss)
        if local_loc[0]:
            location = local_loc[1]

        (pubtest,pubyear)=getter.oldest_pub(swiss)
        if pubtest:
            oldest_pub = pubyear
    all_data[target][argv[3]+'_location']=location
    all_data[target][argv[3]+'_Pfam_family']=Pfam
    all_data[target][argv[3]+'_glycans']=glycans
    all_data[target][argv[3]+'_TMs']=TMs
    all_data[target][argv[3]+'_oldest_pub']=oldest_pub
    if not(all_data[target]['KB_Protein_Sequence'] == 'Unknown'):
        seq_mass=molecular_weight(all_data[target]['KB_Protein_Sequence'],seq_type='protein')
    all_data[target][argv[3]+'_Sequence_mass']=str(seq_mass)

#write out the output file
header = list(all_data[list(all_data.keys())[0]].keys())
with open(argv[2],'w') as g:
    g.write('\t'.join(header)+'\n')
    for entry in all_data:
        g.write('\t'.join([all_data[entry][x] for x in header])+'\n')
