from sys import argv
from tqdm import tqdm

# Read in the UOX-Resolute data
print('Mapping IDs')
all_data={}
with open(argv[1],'r') as f:
    line = f.readline()
    header = line.strip().split('\t')
    for line in tqdm(f.readlines()):
        line = line.strip().split('\t')
        data = {x:y for (x,y) in zip(header,line)}
        all_data[data['Target_ID']]=data

# read in the Uniprot name mapping file
uniprot_to_GeneID = {}
uniprot_to_name = {}

with open(argv[2],'r') as f:
    header = {'UniProtKB-AC':1,'UniProtKB-ID':2,'GeneID':3,'RefSeq':4,'GI':5,'PDB':6,'GO':7,'UniRef100':8,'UniRef90':9,'UniRef50':10,'UniParc':11,'PIR':12,'NCBI-taxon':13,'MIM':14,'UniGene':15,'PubMed':16,'EMBL':17,'EMBL-CDS':18,'Ensembl':19,'Ensembl_TRS':20,'Ensembl_PRO':21,'Additional PubMed':22}
    for line in tqdm(f.readlines()):
        line = line.split('\t')
        uniprot=line[header['UniProtKB-AC']-1].strip()
        GeneID =line[header['GeneID']-1].strip()
        name = line[header['UniProtKB-ID']-1].strip()
        uniprot_to_GeneID[uniprot]=GeneID
        uniprot_to_name[uniprot]=name

# map UOX -> Ensembl -> UniprotID
for target in tqdm(all_data.keys()):
    NCBI = 'Unknown'
    name='Unknown'
    swiss = all_data[target]['UniProt_ID']
    if swiss in uniprot_to_GeneID.keys():
        NCBI = uniprot_to_GeneID[swiss]
    if swiss in uniprot_to_name.keys():
        name = uniprot_to_name[swiss]
    all_data[target][argv[4]+'_GeneID']=NCBI
    all_data[target][argv[4]+'_Name']=name

#write out the output file
header = list(all_data[list(all_data.keys())[0]].keys())
with open(argv[3],'w') as g:
    g.write('\t'.join(header)+'\n')
    for entry in all_data:
        g.write('\t'.join([all_data[entry][x] for x in header])+'\n')
