from sys import argv

# Read in the UOX-Resolute data
print('Adding protein atlas IHC data')
all_data={}
with open(argv[1],'r') as f:
    line = f.readline()
    header = line.strip().split('\t')
    for line in f.readlines():
        line = line.strip().split('\t')
        data = {x:y for (x,y) in zip(header,line)}
        all_data[data['Target_ID']]=data

cmpd_data = {}
with open('./source_data/protein_atlas/normal_ihc_data.tsv','r') as f:
    line = f.readline()
    header2 = line.strip().split('\t')
    for line in f.readlines():
        line = line.strip().split('\t')
        data = {x:y for (x,y) in zip(header2,line)}
        if data['IHC tissue name']=='Kidney':
            cmpd_data[data['Gene']]=data['Level']

#write out the output file
header = list(all_data[list(all_data.keys())[0]].keys())
with open(argv[2],'w') as g:
    g.write('\t'.join(header+[argv[3]+'_Kidney_IHC'])+'\n')
    for entry in all_data.keys():
        g.write('\t'.join([all_data[entry][x] for x in header])+'\t')
        entry2 = all_data[entry]['KB_Ensembl_Gene_ID']
        if entry2 in cmpd_data.keys():
            g.write(cmpd_data[entry2])
        else:
            g.write('Unknown')
        g.write('\n')
