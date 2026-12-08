from sys import argv
from collections import Counter
import numpy as np

# Read in the UOX-Resolute data
print('Adding PDB oligomer data')
all_data={}
with open(argv[1],'r') as f:
    line = f.readline()
    header = line.strip().split('\t')
    for line in f.readlines():
        line = line.strip().split('\t')
        data = {x:y for (x,y) in zip(header,line)}
        all_data[data['Target_ID']]=data

#header2_keep = ['oligomeric_state_all_hits','Homo-Hetero_all_hits','n-mer_all_hits']
header2_short = ['oligomeric_state','Homo-Hetero','n-mer']
cmpd_data = {}
with open(argv[2],'r') as f:
    line = f.readline()
    header2 = line.strip().split('\t')
    for line in f.readlines():
        if not(line.strip()==''):
            line = line.strip().split('\t')
            data = {x:y for (x,y) in zip(header2,line)}
            for SLC in data['SLCs'].split(','):
                if not(SLC in cmpd_data):
                    cmpd_data[SLC]={kye:[data[kye]] for kye in header2_short}
                else:
                    for kye in header2_short:
                        cmpd_data[SLC][kye].append(data[kye])
'''
cmpd_data2={}
for SLC in cmpd_data.keys():
    for kye in cmpd_data[SLC].keys():
        cmpd_data2[SLC][kye+'_all_hits']=cmpd_data[SLC][kye]
'''
#calculate the most common of each possible fature for each target
cmpd_data2={}
for SLC in cmpd_data.keys():
    cmpd_data2[SLC]={}
    oligo=Counter(cmpd_data[SLC]['oligomeric_state'])
    oligo=[(oligo[kye],kye) for kye in oligo]
    oligo.sort(reverse=True)
    cmpd_data2[SLC]['oligomeric_state']=oligo[0][1]
    homo=Counter(cmpd_data[SLC]['Homo-Hetero'])
    homo=[(homo[kye],kye) for kye in homo]
    homo.sort(reverse=True)
    cmpd_data2[SLC]['Homo-Hetero']=homo[0][1]
    cmpd_data2[SLC]['n-mer']=str(np.mean([float(x) for x in cmpd_data[SLC]['n-mer']]))

#write out the output file
header = list(all_data[list(all_data.keys())[0]].keys())
with open(argv[3],'w') as g:
    g.write('\t'.join(header+header2_short)+'\n')
    for entry in all_data.keys():
        g.write('\t'.join([all_data[entry][x] for x in header])+'\t')
        if entry in cmpd_data2.keys():
            g.write('\t'.join([cmpd_data2[entry][h] for h in header2_short]))
        else:
            g.write('\t'.join(['Unknown' for h in header2_short]))
        g.write('\n')
