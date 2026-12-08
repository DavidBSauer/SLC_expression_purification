from sys import argv
import numpy as np

# Read in the UOX-Resolute data
print('Adding Protein Atlas expression info')
all_data={}
with open(argv[1],'r') as f:
    line = f.readline()
    header1 = line.strip().split('\t')
    for line in f.readlines():
        line = line.strip().split('\t')
        data = {x:y for (x,y) in zip(header1,line)}
        all_data[data['Target_ID']]=data

#get a list of SLCs with Resolute quantified subcellular localizations
locations = []
targets = []
with open(argv[2],'r') as f:
    header = f.readline()
    header = header.strip().split('\t')
    for line in f.readlines():
        line = line.strip().split('\t')
        data = {x:y for (x,y) in zip(header,line)}
        if ('annotation source' in data.keys()) and ('signal' in data.keys()):
            if (data['annotation source']=='RESOLUTE') and not(data['signal']==''):
                locations.append(data['annotated subcellular location'])
                targets.append(data['gene symbol'])
locations = [l.replace(' ','_') for l in list(set(locations))]
targets = list(set(targets))

# record the scores for each SLC, each location
localization_data = {t:{l:'Unknown' for l in locations} for t in targets}
with open(argv[2],'r') as f:
    header = f.readline()
    header = header.strip().split('\t')
    for line in f.readlines():
        line = line.strip().split('\t')
        data = {x:y for (x,y) in zip(header,line)}
        if ('annotation source' in data.keys()) and ('signal' in data.keys()):
            if ((data['annotation source']=='RESOLUTE') and not(data['signal']=='')):
                localization_data[data['gene symbol']][data['annotated subcellular location'].replace(' ','_')]=data['signal']

header2 = ['KB_localization_'+l for l in locations]

#write out the output file
with open(argv[3],'w') as g:
    g.write('\t'.join(header1+header2)+'\n')
    for entry in all_data:
        g.write('\t'.join([all_data[entry][x] for x in header1])+'\t')
        if all_data[entry]['KB_HGNC_symbol'] in localization_data.keys():
            g.write('\t'.join([localization_data[all_data[entry]['KB_HGNC_symbol']][x] for x in locations]))
        else:
            g.write('\t'.join(['Unknown']*len(locations)))
        g.write('\n')
