from sys import argv
import numpy as np
print('Calculating compound data')

all_data = {}
with open(argv[1],'r',errors='ignore') as f:
    header = f.readline()
    header = header.strip().split('\t')
    for line in f.readlines():
        line = line.split('\t')
        data = {x.replace('"',''):y.strip().replace('"','') for (x,y) in zip(header,line)}
        if data['SLC'] in all_data.keys():
            all_data[data['SLC']].append(data['Score'])
        else:
            all_data[data['SLC']]=[data['Score']]

valid_values = {}
with open('SLC_compounds.tsv','w') as g:
    g.write('SLC\tCoumpounds_Score_mean\tCompounds_score_stdev\tCompounds_Score_N\n')
    for target in all_data.keys():
        values = [float(x) for x in all_data[target] if not(x=='')]
        if len(values)>0:
            mean = str(np.mean(values))
            stdev = str(np.std(values))
            N = str(len(values))
            g.write(target+'\t'+mean+'\t'+stdev+'\t'+N+'\n')
