from sys import argv
import numpy as np

all_data = {}
with open(argv[1],'r') as f:
    f.readline()
    f.readline()
    header = f.readline()
    header = header.strip().split('\t')
    for line in f.readlines():
        line = line.strip().split('\t')
        data = {x:y for (x,y) in zip(header,line)}
        all_data[data['UniProt_ID']]=data

valid_values = {}
with open('protein_stability.tsv','w') as g:
    g.write('UniProt_ID\tmeltPoint_Ctrl_mean\tmeltPoint_Ctrl_stdev\tmeltPoint_Ctrl_N\n')
    for target in all_data.keys():
        values = [all_data[target]['meltPoint_Ctrl_1'],all_data[target]['meltPoint_Ctrl_2'],all_data[target]['meltPoint_Ctrl_3']]
        values = [float(x) for x in values if not(''==x)]
        N = len(values)
        if N>0:
            N=str(N)
            mean = str(np.mean(values))
            stdev = str(np.std(values))
            g.write(target+'\t'+mean+'\t'+stdev+'\t'+N+'\n')
