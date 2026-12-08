from sys import argv

# Read in the UOX-Resolute data
print('Adding stability data')
all_data={}
with open(argv[1],'r') as f:
    line = f.readline()
    header = line.strip().split('\t')
    for line in f.readlines():
        line = line.strip().split('\t')
        data = {x:y for (x,y) in zip(header,line)}
        all_data[data['Target_ID']]=data

ts_data = {}
with open(argv[2],'r') as f:
    line = f.readline()
    header2 = line.strip().split('\t')
    for line in f.readlines():
        line = line.strip().split('\t')
        data = {x:y for (x,y) in zip(header2,line)}
        ts_data[data['UniProt_ID']]=data

header2.remove('UniProt_ID')

#write out the output file
header = list(all_data[list(all_data.keys())[0]].keys())
with open(argv[3],'w') as g:
    g.write('\t'.join(header+[argv[4]+'_'+x for x in header2])+'\n')
    for entry in all_data.keys():
        g.write('\t'.join([all_data[entry][x] for x in header])+'\t')
        entry2 = all_data[entry]['UniProt_ID']
        if entry2 in ts_data.keys():
            g.write('\t'.join([ts_data[entry2][x] for x in header2]))
        else:
            g.write('\t'.join(['Unknown' for x in header2]))
        g.write('\n')
