from sys import argv

# Read in the UOX-Resolute data
print('Adding Resolute Genetic Score info')
all_data={}
with open(argv[1],'r') as f:
    line = f.readline()
    header = line.strip().split('\t')
    for line in f.readlines():
        line = line.strip().split('\t')
        data = {x:y for (x,y) in zip(header,line)}
        all_data[data['KB_SLC_name']]=data


int_data = {}
with open(argv[2],'r') as f:
    line = f.readline()
    header = line.strip().split(',')
    for line in f.readlines():
        line = line.strip().split(',')
        data = {x.replace('"',''):y.replace('"','') for (x,y) in zip(header,line)}
        int_data[data['\ufeffSLC']]=data['Genetic Score']

#write out the output file
header = list(all_data[list(all_data.keys())[0]].keys())
with open(argv[3],'w') as g:
    g.write('\t'.join(header+['Genetic_Score'])+'\n')
    for entry in all_data:
        if entry in int_data:
            val = int_data[entry]
        else:
            val = 'Unknown'
        g.write('\t'.join([all_data[entry][x] for x in header]+[val])+'\n')
