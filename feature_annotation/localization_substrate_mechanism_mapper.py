from sys import argv

# Read in the UOX-Resolute data
print('Assigning features from CeMM publication for substrate, mechanism, and localization')
all_data={}
with open(argv[1],'r') as f:
    line = f.readline()
    header = line.strip().split('\t')
    for line in f.readlines():
        line = line.strip().split('\t')
        data = {x:y for (x,y) in zip(header,line)}
        all_data[data['Target_ID']]=data

features = ['Substrate_class','Coupled_ions','Transport_mechanism','Subcellular_localization']
for feature in features:
    int_data = {}
    with open(argv[2],'r') as f:
        line = f.readline()
        header = line.strip().split('\t')
        for line in f.readlines():
            line = line.strip().split('\t')
            data = {x:y for (x,y) in zip(header,line)}
            int_data[data['HGNC_symbol']]=data[feature]

    for target2 in all_data.keys():
        inten = 'Unknown'
        target = all_data[target2]['KB_HGNC_symbol']
        if not(target == 'Unknown'):
            if target in int_data.keys():
                inten = int_data[target]
        all_data[target2][argv[4]+'_'+feature.replace(' ','_')]=inten

#write out the output file
header = list(all_data[list(all_data.keys())[0]].keys())
with open(argv[3],'w') as g:
    g.write('\t'.join(header)+'\n')
    for entry in all_data:
        g.write('\t'.join([all_data[entry][x] for x in header])+'\n')
