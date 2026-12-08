from sys import argv

# Read in the UOX-Resolute data
print('Adding knot data')
all_data={}
with open(argv[1],'r') as f:
    line = f.readline()
    header = line.strip().split('\t')
    for line in f.readlines():
        line = line.strip().split('\t')
        data = {x:y for (x,y) in zip(header,line)}
        all_data[data['Target_ID']]=data

knot_data = {}
with open(argv[2],'r') as f:
    line = f.readline()
    header2 = line.strip().split('\t')
    for line in f.readlines():
        line = line.strip().split('\t')
        data = {x:y for (x,y) in zip(header2,line)}
        knot_data[data['Pfam']]=data['knot']

#write out the output file
header = list(all_data[list(all_data.keys())[0]].keys())
with open(argv[3],'w') as g:
    g.write('\t'.join(header+[argv[4]+'_types',argv[4]+'_observed'])+'\n')
    for entry in all_data.keys():
        g.write('\t'.join([all_data[entry][x] for x in header])+'\t')
        entry2 = all_data[entry]['uniprot_Pfam_family'].split(',')
        knots = []
        for e in entry2:
            if e in knot_data.keys():
                knots.append(knot_data[e])
        g.write(','.join(knots)+'\t'+str(len(knots)>0))
        g.write('\n')
