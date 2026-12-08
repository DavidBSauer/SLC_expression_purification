from sys import argv

# Read in the UOX-Resolute data
print('Adding data from Resolute annotation')
all_data={}
with open(argv[1],'r') as f:
    line = f.readline()
    header1 = line.strip().split('\t')
    for line in f.readlines():
        line = line.strip().split('\t')
        data = {x:y for (x,y) in zip(header1,line)}
        all_data[data['UniProt_ID']]=data

annotation_data = {}
with open(argv[2],'r') as f:
    f.readline()
    line = f.readline()
    header2 = line.split('\t')
    header2 = [x.strip() for x in header2]
    for line in f.readlines():
        line = line.split('\t')
        line = ['Unknown' if x.strip()=='' else x.strip() for x in line]
        line = ['Unknown' if x=='unknown' else x for x in line]
        line = ['Yes' if x=='yes' else x for x in line]
        line = [x.replace('"','') for x in line]
        data = {x.replace(' ','_').replace('(','').replace(')',''):y.strip() for (x,y) in zip(header2,line)}
        data['disease_association_N']=str(len(data['disease_associations'].split(';')))
        data['Protein_Isoform_N']=str(len(data['Protein_Isoforms'].split(';')))

        annotation_data[data['UniProt_Accession']] = data

header2=[x.replace(' ','_').replace('(','').replace(')','') for x in header2]
header2.append('disease_association_N')
header2.append('Protein_Isoform_N')
#header2.remove('Protein_Sequence') #redundant with internal database
header3=[]
for entry in header2:
    if not(entry.split('_')[-1] == 'coordinate'):
        header3.append(entry)
    else:
        header3.append('landscape_'+entry)

#write out the output file
with open(argv[3],'w') as g:
    g.write('\t'.join(header1+[argv[4]+'_'+x for x in header3])+'\n')
    for target in all_data.keys():
        g.write('\t'.join([all_data[target][x] for x in header1])+'\t')
        
        if target in annotation_data.keys():
            g.write('\t'.join([annotation_data[target][x] for x in header2]))
        else:
            g.write('\t'.join(['Unknown']*len(header2)))
        g.write('\n')
