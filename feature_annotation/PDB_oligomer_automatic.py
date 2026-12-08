import time
import os
import json
from tqdm import tqdm
from urllib.request import urlopen

print('Automatically retrieving details for PDB models. These will need manual review, especially for hetero-oligomers')

min_time_per = 0.34 #max of ~3 per second

def oligomer(x):
	if not(os.path.isfile('./PDB_results/'+x+'_PDB.json')):
		t0=time.time()
		url = 'https://data.rcsb.org/rest/v1/core/assembly/'+x+'/1'
		try:
			response = urlopen(url,timeout=900)
		except Exception as e:
			print(e)
		else:
			file = open('./PDB_results/'+x+'_PDB.json', "w")
			file.write(response.read().decode('utf-8'))
			file.close()
		time.sleep(max(0,min_time_per-(time.time()-t0))) #avoid abusing the server
	if os.path.isfile('./PDB_results/'+x+'_PDB.json'):
		with open('./PDB_results/'+x+'_PDB.json') as f:
			file = json.load(f)
		if not(file == None):
			return file['rcsb_struct_symmetry'][0]['oligomeric_state']
		else:
			return 'Unknown'
	else:
		return 'Unknown'


all_data = {}
with open('PDB_models.tsv','r') as f:
	line = f.readline()
	header = line.strip().split('\t')
	for line in f.readlines():
		line = line.strip().split('\t')
		data = {x:y for (x,y) in zip(header,line)}
		all_data[data['PDB']]=data

PDBs = list(set([x.split('_')[0] for x in all_data.keys()]))

PDB_oligomer = {PDB:oligomer(PDB) for PDB in tqdm(PDBs)}

with open('PDB_models_oligomer.tsv','w') as g:
	g.write('\t'.join(header)+'\toligomeric_state\tHomo-Hetero\tn-mer\n')
	for target in all_data.keys():
		pdb = target.split('_')[0]
		oligo = PDB_oligomer[pdb]
		if oligo == 'Monomer':
			oligo = 'Homo 1-mer'
		if not(oligo == 'Unknown'):
			g.write('\t'.join([all_data[target][h] for h in header])+'\t'+oligo+'\t'+oligo.split(' ')[0]+'\t'+oligo.split(' ')[1].split('-')[0]+'\n')
		else:
			g.write('\t'.join([all_data[target][h] for h in header])+'\t'+oligo+'\t'+oligo+'\t'+oligo+'\n')
