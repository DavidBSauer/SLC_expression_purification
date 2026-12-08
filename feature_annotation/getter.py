from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
from urllib.request import urlopen
import logging
logger = logging.getLogger('retrieving_sequences')
import time
import os
import datetime
from Bio.Align import MultipleSeqAlignment
from tqdm import tqdm
import json

logger.info('accessing uniprot on: '+datetime.datetime.utcnow().strftime('%m/%d/%Y'))

min_time_per = 1 #max of ~1 per second

def retriever(x):
	if not(os.path.isfile('./uniprot_files/'+x+'.xml')) and not(x == 'None'):
		t0=time.time()
		url = 'http://www.uniprot.org/uniprot/'+x+'.xml'
		try:
			response = urlopen(url,timeout=900)
		except:
			logger.info("trouble downloading: "+x)
		else:
			file = open('./uniprot_files/'+x+'.xml', "w")
			file.write(response.read().decode('utf-8'))
			file.close()
		time.sleep(max(0,min_time_per-(time.time()-t0))) #avoid abusing the server

def pfam_retriever(x):
	if not(os.path.isfile('./pfam_files/'+x+'.json')) and not(x == 'Unknown'):
		t0=time.time()
		url = 'https://www.ebi.ac.uk/interpro/api/entry/pfam/'+x+'/'
		try:
			response = urlopen(url,timeout=900)
		except Exception as e:
			print("trouble blasting orthoDB for: "+x)
			print(e)
		else:
			file = open('./pfam_files/'+x+'.json', "w")
			file.write(response.read().decode('utf-8'))
			file.close()
		time.sleep(max(0,min_time_per-(time.time()-t0))) #avoid abusing the server
	clan = 'Unknown'
	if os.path.isfile('./pfam_files/'+x+'.json'):
		with open('./pfam_files/'+x+'.json') as f:
			file = json.load(f)
		if not(file == None) and ('metadata' in file.keys()):
			if not(file['metadata'] == None) and ('set_info' in file['metadata'].keys()):
				if not(file['metadata']['set_info'] == None) and ('name' in file['metadata']['set_info'].keys()):
					clan = file['metadata']['set_info']['name']
	return clan

def swiss(x):
	retriever(x)
	to_return=(None,False)
	try:
		file = './uniprot_files/'+x+'.xml'
		new_seq = SeqIO.read(file, "uniprot-xml")
	except:
		logger.info("cannot read xml file for: "+x)
	else:
		if new_seq.annotations['dataset'] == 'Swiss-Prot':
			to_return=(x,True)
	return to_return

def pfam(x):
	to_return = (False,None)
	file = './uniprot_files/'+x+'.xml'
	try:
		new_seq = SeqIO.read(file, "uniprot-xml")
	except:
		logger.info("cannot read xml file for: "+x)
		print("cannot read xml file for: "+x)
	else:
		#print(new_seq.dbxrefs)
		pfams = []
		for y in new_seq.dbxrefs:
			vals =y.split(':')
			if vals[0] == 'Pfam':
				pfams.append(vals[1])
		to_return=(True,pfams)
	return to_return

def helices(x):
	to_return = (False,None)
	file = './uniprot_files/'+x+'.xml'
	try:
		new_seq = SeqIO.read(file, "uniprot-xml")
	except:
		logger.info("cannot read xml file for: "+x)
	else:
		#print(new_seq.dbxrefs)
		helices = len([feature for feature in new_seq.features if feature.type == 'transmembrane region'])
		to_return=(True,str(helices))
	return to_return

def glycans(x):
	to_return = (False,None)
	file = './uniprot_files/'+x+'.xml'
	try:
		new_seq = SeqIO.read(file, "uniprot-xml")
	except:
		logger.info("cannot read xml file for: "+x)
	else:
		#print(new_seq.dbxrefs)
		glys = len([feature for feature in new_seq.features if feature.type == 'glycosylation site'])
		to_return=(True,str(glys))
	return to_return
'''
def ss_elements(x):
    elements = {'i':'inside','o':'outside','H':'TMhelix','S':'outside'}
	file = open('./uniprot_files/'+x+'.xml', 'r')
	new_seq = SeqIO.read(file, "uniprot-xml")
	for feature in new_seq.features:
		if feature.type in ['transmembrane region']:

	helices = len([feature for feature in new_seq.features if feature.type == 'transmembrane region'])
'''


def mass(x):
	to_return = (False,None)
	file = './uniprot_files/'+x+'.xml'
	try:
		new_seq = SeqIO.read(file, "uniprot-xml")
	except:
		logger.info("cannot read xml file for: "+x)
	else:
		#print(new_seq.dbxrefs)
		mass = new_seq.annotations['sequence_mass']
		to_return=(True,str(mass))
	return to_return

def location(x):
	to_return = (False,None)
	file = './uniprot_files/'+x+'.xml'
	try:
		new_seq = SeqIO.read(file, "uniprot-xml")
	except:
		logger.info("cannot read xml file for: "+x)
	else:
		try:
			loc = new_seq.annotations['comment_subcellularlocation_location']
		except:
			loc = []
		to_return=(True,';'.join(loc))
	return to_return
'''
def sequence(x):
	to_return = (False,None)
	file = './uniprot_files/'+x+'.xml'
	try:
		new_seq = SeqIO.read(file, "uniprot-xml")
	except:
		logger.info("cannot read xml file for: "+x)
	else:
		seq = str(new_seq.seq)
		to_return=(True,seq)
	return to_return
'''
def match_pfam(info):
	(pfams,true_clan)=info
	clans = map(pfam_retriever,pfams)
	hits = []
	for (pfam,clan) in zip(pfams,clans):
		if clan == true_clan:
			hits.append(pfam)
	return hits

def oldest_pub(x):
	to_return = (False,'None')
	file = './uniprot_files/'+x+'.xml'
	try:
		new_seq = SeqIO.read(file, "uniprot-xml")
	except:
		logger.info("cannot read xml file for: "+x)
	else:
		refs = new_seq.annotations['references']
		years=[int(ref.comment.split('|')[1].split('-')[0]) for ref in refs]
		to_return=(True,str(min(years)))
		'''
		try:
			refs = new_seq.annotations['references']
			years=[int(ref.comment.split('|')[1].split('-')[0]) for ref in refs]
		except:
			to_return = (False,'None')
		else:
			to_return=(True,str(min(years)))
		'''
	return to_return
