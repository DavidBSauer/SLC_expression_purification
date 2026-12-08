# calculate TM prediction using TMbed
import subprocess
from functools import lru_cache
import os
from Bio import SeqIO
from sys import argv
from tqdm import tqdm

def runner(ID):
    if not(os.path.isfile('./TMbed/results/'+ID+'.pred')):
        input = 'tmbed predict -f ./TMbed/sequences/'+ID+'.faa -p ./TMbed/results/'+ID+'.pred --out-format 1 --threads 13 --use-gpu'
        input = input.split()
        subprocess.run(input,capture_output=True,text=True)

@lru_cache #try caching to speed up. avoid disk access
def ss_elements(ID):
    ss_list = []
    with open('./TMbed/results/'+ID+'.pred','r') as f:
        elements = {'i':'inside','o':'outside','H':'TMhelix','S':'outside'}
        f.readline()
        f.readline()
        line = f.readline().strip()
        start = 0
        for x in range(1,len(line),1):
            if not(line[x]==line[x-1]):
                end = x
                ss_type = elements[line[x-1]]
                ss_list.append({'start':start,'end':end,'ss':ss_type})
                start = x
        ss_list.append({'start':start,'end':len(line),'ss':elements[line[len(line)-1]]})
    return ss_list

def bounds(ID,struct):
    return [elmnt for elmnt in ss_elements(ID) if elmnt['ss'] in struct]

def sequences(ID,bounds):
    seq = SeqIO.read('./TMbed/sequences/'+ID+'.faa','fasta')
    return [seq[bound['start']:bound['end']] for bound in bounds]

def sp_ss_elements(ID):
    ss_list = []
    if not(os.path.isfile('./TMbed/results/'+ID+'.pred')):
        input = 'python3 -m tmbed predict -f ./TMbed/sequences/'+ID+'.faa -p ./TMbed/results/'+ID+'.pred --out-format 1'
        input = input.split()
        subprocess.run(input,capture_output=True,text=True)
    with open('./TMbed/results/'+ID+'.pred','r') as f:
        elements = {'i':'inside','o':'outside','H':'TMhelix','S':'signalp'}
        f.readline()
        f.readline()
        line = f.readline().strip()
        start = 0
        for x in range(1,len(line),1):
            if not(line[x]==line[x-1]):
                end = x
                ss_type = elements[line[x-1]]
                ss_list.append({'start':start,'end':end,'ss':ss_type})
                start = x
        ss_list.append({'start':start,'end':len(line),'ss':elements[line[len(line)-1]]})
    return ss_list

if __name__ ==  '__main__':
    print('Calculating TMbed predictions')
    all_data={}
    with open(argv[1],'r') as f:
        line = f.readline()
        header = line.strip().split('\t')
        for line in f.readlines():
            line = line.strip().split('\t')
            data = {x:y for (x,y) in zip(header,line)}
            #all_data[data['UniProt_Accession']]=data
            all_data[data['Target_ID']]=data

    for target in tqdm(all_data.keys()):
        if not(all_data[target]['KB_Protein_Sequence']=='Unknown'):
            with open('./TMbed/sequences/'+target+'.faa','w') as g:
                g.write('>'+target+'\n'+all_data[target]['KB_Protein_Sequence']+'\n')
            runner(target)


    #targets = [target for target in all_data.keys() if not(all_data[target]['Allele_Protein_Sequence']=='Unknown')]
    #print(targets)
    #my_results = map(runner,tqdm(targets))
