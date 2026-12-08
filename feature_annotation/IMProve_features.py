# calculate features based on IMProver features
#import DeepTMHMM as TMHMM
import TMbed as TMHMM
import ronn
import disembl
import numpy as np
import subprocess
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from Bio.SeqUtils import ProtParamData
from Bio import SeqIO
from functools import lru_cache
from sys import argv
from tqdm import tqdm
import os
import multiprocessing as mp

@lru_cache
def sequencer(ID):
    sequence = SeqIO.read('./TMbed/sequences/'+ID+'.faa','fasta')
    return str(sequence.seq)

def hotloops(ID):
    '''Number of “hot” loops, which are classified as “highly” dynamic based on Cα temperature, minus 1 '''
    return len(disembl.calc_disembl(sequencer(ID))['hotloops'])

@lru_cache
def ronn_runner(ID):
    return list(ronn.calc_ronn(sequencer(ID)))

def ronner(ID,bounds):
    ronn_results = ronn_runner(ID)
    valid_ronns = []
    for bound in bounds:
        valid_ronns = valid_ronns+ronn_results[bound['start']:bound['end']]
    return valid_ronns

def avgRONNTM(ID):
    '''Average RONN score for TMs'''
    return np.average(ronner(ID,TMHMM.bounds(ID,['TMhelix'])))

def avgRONN(ID):
    '''Average RONN score for the entire protein'''
    ss_elem = TMHMM.ss_elements(ID)
    bounds = [{'start':ss_elem[0]['start'],'end':ss_elem[-1]['end']}]
    return np.average(ronner(ID,bounds))

def q25RONN(ID):
    '''25th percentile of RONN scores'''
    ss_elem = TMHMM.ss_elements(ID)
    bounds = [{'start':ss_elem[0]['start'],'end':ss_elem[-1]['end']}]
    return np.percentile(ronner(ID,bounds),25)

def q75RONN(ID):
    '''75th percentile of RONN scores'''
    ss_elem = TMHMM.ss_elements(ID)
    bounds = [{'start':ss_elem[0]['start'],'end':ss_elem[-1]['end']}]
    return np.percentile(ronner(ID,bounds),75)

def avgRONNloop(ID):
    '''Average RONN score of loops'''
    return np.average(ronner(ID,TMHMM.bounds(ID,['inside','outside'])))

def avgRONNextloop(ID):
    '''Average RONN score of outside loops'''
    return np.average(ronner(ID,TMHMM.bounds(ID,['outside'])))

def avgRONNcytloop(ID):
    '''Average RONN score of inside loops'''
    return np.average(ronner(ID,TMHMM.bounds(ID,['inside'])))

def avgRONNNterm(ID):
    '''Average RONN score of the N-terminus, i.e. loop that precedes the first TM segment'''
    bounds = TMHMM.bounds(ID,['TMhelix'])
    if len(bounds)==0:
        return 'Unknown'
    else:
        bounds =[{'start':0,'end':bounds[0]['start']}]
        return np.average(ronner(ID,bounds))

def avgRONNCterm(ID):
    '''Average RONN score of the C-terminus, i.e. loop that follows the final TM segment'''
    bounds = TMHMM.bounds(ID,['TMhelix'])
    if len(bounds)==0:
        return 'Unknown'
    else:
        bounds = [{'start':bounds[-1]['end'],'end':-1}]
        return np.average(ronner(ID,bounds))

def avgRONNTM1_2(ID):
    '''Average RONN score for the loop between the first 2 TM segments'''
    bounds = TMHMM.bounds(ID,['inside','outside'])
    if len(bounds)<=1:
        return 'Unknown'
    else:
        bounds = [bounds[1]]
        return np.average(ronner(ID,bounds))

def RONNlongestloop(ID):
    '''Average RONN score for the longest loop'''
    bounds = TMHMM.bounds(ID,['inside','outside'])
    if len(bounds)==0:
        return 'Unknown'
    else:
        # catch in case the are multiple loops of same length. average the RONN across all loops
        longest = [{'len':bounds[0]['end']-bounds[0]['start'],'loop':bounds[0]}]
        for bound in bounds[1:]:
            length = bound['end']-bound['start']
            if length>longest[0]['len']:
                longest = [{'len':length,'loop':bound}]
            elif length == longest[0]['len']:
                longest.append({'len':length,'loop':bound})
        bounds = [x['loop'] for x in longest]
        return np.average([np.average(ronner(ID,[bound])) for bound in bounds])

def avgTMlen(ID):
    '''Average length of TM segments'''
    bounds = TMHMM.bounds(ID,['TMhelix'])
    if len(bounds)==0:
        return 'Unknown'
    else:
        return np.average([x['end']-x['start'] for x in bounds])

def membrCont(ID):
    '''Number of residues predicted to be part of a TM segment'''
    bounds = TMHMM.bounds(ID,['TMhelix'])
    if len(bounds)==0:
        return 'Unknown'
    else:
        return np.sum([x['end']-x['start'] for x in bounds])

def membrContNorm(ID):
    '''MembrCont / length of protein'''
    mc = membrCont(ID)
    if mc == 'Unknown':
        return 'Unknown'
    else:
        return mc/len(sequencer(ID))

def GESer(seq):
    '''Calculate GES hydrophobicity score per residue'''
    scale = {'A':1.60,'C':2.00,'D':-9.20,'E':-8.20,'F':3.70,'G':1.00,'H':-3.00,'I':3.10,'K':-8.80,'L':2.80,'M':3.40,'N':-4.80,'P':-0.20,'Q':-4.10,'R':-12.3,'S':0.60,'T':1.20,'V':2.60,'W':1.90,'Y':-0.70}
    return [scale[seq[x]] for x in range(0,len(seq),1)]
"""

def scaler(seq,window,scale):
    ProteinAnalysis(seq).protein_scale(scale,window)

def GESer(seq):
    '''Calculate GES hydrophobicity score per residue'''
    return scaler(seq,1,ProtParamData.eg)
"""
def avgHydroGES(ID):
    '''Average hydrophobicity (GES scale)'''
    return np.average(GESer(sequencer(ID)))

def windower(arr,window):
    return [np.average(arr[int(max(x-((window-1)/2),0)):int(min(x+((window-1)/2),len(arr)))]) for x in range(0,len(arr),1)]

def minhyd_19GES(ID):
    '''Minimum hydrophobicity over 19 residue windows '''
    return np.min(windower(GESer(sequencer(ID)),19))

def minhyd_41GES(ID):
    '''Minimum hydrophobicity over 41 residue windows'''
    return np.min(windower(GESer(sequencer(ID)),41))

def maxhyd_41GES(ID):
    '''Maximum hydrophobicity over 41 residue windows'''
    return np.max(windower(GESer(sequencer(ID)),41))

def OCTer(seq):
    '''Calculate Octanol score per residue'''
    scale = {'A':0.50,'R':1.81,'N':0.85,'D':3.64,'C':-0.02,'Q':0.77,'E':3.63,'G':1.15,'H':2.33,'I':-1.12,'L':-1.25,'K':2.80,'M':-0.67,'F':-1.71,'P':0.14,'S':0.46,'T':0.25,'W':-2.09,'Y':-0.71,'V':-0.46}
    return [scale[seq[x]] for x in range(0,len(seq),1)]

def nterm_hydOCT(ID):
    '''Average hydrophobicity of the N-terminus'''
    bounds = TMHMM.bounds(ID,['TMhelix'])
    if len(bounds)==0:
        return 'Unknown'
    else:
        bounds = bounds[0]
        bounds = [{'start':0,'end':bounds['start']}]
        return np.average(OCTer(TMHMM.sequences(ID,bounds)[0]))

def loop1_avghydOCT(ID):
    '''Average hydrophobicity of the first loop (Octanol-water partitioning scale)'''
    bounds = TMHMM.bounds(ID,['inside','outside'])
    if len(bounds)<=1:
        return 'Unknown'
    else:
        bounds = [bounds[1]]
        return np.average(OCTer(TMHMM.sequences(ID,bounds)[0]))

def loop1_minhyd_OCT19(ID):
    '''Minimum hydrophobicity of 19 residue windows of the first loop (Octanol-water partitioning scale)'''
    bounds = TMHMM.bounds(ID,['inside','outside'])
    if len(bounds)<=1:
        return 'Unknown'
    else:
        bounds = [bounds[1]]
        return np.min(windower(OCTer(TMHMM.sequences(ID,bounds)[0]),19))

def loop1_maxhyd_OCT19(ID):
    '''Maximum hydrophobicity of 19 residue windows of the first loop (Octanol-water partitioning scale)'''
    bounds = TMHMM.bounds(ID,['inside','outside'])
    if len(bounds)<=1:
        return 'Unknown'
    else:
        bounds = [bounds[1]]
        return np.max(windower(OCTer(TMHMM.sequences(ID,bounds)[0]),19))

def HYD1stTM(ID):
    '''Average Hydrophobicity of the first TM segment calc using GES scale'''
    bounds = TMHMM.bounds(ID,['TMhelix'])
    if len(bounds)==0:
        return 'Unknown'
    else:
        bounds = [bounds[0]]
        sequence = TMHMM.sequences(ID,bounds)[0]
        return np.average(GESer(sequence))

def HYDallTMs(ID):
    '''Average Hydrophobicity of all TM segments calc using GES scale'''
    ## I am not sure if this is correct. Effectively this gives you an average of averages
    ## alternative, could be an average of the TOTAL hydrophobicity for each helix.
    bounds = TMHMM.bounds(ID,['TMhelix'])
    if len(bounds)==0:
        return 'Unknown'
    else:
        sequences = TMHMM.sequences(ID,bounds)
        hydrophobicities = [np.average(GESer(sequence)) for sequence in sequences]
        return np.average(hydrophobicities)

def seq_maker(seq):
    '''Make peptide files for dG analysis'''
    with open('./TMbed/peptides/'+str(seq.seq)+'.seq','w') as g:
        g.write(str(seq.seq))

def calc_dG(seq):
    seq_maker(seq)
    result = subprocess.run(['./calc_dG.pl','./TMbed/peptides/'+str(seq.seq)+'.seq','-o','./TMbed/peptides/'+str(seq.seq)+'.pred','-outformat','text'],encoding='utf-8',stdout=subprocess.PIPE)
    result = result.stdout.strip()
    results = ''
    with open('./TMbed/peptides/'+str(seq.seq)+'.pred','r') as f:
        results = f.read()
    result = results.split('\n')[-2]
    #print(repr(result))
    result = result.split()[-1]
    #print(result)
    try:
        result = float(result)
    except:
        return 'Unknown'
    else:
        return result

def delG1stTM(ID):
    '''dG of insertion of the 1st TM segment'''
    bounds = TMHMM.bounds(ID,['TMhelix'])
    if len(bounds)==0:
        return 'Unknown'
    else:
        bounds = [bounds[0]]
        sequence = TMHMM.sequences(ID,bounds)[0]
        return calc_dG(sequence)
"""
def delGallTMs(ID):
    '''Average dG of insertion of all TM segments '''
    bounds = TMHMM.bounds(ID,['TMhelix'])
    if len(bounds)==0:
        return 'Unknown'
    else:
        sequences = TMHMM.sequences(ID,bounds)
        dGs = [calc_dG(seq) for seq in sequences]
        if not ('Unknown' in dGs):
            return np.average(dGs)
        else:
            return 'Unknown'
"""
def delGallTMs_avg(ID):
    '''Average dG of insertion of all TM segments '''
    bounds = TMHMM.bounds(ID,['TMhelix'])
    if len(bounds)==0:
        return 'Unknown'
    else:
        sequences = TMHMM.sequences(ID,bounds)
        dGs = [calc_dG(seq) for seq in sequences]
        if not ('Unknown' in dGs):
            return np.average(dGs)
        else:
            return 'Unknown'

def delGallTMs_sum(ID):
    '''Total dG of insertion of all TM segments '''
    bounds = TMHMM.bounds(ID,['TMhelix'])
    if len(bounds)==0:
        return 'Unknown'
    else:
        sequences = TMHMM.sequences(ID,bounds)
        dGs = [calc_dG(seq) for seq in sequences]
        if not ('Unknown' in dGs):
            return np.sum(dGs)
        else:
            return 'Unknown'

def aromatacityNorm(ID):
    '''Average aromaticity'''
    return ProteinAnalysis(sequencer(ID)).aromaticity()

def GPcount(ID):
    '''Total number of glycines and prolines in TMs / number of TMs'''
    bounds = TMHMM.bounds(ID,['TMhelix'])
    if len(bounds)==0:
        return 'Unknown'
    else:
        sequences = TMHMM.sequences(ID,bounds)
        G_count = np.sum([ProteinAnalysis(str(seq.seq)).count_amino_acids()['G'] for seq in sequences])
        P_count = np.sum([ProteinAnalysis(str(seq.seq)).count_amino_acids()['P'] for seq in sequences])
        num_helices = len(sequences)
        return (G_count+P_count)/num_helices

def numPosCyt(ID):
    '''Total (+) charges (R, K, H) on inside loops'''
    bounds = TMHMM.bounds(ID,['inside'])
    if len(bounds)==0:
        return 'Unknown'
    else:
        sequences = TMHMM.sequences(ID,bounds)
        R_count = np.sum([ProteinAnalysis(str(seq.seq)).count_amino_acids()['R'] for seq in sequences])
        K_count = np.sum([ProteinAnalysis(str(seq.seq)).count_amino_acids()['K'] for seq in sequences])
        H_count = np.sum([ProteinAnalysis(str(seq.seq)).count_amino_acids()['H'] for seq in sequences])
        return R_count+K_count+H_count

def numPosNormCyt(ID):
    '''numPosCyt / the total inside loop length'''
    bounds = TMHMM.bounds(ID,['inside'])
    if len(bounds)==0:
        return 'Unknown'
    else:
        sequences = TMHMM.sequences(ID,bounds)
        len_loops = np.sum([len(seq) for seq in sequences])
        npc = numPosCyt(ID)
        if npc == 'Unknown':
            return 'Unknown'
        else:
            return npc/len_loops

def numNegCyt(ID):
    '''Total (-) charges (E, D) on inside loops'''
    bounds = TMHMM.bounds(ID,['inside'])
    if len(bounds)==0:
        return 'Unknown'
    else:
        sequences = TMHMM.sequences(ID,bounds)
        D_count = np.sum([ProteinAnalysis(str(seq.seq)).count_amino_acids()['D'] for seq in sequences])
        E_count = np.sum([ProteinAnalysis(str(seq.seq)).count_amino_acids()['E'] for seq in sequences])
        return D_count+E_count

def numNegNormCyt(ID):
    '''numNegCyt / the total inside loop length '''
    bounds = TMHMM.bounds(ID,['inside'])
    if len(bounds)==0:
        return 'Unknown'
    else:
        sequences = TMHMM.sequences(ID,bounds)
        len_loops = np.sum([len(seq) for seq in sequences])
        nnc =numNegCyt(ID)
        if nnc == 'Unknown':
            return 'Unknown'
        else:
            return nnc/len_loops

def numPosExt(ID):
    '''Total (+) charges (R, K, H) on outside loops'''
    bounds = TMHMM.bounds(ID,['outside'])
    if len(bounds)==0:
        return 'Unknown'
    else:
        sequences = TMHMM.sequences(ID,bounds)
        R_count = np.sum([ProteinAnalysis(str(seq.seq)).count_amino_acids()['R'] for seq in sequences])
        K_count = np.sum([ProteinAnalysis(str(seq.seq)).count_amino_acids()['K'] for seq in sequences])
        H_count = np.sum([ProteinAnalysis(str(seq.seq)).count_amino_acids()['H'] for seq in sequences])
        return R_count+K_count+H_count

def numPosNormExt(ID):
    '''numPosCyt / the total outside loop length'''
    bounds = TMHMM.bounds(ID,['outside'])
    if len(bounds)==0:
        return 'Unknown'
    else:
        sequences = TMHMM.sequences(ID,bounds)
        len_loops = np.sum([len(seq.seq) for seq in sequences])
        npe = numPosExt(ID)
        if npe == 'Unknown':
            return 'Unknown'
        else:
            return npe/len_loops

def numNegExt(ID):
    '''Total (-) charges (E, D) on outside loops'''
    bounds = TMHMM.bounds(ID,['outside'])
    if len(bounds)==0:
        return 'Unknown'
    else:
        sequences = TMHMM.sequences(ID,bounds)
        D_count = np.sum([ProteinAnalysis(str(seq.seq)).count_amino_acids()['D'] for seq in sequences])
        E_count = np.sum([ProteinAnalysis(str(seq.seq)).count_amino_acids()['E'] for seq in sequences])
        return D_count+E_count

def numNegNormExt(ID):
    '''numNegCyt / the total outside loop length '''
    bounds = TMHMM.bounds(ID,['outside'])
    if len(bounds)==0:
        return 'Unknown'
    else:
        sequences = TMHMM.sequences(ID,bounds)
        len_loops = np.sum([len(seq.seq) for seq in sequences])
        nne = numNegExt(ID)
        if nne == 'Unknown':
            return 'Unknown'
        else:
            return nne/len_loops

def numPos_LongestCytLoop(ID):
    '''Total (+) charges (R, K, H) on the longest cytoplasmic loop '''
    bounds = TMHMM.bounds(ID,['inside'])
    if len(bounds)==0:
        return 'Unknown'
    else:
        sequences = TMHMM.sequences(ID,bounds)
        longest = [(len(sequences[0]),sequences[0])]
        for sequence in sequences:
            length = len(sequence)
            if length>longest[0][0]:
                longest = [(length,sequence)]
            else:
                longest.append((length,sequence))
        RKH_counts = np.sum([ProteinAnalysis(str(sequence[1].seq)).count_amino_acids()['R']+ProteinAnalysis(str(sequence[1].seq)).count_amino_acids()['K']+ProteinAnalysis(str(sequence[1].seq)).count_amino_acids()['H'] for sequence in longest])/len(longest)
        return RKH_counts

def nterm_neg(ID):
    '''Total (-) charges (E, D) on the N-terminus'''
    bounds = TMHMM.bounds(ID,['TMhelix'])
    if len(bounds)==0:
        return 'Unknown'
    else:
        bounds = bounds[0]
        bounds = [{'start':0,'end':bounds['start']}]
        sequence = TMHMM.sequences(ID,bounds)[0]
        D_count = ProteinAnalysis(str(sequence.seq)).count_amino_acids()['D']
        E_count = ProteinAnalysis(str(sequence.seq)).count_amino_acids()['E']
        return D_count+E_count

def len1_2loop(ID):
    '''Length of the loop between the first two TM segments'''
    bounds = TMHMM.bounds(ID,['inside','outside'])
    if len(bounds)<2:
        return 'Unknown'
    else:
        bounds = bounds[1]
        return bounds['end']-bounds['start']

def longestCytLoop(ID):
    '''Length of the longest cytoplasmic loop'''
    bounds = TMHMM.bounds(ID,['inside'])
    if len(bounds)==0:
        return 'Unknown'
    else:
        sequences = TMHMM.sequences(ID,bounds)
        longest = len(sequences[0])
        for sequence in sequences:
            length = len(sequence)
            if length>longest:
                longest = length
        return longest

def longestCytLoopNorm(ID):
    '''Length of the longest cytoplasmic loop divided by the length of the protein'''
    bounds = TMHMM.ss_elements(ID)
    if len(bounds)<2:
        return 'Unknown'
    else:
        length = bounds[-1]['end']-bounds[0]['start']
        lcl = longestCytLoop(ID)
        if lcl == 'Unknown':
            return 'Unknown'
        else:
            return lcl/length

def longestExtLoop(ID):
    '''Length of the longest extracellular loop'''
    bounds = TMHMM.bounds(ID,['outside'])
    if len(bounds)==0:
        return 'Unknown'
    else:
        sequences = TMHMM.sequences(ID,bounds)
        longest = len(sequences[0])
        for sequence in sequences:
            length = len(sequence)
            if length>longest:
                longest = length
        return longest

def longestExtLoopNorm(ID):
    '''Length of the longest extracellular loop divided by the length of the protein'''
    bounds = TMHMM.ss_elements(ID)
    if len(bounds)<2:
        return 'Unknown'
    else:
        length = bounds[-1]['end']-bounds[0]['start']
        lel = longestExtLoop(ID)
        if lel == 'Unknown':
            return 'Unknown'
        else:
            return lel/length

def lenNterm(ID):
    '''Length of N-terminus'''
    bounds = TMHMM.bounds(ID,['TMhelix'])
    if len(bounds)==0:
        return 'Unknown'
    else:
        bounds = bounds[0]
        return bounds['start']-0

def lenNtermNorm(ID):
    '''LenNterm / length of protein'''
    bounds = TMHMM.ss_elements(ID)
    if len(bounds)<2:
        return 'Unknown'
    else:
        length = bounds[-1]['end']-bounds[0]['start']
        lnt = lenNterm(ID)
        if lnt == 'Unknown':
            return 'Unknown'
        else:
            return lnt/length

def lenCterm(ID):
    '''Length of C-terminus'''
    ss_elem = TMHMM.ss_elements(ID)
    if len(ss_elem)==0:
        return 'Unknown'
    bounds = TMHMM.bounds(ID,['TMhelix'])
    if len(bounds)==0:
        return 'Unknown'
    return ss_elem[-1]['end']-bounds[-1]['end']

def lenCtermNorm(ID):
    '''LenCterm / length of protein'''
    bounds = TMHMM.ss_elements(ID)
    if len(bounds)==0:
        return 'Unknown'
    else:
        length = bounds[-1]['end']-bounds[0]['start']
        lct = lenCterm(ID)
        if lct == 'Unknown':
            return 'Unknown'
        else:
            return lct/length

def seqLen(ID):
    '''Protein length, i.e. number of residues'''
    bounds = TMHMM.ss_elements(ID)
    if len(bounds)==0:
        return 'Unknown'
    return bounds[-1]['end']-bounds[0]['start']

def pI(ID):
    '''Isoelectric point'''
    bounds = TMHMM.ss_elements(ID)
    bounds = [{'start':bounds[0]['start'],'end':bounds[-1]['end']}]
    sequence = TMHMM.sequences(ID,bounds)[0]
    return ProteinAnalysis(str(sequence.seq)).isoelectric_point()


def numTM(ID):
    '''get the number of predicted TM'''
    bounds = TMHMM.bounds(ID,['TMhelix'])
    return len(bounds)


def NtermIN(ID):
    '''Is the Nterminus inside?'''
    bounds = TMHMM.ss_elements(ID)
    if not(bounds[0]['ss']=='TMhelx'): #catch if the first element is a TM helix
        if bounds[0]['ss']=='inside':
            return 'TRUE'
        else:
            return 'FALSE'
    else:
        if bounds[1]['ss']=='inside':
            return 'FALSE'
        else:
            return 'TRUE'

def CtermIN(ID):
    '''Is the Cterminus inside?'''
    bounds = TMHMM.ss_elements(ID)
    if not(bounds[-1]['ss']=='TMhelx'): #catch if the last element is a TM helix
        if bounds[-1]['ss']=='inside':
            return 'TRUE'
        else:
            return 'FALSE'
    else:
        if bounds[-2]['ss']=='inside':
            return 'FALSE'
        else:
            return 'TRUE'

def signalp(ID):
    '''Is there a signal peptide?'''
    bounds = TMHMM.sp_ss_elements(ID)
    if bounds[0]['ss']=='signalp':
        return 'TRUE'
    else:
        return 'FALSE'

fxns_to_run ={'hotloops':hotloops,'avgRONNTM':avgRONNTM,'avgRONN':avgRONN,'q25RONN':q25RONN,'q75RONN':q75RONN,'avgRONNloop':avgRONNloop,'avgRONNextloop':avgRONNextloop,'avgRONNcytloop':avgRONNcytloop,'avgRONNNterm':avgRONNNterm,'avgRONNCterm':avgRONNCterm,'avgRONNTM1_2':avgRONNTM1_2,'RONNlongestloop':RONNlongestloop,'avgTMlen':avgTMlen,'membrCont':membrCont,'membrContNorm':membrContNorm,'avgHydroGES':avgHydroGES,'minhyd_19GES':minhyd_19GES,'minhyd_41GES':minhyd_41GES,'maxhyd_41GES':maxhyd_41GES,'nterm_hydOCT':nterm_hydOCT,'loop1_avghydOCT':loop1_avghydOCT,'loop1_minhyd_OCT19':loop1_minhyd_OCT19,'loop1_maxhyd_OCT19':loop1_maxhyd_OCT19,'HYD1stTM':HYD1stTM,'HYDallTMs':HYDallTMs,'delG1stTM':delG1stTM,'delGallTMs_sum':delGallTMs_sum,'delGallTMs_avg':delGallTMs_avg,'aromatacityNorm':aromatacityNorm,'GPcount':GPcount,'numPosCyt':numPosCyt,'numPosNormCyt':numPosNormCyt,'numNegCyt':numNegCyt,'numNegNormCyt':numNegNormCyt,'numPosExt':numPosExt,'numPosNormExt':numPosNormExt,'numNegExt':numNegExt,'numNegNormExt':numNegNormExt,'numPos_LongestCytLoop':numPos_LongestCytLoop,'nterm_neg':nterm_neg,'len1_2loop':len1_2loop,'longestCytLoop':longestCytLoop,'longestCytLoopNorm':longestCytLoopNorm,'longestExtLoop':longestExtLoop,'longestExtLoopNorm':longestExtLoopNorm,'lenNterm':lenNterm,'lenNtermNorm':lenNtermNorm,'lenCterm':lenCterm,'lenCtermNorm':lenCtermNorm,'seqLen':seqLen,'pI':pI,'NtermIN':NtermIN,'CtermIN':CtermIN,'SignalP':signalp}

def runner(ID):
    if not(os.path.isfile('./TMbed/'+ID+'_improve.tsv')):
        results = {fxn:fxns_to_run[fxn](ID) for fxn in fxns_to_run.keys()}
        #results = {}
        #for fxn in fxns_to_run.keys():
                #print(fxn)
                #results[fxn]=fxns_to_run[fxn](ID)
        with open('./TMbed/'+ID+'_improver.tsv','w') as g:
            for result in results.keys():
                g.write(result+'\t'+str(results[result])+'\n')
    else:
        results = {}
        with open('./TMbed/'+ID+'_improve.tsv','r') as f:
            for line in f.readlines():
                (fxn,result)=line.strip().split('\t')
                results[fxn]=result
    return (ID,results)

if __name__ ==  '__main__':
    print('Calculating features based on IMProve by Saladi et al')
    all_data={}
    with open(argv[1],'r') as f:
        line = f.readline()
        header = line.strip().split('\t')
        for line in f.readlines():
            line = line.strip().split('\t')
            data = {x:y for (x,y) in zip(header,line)}
            #all_data[data['UniProt_Accession']]=data
            all_data[data['Target_ID']]=data

    for target in all_data.keys():
        with open('./TMbed/sequences/'+target+'.faa','w') as g:
            g.write('>'+target+'\n'+all_data[target]['KB_Protein_Sequence']+'\n')

    targets = [target for target in all_data.keys() if not(all_data[target]['KB_Protein_Sequence']=='Unknown')]
    p = mp.Pool()
    my_results = list(tqdm(p.imap(runner, targets), total=len(targets)))
    p.close()
    p.join()
    #my_results = list(tqdm(map(runner,targets),total=len(targets)))
    my_results = {x[0]:x[1] for x in my_results}

    new_header = [x for x in fxns_to_run.keys()]

    #write out the output file
    with open(argv[2],'w') as g:
        g.write('\t'.join(header)+'\t'+'\t'.join([argv[3]+'_'+x for x in new_header])+'\n')
        for t in all_data.keys():
            if t in my_results.keys():
                g.write('\t'.join([all_data[t][x] for x in header])+'\t'+'\t'.join([str(my_results[t][it]) for it in new_header])+'\n')
            else:
                g.write('\t'.join([all_data[t][x] for x in header])+'\t'+'\t'.join(['Unknown']*len(new_header))+'\n')
