import argparse
from Bio.Seq import Seq
import pandas as pd
import re
import sys
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO

"""
This script outputs two files: a text file for stats on each
"""

parser = argparse.ArgumentParser()

parser.add_argument('-p', '--prediction', type=str, required=True, help='hmm prediction in genewise')
parser.add_argument('-s', '--summary', type=str, required=True, help='sumamry of PRDM9 prediction')
parser.add_argument('-i', '--input', type=str, required=True, help='genewise output file path')
parser.add_argument('-a', '--accession', type=str, required=True, help='accession number')
parser.add_argument('-o', '--output', type=str, required=True, help='summary output file path')
parser.add_argument('-f', '--fasta', type=str, required=True, help='output fasta file path SET')
parser.add_argument('-c', '--cds', type=str, required=True, help='output fasta file path full sequence')
parser.add_argument('-l', '--log', type=str, required=True, help='log file')

args = parser.parse_args()

flog  = open(args.log,"w")
# output file
f = open(args.output, "w")
f.write("SeqID;Contig;mrna;Status;Nb ZF hits in annotated protein;Pattern;Pattern num;Match num;Tandem num;ZF num;ZF name;Start in prot;End in prot;Length;uniformised ZF string;original ZF string;Contig;mrna;dna sequence;dna sequence reading strand;dna sequence length\n")

def processCSVFile(fname:str):
    df = pd.read_csv(fname, sep=';', header=0)
    return df

def update(seqname, row, dico):
    dico.update({seqname: row}) 

# read hmm SET prediction
print("Read HMM output...")
df_hmm = processCSVFile(args.prediction)
print(df_hmm)
dico_protein_hmm = {}
#df_hmm.apply(lambda row: update(row.SeqID, row, dico), axis=1)
df_hmm.apply(lambda row: update(row.SeqID,[row['Nb SET domains'],row['SET domain start'],row['SET domain end']], dico_protein_hmm), axis=1)

# print(df_hmm)
# candidates = list(df_hmm.SeqID)
# print(candidates)

# read  PRDM9 prediction
print("Read prdm9 summary...")
df_summary = processCSVFile(args.summary)
print("Candidates prdm9:")
candidates = df_summary[(df_summary['Nb KRAB domains'] > 0) & (df_summary['Nb SET domains'] > 0)]
candidates = list(candidates.SeqID)
print(candidates)



## Reading the genewise file
with open(args.input, 'r') as reader:
    line = reader.readline()
    output = {}
    overall_num = 1
    index_genewise = 0
    while line:

        if 'ERROR DETECTED DURING GENEWISEDB' in line:
            with open(args.output, 'w') as writer, open(args.cds,'w') as faawriter:
                faawriter.write('>fasta ERROR DETECTED DURING GENEWISEDB\nX\n')
                writer.write('ERROR DETECTED DURING GENEWISEDB')
                print("ERROR DETECTED DURING GENEWISEDB")
                SeqIO.write([],args.fasta+".prot", "fasta")
                SeqIO.write([],args.fasta, "fasta")
            quit()

        if '>Results' in line:
            introns      = []
            intronstart  = 0
            intronend    = 0
            pseudoStatus = "No"
            seq          = ''
            dnaseq       = ''
            stop_shift   = []
            QueryID      = line.strip().split(' ')[2]
            TargetID     = line.strip().split(' ')[4].split(':')[0]
            adj          = line.strip().split(' ')[4].split(':')[1]
            GeneID       = line.strip().split(' ')[4].split(':')[2]
            titlenum     = 1
            index_genewise += 1

            ## Sometimes contains a c: we remove it
            if 'c' in adj:
                adj = adj.replace('c','')

## We make sure the chromosomal positions are in ascending order
            if int(adj.split('-')[0]) > int(adj.split('-')[1]):
                Adjust = [adj.split('-')[1], adj.split('-')]
                strand = '-'
            else:
                Adjust = adj.split('-')
                strand = '+'

## Getting locus title and positions
# The positions are relative to the nucleic sequence, not the chromosome sequence
        elif line.startswith('Gene') and not 'Paras' in line:
            if len(line.split(' ')) == 2:
                title = GeneID+'_'+str(titlenum)+'_'+str(overall_num)
                titlenum    += 1
                print("Parsing " + title)
            elif len(line.split(' ')) > 2:
                TargetRange = [line.strip().split(' ')[1], line.strip().split(' ')[2]]
                if 'pseudogene' in line:
                    pseudoStatus = "Yes"
## Must account for target strand: negative if the range is in decreasing order

                if int(TargetRange[0]) < int(TargetRange[1]):
                    AdjustedRange = TargetRange
                else:
                    AdjustedRange = [TargetRange[1], TargetRange[0]]

## The true positions are the range + the chromosome start
                AdjustedRange[0] = str(int(AdjustedRange[0]) + int(Adjust[0]))
                AdjustedRange[1] = str(int(AdjustedRange[1]) + int(Adjust[0]))
                print(title + " range = " + str(AdjustedRange[0]) + '-' + str(AdjustedRange[1]))

## Reading exons to get introns by deduction
        elif line.strip().startswith('Exon'):
            if intronstart == 0:
                intronstart = line.strip().split(' ')[2]
                alignstart  = line.strip().split(' ')[1]
            elif intronstart != 0:
                intronend = line.strip().split(' ')[1]
                introns.append([intronstart, intronend])
                print("Intron at positions: " + str(intronstart) + '-' + str(intronend))
                intronstart = line.strip().split(' ')[2]

        elif '>' in line and '.sp' in line:
                    line = reader.readline()
                    print("Reading dna sequence for " + title)
                    while not '/' in line:
                        dnaseq += line.rstrip()
                        line = reader.readline()
                    output[args.accession+'-'+TargetID+'-'+title] = [TargetID, AdjustedRange, strand, QueryID, stop_shift, introns, seq, alignstart, pseudoStatus,index_genewise,dnaseq]

## Getting sequence
## -Modified by Simon :remove_cr
        elif '>' in line and '.pep' in line:
            line = reader.readline()
            print("Reading sequence for " + title)
            while not '/' in line:
                seq += line.rstrip()
                line = reader.readline()
            remove_cr = 0    
            for i in range(len(seq)):
                if seq[i] == '\n':
                    remove_cr += 1
                if seq[i] == 'X':
                    stop_shift.append(i - remove_cr + 1)
                    print("Stop codon or frameshift detected in " + title)
            #output[args.accession+'-'+TargetID+'-'+title] = [TargetID, AdjustedRange, strand, QueryID, stop_shift, introns, seq, alignstart, pseudoStatus,index_genewise,dnaseq]
            print(title + " finished parsing")
            overall_num += 1
        line = reader.readline()
        
## Writing on both the fasta output and the text output
with open(args.output, 'w') as writer, open(args.cds, 'w') as faawriter:

## We go through all elements in our dictionary
    nb_seq = 0  # nb de séquences dans le fichier  HMM
    nb_seq_processed = 0 # nb de séquences traduites 
    nb_seq_processed_long_enough = 0 # nb de séquences traduites dont la traduction est assez longue pour  contenir le domaine SET
    nb_sequences_mutiple_SET = 0
    #for seqid in dico_protein_hmm.keys():
    # SET_sequences_dna_dico = {}
    SET_sequences_dna = []
    SET_sequences_prot = []

    for elt in output:

        flog.write("========================================\n")
        flog.write("Processing "+elt+"\n")
        flog.write("========================================\n")
        if elt in dico_protein_hmm and elt in candidates:
            print("ok")
            print(dico_protein_hmm[elt])
            hmm_SET  = dico_protein_hmm[elt]
            if hmm_SET[0] > 1 :
                faawriter.write('>Too many SET domains\nX\n')
                writer.write('TOO MANY SET DOMAINS')
                print("TOO MANY SET DOMAINS")
                SeqIO.write([],args.fasta+".prot", "fasta")
                SeqIO.write([],args.fasta, "fasta")
                quit()

        else:
            print("not ok : "+elt+ " is not in "+args.prediction+ " and " + args.summary)
            flog.write("Not found in "+args.prediction+ " and " + args.summary+"\n")
            continue
            #sys.exit("ERROR")
## Accounting for empty lists by adding NA value
        if output[elt][4] == []:
            output[elt][4].append('NA')
        if output[elt][5] == []:
            output[elt][5].append('NA')

## Correcting intron position based on protein positions
        if output[elt][5] != ['NA']:
            k = 0
            intronadjust = 0
            while k < len(output[elt][5]):
                buffer = output[elt][5][k]
                output[elt][5][k] = str(round((int(output[elt][5][k][0]) - (int(output[elt][7]) + intronadjust))/3))
                intronadjust += (int(buffer[1]) - int(buffer[0]))
                k += 1


## Writing fasta
## Order: prot title, chr, stops-n-shifts, introns, prot length, chromosome range, strand, rep id, pseudostatus
        intronlist = []
        for intron in output[elt][5]:
            intronlist.append(intron)
        shiftlist = []
        for shift in output[elt][4]:
            shiftlist.append(str(shift))
        protlength = len(output[elt][6].replace('\n', ''))
        faawriter.write(f">{elt} {output[elt][0].split(':')[0]},{';'.join(shiftlist)},")
        faawriter.write(f"{';'.join(intronlist)},{str(protlength)},{str(output[elt][1][0])}-{str(output[elt][1][1])},")
        faawriter.write(f"{output[elt][2]},{output[elt][3]},{output[elt][8]},{output[elt][9]}\n")
        faawriter.write(output[elt][6])
        faawriter.write("\n")
        protein_seq = output[elt][6]
        #print("Protein seq. =           " + output[elt][6])
        #print("Dna seq. =               " + output[elt][10])
        dna_seq = output[elt][10]
        bio_dna_seq = Seq(dna_seq)
        translated_dna = bio_dna_seq.translate()
        #print("Transl. dna seq. =       " + translated_dna)

        flog.write("DNA sequence :\n")
        flog.write(dna_seq)
        flog.write("\n")

        flog.write("Full protein :\n")
        flog.write(protein_seq)
        flog.write("\n")

        flog.write("Translated protein :\n")
        flog.write(str(translated_dna))
        flog.write("\n")

        status = "OK, the translated DNA sequence has the same length as the annotated protein sequence."
        # Create the  part of the translated protein which is correct (i.e util frame shift)
        correct_protein  = []
        flag_fs = False
        for idx in range(0, len(translated_dna)) :
            if translated_dna[idx] ==  protein_seq[idx] :
                correct_protein.append(translated_dna[idx])
            else :
                print("Frameshift!")
                flag_fs = True
                status = "Frameshift: the translated DNA sequence is shorter than the  annotated protein sequence."
                break
        correct_protein = "".join(correct_protein)
        print("Frameshift =             " + str(flag_fs))    
        flog.write("Corr. Transl. dna seq :\n")
        flog.write(correct_protein)
        flog.write("\n")   
        #print("Corr. Transl. dna seq. = " + correct_protein)



        # get SET
        start_SET = hmm_SET[1] - 1
        end_SET = hmm_SET[2] - 1

        if (end_SET + 1) > len(correct_protein):
            #if flag_complete == False:
            if flag_fs == True:
                print("Partial sequence is too short")
            else:
                print("Full sequence is too short")
                sys.exit("Full sequence is too short")
        else :  
            SET_domain_protein = correct_protein[start_SET:end_SET+1]
            SET_domain_dna = dna_seq[start_SET*3:(end_SET+1)*3]

            print("SET_dna = "+SET_domain_dna)    
            print("SET_prot = "+SET_domain_protein)    
            check = Seq( SET_domain_dna).translate()
            flog.write("SET domain protein\n")
            flog.write(SET_domain_protein)
            flog.write("\n")
            flog.write("SET domain translated\n")
            flog.write(str(check))
            flog.write("\n")
            if check != Seq(SET_domain_protein) :
                ratio = diff_seq(str(check),SET_domain_protein)
                flog.write("Ratio = "+str(ratio)+"\n")
                if ratio < 0.95:
                    sys.exit("SET domain protein and dna are different")  
            nb_seq_processed_long_enough +=1
            record_dna = SeqRecord(
                Seq(SET_domain_dna),
                id=elt,
                name=elt,
                description="dna SET domain of "+elt,
            )
            # SET_sequences_dna_dico[seqid]=(record_dna)
            SET_sequences_dna.append(record_dna)

            record_prot = SeqRecord(
                Seq(SET_domain_protein),
                id=elt,
                name=elt,
                description="dnaprotein SET domain of "+elt,
            )
            SET_sequences_prot.append(record_prot)            

print(SET_sequences_prot)
print(SET_sequences_dna)
if nb_seq_processed_long_enough >= 1 :
    SeqIO.write(SET_sequences_prot,args.fasta+".prot", "fasta")
    SeqIO.write(SET_sequences_dna,args.fasta, "fasta")
else:
    print("No sequence to write")
    SeqIO.write(SET_sequences_prot,args.fasta+".prot", "fasta")
    SeqIO.write(SET_sequences_dna,args.fasta, "fasta")

## Writing text
## Order: prot title, chr, start, end, strand, prot length, rep id, nb stops-n-shifts, stops-n-shifts, nb introns, introns, pseudostatus
#        shift_no_na = [x for x in output[elt][4] if x != 'NA']
#        intron_no_na = [x for x in output[elt][5] if x != 'NA']
#        writer.write(f"{elt}\t{output[elt][0].split(':')[0]}\t{output[elt][1][0]}\t{output[elt][1][1]}\t{output[elt][2]}\t{str(protlength)}")
#        writer.write(f"\t{output[elt][3]}\t{str(len(shift_no_na))}\t{';'.join(shiftlist)}\t{str(len(intron_no_na))}\t{';'.join(intronlist)}\t{output[elt][8]}\t{output[elt][9]}\n")
