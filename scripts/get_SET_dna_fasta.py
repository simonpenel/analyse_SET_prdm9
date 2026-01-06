# version 1.1
# ============


import argparse
import time
import os
import sys
import pandas as pd
import re
import numpy as np
import subprocess
#from BCBio import GFF
from Bio import SeqIO
from Bio import codonalign
from Bio.Seq import Seq
from Bio.codonalign import CodonSeq
from Bio.SeqRecord import SeqRecord
parser = argparse.ArgumentParser()

parser.add_argument('-i', '--input', type=str, required=True, help='hmm SET prediction output')
parser.add_argument('-s', '--summary', type=str, required=True, help='sumamry of PRDM9 prediction')
parser.add_argument('-p', '--protein', type=str, required=True, help='protein in fasta format')
parser.add_argument('-d', '--dna', type=str,required=True, help='path to fasta dna file')
parser.add_argument('-g', '--gff', type=str,required=True, help='path to gff file')
parser.add_argument('-o', '--output', type=str, required=True, help='output file path')
parser.add_argument('-l', '--log', type=str, required=True, help='log file path')
parser.add_argument('-w', '--warnings', type=str, required=True, help='warnings file path')

args = parser.parse_args()


#-------------------------------------------------------------------------
# Fonction processExonsGff
# fill 3 dictionnaries :
# dico_exons_pos: (contig, mrna) -> liste des (start,end,strand) des exons
# dico_cds_pos:   (contig, mrna) -> liste des (start,end,strand) des cds
# dico_prot:      protein name   -> liste des (contig,mrna)
#
# Notes on GFF3 Fields:
#
# Fields must be tab-separated. Also, all but the final field in each feature line must contain a value; "empty" columns should be denoted with a '.'
#
#     seqname - name of the chromosome or scaffold; chromosome names can be given with or without the 'chr' prefix. Important note: the seqname must be one used within Ensembl, i.e. a standard chromosome name or an Ensembl identifier such as a scaffold ID, without any additional content such as species or assembly. See the example GFF output below.
#     source - name of the program that generated this feature, or the data source (database or project name)
#     feature - feature type name, e.g. Gene, Variation, Similarity
#     start - Start position* of the feature, with sequence numbering starting at 1.
#     end - End position* of the feature, with sequence numbering starting at 1.
#     score - A floating point value.
#     strand - defined as + (forward) or - (reverse).
#     frame - One of '0', '1' or '2'. '0' indicates that the first base of the feature is the first base of a codon, '1' that the second base is the first base of a codon, and so on..
#     attribute - A semicolon-separated list of tag-value pairs, providing additional information about each feature.
#
# *- Both, the start and end position are included. For example, setting start-end to 1-2 describes two bases, the first and second base in the sequence.
#
#-------------------------------------------------------------------------
def processExonsGff(gff:str):
    with open(gff, 'r') as reader:
        print("Processing gff... (This may take several minutes)")
        print("Reading gff...")
        for line in reader:
            if line.startswith('#'):
                continue
            split_line = line.split('\t')
            # Processing exons
            if split_line[2] == 'exon':
                contig=split_line[0]
                start=split_line[3]
                end=split_line[4]
                strand=split_line[6]
                exon_info = split_line[8]
                exon_infos = exon_info.split(';')
                parent = "none"
                for info in exon_infos:
                    infos = info.split("=")
                    if infos[0] == "Parent":
                        parent = infos[1]
                if (contig,parent) in dico_exons_pos:
                    dico_exons_pos[(contig,parent)].append([start,end,strand])
                else :
                    dico_exons_pos[(contig,parent)] = []
                    dico_exons_pos[(contig,parent)].append([start,end,strand])

            #processing cds
            if split_line[2] == 'CDS':
                contig=split_line[0]
                start=split_line[3]
                end=split_line[4]
                strand=split_line[6]
                frame=split_line[7]
                cds_gene_id = "none"
                prot_name = "none"
                cds_info   = split_line[8]
                cds_infos = cds_info.split(';')
                parent = "none"
                for info in cds_infos:
                    infos = info.split("=")
                    if infos[0] == "Parent":
                        parent = infos[1]
                flag_gene = 0
                flag_prot = 0
                xrefs = cds_info.split(';')[2].split(",")
                for xref in xrefs:
                    ref=xref.split(':')
                    if ref[0] == "Dbxref=GeneID" or ref[0] == "GeneID" :
                        cds_gene_id = ref[1]
                        flag_gene = 1
                    if ref[0] == "GenBank"  or ref[0]== "Dbxref=GenBank":
                        prot_name = ref[1]
                        flag_prot = 1
                    if ref[0] == "Genbank"  or ref[0] == "Dbxref=Genbank":
                        prot_name = ref[1]
                        flag_prot = 1
                    if ref[0] == "NCBI_GP"  or ref[0] == "Dbxref=NCBI_GP":
                        prot_name = ref[1]
                        flag_prot = 1
                if flag_gene == 0 :
                    xrefs = cds_info.split(';')
                    for xref in xrefs:
                        ref=xref.split('=')
                        if ref[0] == "locus_tag" :
                            cds_gene_id = ref[1]
                            flag_gene = 1
                if cds_gene_id == "none":
                    fwarn.write("WARNING: Unable to get gene id : ")
                    fwarn.write(cds_info)
                if prot_name == "none":
                    fwarn.write("WARNING: Unable to get protein name : ")
                    fwarn.write(cds_info)
                if prot_name != "none" and cds_gene_id != "none":
                    if prot_name in dico_prot:
                        dico_prot[prot_name].append([contig,parent])
                    else :
                        dico_prot[prot_name] = []
                        dico_prot[prot_name].append([contig,parent])
                    if (contig,parent) in dico_cds_pos:
                        dico_cds_pos[(contig,parent)].append([start,end,strand,frame])
                    else :
                        dico_cds_pos[(contig,parent)] = []
                        dico_cds_pos[(contig,parent)].append([start,end,strand,frame])

def translate_protein(contig_mrna:[str,str]):  # renvoie [tag, dna sequence] la tag indique si la sequence est complete
    print(contig_mrna)
    sequence_pos = []
    cds_features = dico_cds_pos[(contig_mrna[0],contig_mrna[1])]
    #  get the strand of the first cds (should be the same for all)
    cds_strand = cds_features[0][2]
    flog.write("Strand = "+cds_strand+"\n")
    flog.write("CDS   : ")
    #  write cds info on log and check if all the cds have the same strand
    for cds in cds_features:
        start = int(cds[0])
        end = int(cds[1])
        frame = int(cds[3])
        flog.write("["+str(start)+"-"+str(end)+"] ("+str(frame)+") ")
        if cds[2] != cds_strand :
            sys.exit("Error: different strands")
    flog.write("\n")
    # get the range of the protein according to the cds ranges,
    # and the first and last cds
    if  cds_strand  == "+" :
        first_cds = cds_features[0]
        last_cds = cds_features[len(cds_features)-1]
        frame_first_cds = int(first_cds[3])
        frame_last_cds = int(last_cds[3])
        start_prot = int(first_cds[0]) + frame_first_cds
        end_prot = int(last_cds[1])
    elif cds_strand  == "-" :
        last_cds = cds_features[0]
        first_cds = cds_features[len(cds_features)-1]
        start_prot = int(first_cds[0])
        end_prot = int(last_cds[1])
        frame_first_cds = int(first_cds[3])
        frame_last_cds = int(last_cds[3])
    else :
        sys.exit("Unknown strand")
    flog.write("Protein range (according to CDS) = "+str(start_prot)+"-"+str(end_prot)+"\n")
    # if cds_strand  == "+" :
    #     start_prot = start_prot + frame_first_cds
    #     end_prot = end_prot + 3 - frame_last_cds
    # else :
    #     start_prot = start_prot + frame_first_cds
    #     end_prot = end_prot - frame_last_cds
    # flog.write("Protein range (after check for frame) = "+str(start_prot)+"-"+str(end_prot)+"\n")
    if cds_strand == "+" :
        # direct strand
        num_cds = 1
        for cds_feat in cds_features:
            start = int(cds_feat[0])
            end = int(cds_feat[1])
            flog.write("["+str(start)+"-"+str(end)+"]")
            # get the postion of exon from the cds start to the cds end
            for pos in range(start, end + 1):
                if pos >= start_prot and pos < end_prot :
                    sequence_pos.append(pos-1) # pos -1 car l'indexation commence à 0 dans le fichier qui contient l'adn
            num_cds += 1
    else :
        # reverse strand
        reverse = list(reversed(cds_features))
        num_cds = 1
        nb_cds = len(cds_features)
        for cds_feat in cds_features:
            start = int(cds_feat[1])
            end = int(cds_feat[0])
            flog.write("["+str(start)+"-"+str(end)+"]")
            # get the postion of exon from the cds start to the cds end
            for pos in range(start , end -1 , -1):
                if pos > start_prot + 2 - frame_first_cds  and pos <= end_prot :
                    sequence_pos.append(pos - 1) # pos -1 a cause de l'indexation qui commence a 0
            num_cds +=1
        reverse_seq=list(reversed(sequence_pos))
        sequence_pos = reverse_seq
    flog.write("\n")   
    # get the dna sequence of the contig
    genome_seq  = dico_genome[contig_mrna[0]]
    raw_seq = genome_seq.seq
    # build the coding sequence of the protein (for information)
    dna_seq = ""
    for i in sequence_pos:
        dna_seq += raw_seq[i]
    flog.write("DNA sequence:\n")
    flog.write(dna_seq)
    flog.write("\n")
    bio_dna_seq = Seq(dna_seq)
    if  cds_strand  == "-" :
        bio_dna_seq = bio_dna_seq.reverse_complement()
    bio_trans_dna_seq = bio_dna_seq.translate()
    flog.write("Translated DNA sequence:\n")
    flog.write(str(bio_trans_dna_seq))
    flog.write("\n")
    trans_dna_seq = str(bio_trans_dna_seq)
    if trans_dna_seq != sequence :
        flog.write("\n\n********\nWarning: translated sequence and protein sequence are different.\n")
        flog.write("Translated sequence:\n")
        flog.write(str(trans_dna_seq))
        flog.write("\n")
        flog.write(str(len(str(trans_dna_seq))))
        flog.write("\n")
        flog.write("Original protein sequence:\n")
        flog.write(str(sequence))
        flog.write("\n")
        flog.write(str(len(str(sequence))))
        flog.write("\n")
        length_diff = len(str(sequence)) - len(str(trans_dna_seq))
        
        ratio = diff_seq(trans_dna_seq,sequence)
        flog.write("Match ratio  :"+str(ratio))
        if ratio < 0.95 or len(trans_dna_seq) != len(sequence):
            flog.write("\n\nProblem: translated sequence and protein sequence are too different\n")
            correct_protein  = []
            correct_dna  = []
            for idx in range(0, min(len(trans_dna_seq),len(sequence))) :
                if trans_dna_seq[idx] ==  sequence[idx] :
                    correct_protein.append(sequence[idx])
                    correct_dna.append(bio_dna_seq[idx*3])
                    correct_dna.append(bio_dna_seq[idx*3+1])
                    correct_dna.append(bio_dna_seq[idx*3+2])
                else :
                    break
            correct_protein = "".join(correct_protein)
            correct_dna = "".join(correct_dna)
            flog.write("Corr. Transl. dna seq. :\n")   
            flog.write(correct_protein)   
            flog.write("\n")  
            # check
            flog.write("Partial protein  sequence:\n")
            flog.write(correct_protein)
            flog.write("Partial translated dna  sequence:\n")
            flog.write(str(Seq(correct_dna).translate()))
            if correct_protein != Seq(correct_dna).translate():
                sys.exit("Partial protein is different from translated partial dna")
            return [ False, Seq(correct_dna) ]

        else :
            flog.write("\n\nCheck OK: translated sequence and protein sequence are 95percent simioar\n")
            return [ True, bio_dna_seq ]
    else :
        flog.write("\n\nCheck OK: Translated sequence and protein sequence are identical.\n\n")
        return [ True, bio_dna_seq ]
    

#-------------------------------------------------------------------------
# Fonction diff_seq
# get the difference between 2 sequences. ratio = 1 if sequences are identical
#-------------------------------------------------------------------------
def diff_seq(s1:str,s2:str):
    score = 0
    l1 = len(s1)
    l2 = len(s2)
    l = min(l1,l2)
    for i in range(0,l) :
        if s1[i] == s2[i] :
            score +=1
    ratio =  (2 * score / (l1 + l2))
    return ratio


def processCSVFile(fname:str):
    df = pd.read_csv(fname, sep=';', header=0)
    return df

def update(seqname, row, dico):
    dico.update({seqname: row}) 

# output file
f = open(args.output, "w")
# output file
ferr = open(args.output+".ERROR", "w")
# log file
flog = open(args.log, "w")
#f.write("SeqID;Contig;mrna;Status;Nb ZF hits in annotated protein;Pattern;Pattern num;Match num;Tandem num;ZF num;ZF name;Start in prot;End in prot;Length;uniformised ZF string;original SF string;Contig;mrna;dna sequence;dna sequence reading strand;dna sequence length\n")
# file of warning
fwarn = open(args.warnings, "w")

# read hmm SET prediction
print("Read HMM output...")
df_hmm = processCSVFile(args.input)
print(df_hmm)
dico_protein_hmm = {}
#df_hmm.apply(lambda row: update(row.SeqID, row, dico), axis=1)
df_hmm.apply(lambda row: update(row.SeqID,[row['Nb SET domains'],row['SET domain start'],row['SET domain end']], dico_protein_hmm), axis=1)


# read  PRDM9 prediction
print("Read prdm9 summary...")
df_summary = processCSVFile(args.summary)
print("Candidates prdm9:")
candidates = df_summary[(df_summary['Nb KRAB domains'] > 0) & (df_summary['Nb SET domains'] > 0)]
candidates = list(candidates.SeqID)
print(candidates)


# load protein sequence
print("Load protein sequence...")
dico_protein_fasta = SeqIO.index(args.protein, 'fasta')
print("Ok.")

# check  coherence  : les proteines du hmm  doivent avoir un fichier fasta
for seqid in dico_protein_hmm.keys():       
    check = dico_protein_fasta[seqid]


# check  coherence  : les proteines du summary doivent avoir un fichier fasta
for seqid in candidates:       
    check = dico_protein_fasta[seqid]


# initialise dictionnaries
dico_exons_pos = {}     # Dico ["nom Contig","nom mrna"] => liste [start exon, end exon, strand]
dico_cds_pos = {}		# Dico ["nom Contig","nom mrna"] => liste [start cds, end cds, strand]
dico_prot = {}  		# Dico "nom protein" => liste ["nom Contig","nom mrna"]

processExonsGff(args.gff)

# check  coherence
for seqid in dico_protein_hmm.keys():
    check=dico_prot[seqid] 



if len(candidates) > 0:
    # load dna sequence
    print("Load dna sequence...")
    dico_genome = SeqIO.index(args.dna, 'fasta')
    print("Ok.")

nb_seq = 0  # nb de séquences dans le fichier  HMM
nb_seq_processed = 0 # nb de séquences traduites 
nb_seq_processed_long_enough = 0 # nb de séquences traduites dont la traduction est assez longue pour  contenir le domaine SET
nb_sequences_mutiple_SET = 0
#for seqid in dico_protein_hmm.keys():
# SET_sequences_dna_dico = {}
SET_sequences_dna = []
SET_sequences_prot = []
# SET_sequences_dna_aln = []

for seqid in candidates:
    nb_seq +=1 
    print(seqid)
    protein_fasta = dico_protein_fasta[seqid]
    protein_hmm_info = dico_protein_hmm[seqid]
    sequence = str(protein_fasta.seq)
    flog.write("\n===============================\n")
    flog.write(seqid)
    flog.write("\n===============================\n")
    flog.write("\n")
    flog.write("Sequence:\n")
    flog.write(sequence)
    flog.write("\n")
    protein_length = len(sequence)
    flog.write("Protein length from fasta file is "+str(protein_length)+"\n")

    protein_gff = dico_prot[seqid]
    contig_mrna_dico  = {}
    # get the uniques couples (contig, mrna) associated to the protein
    for contig_mrna in protein_gff:
        if not (contig_mrna[0],contig_mrna[1]) in contig_mrna_dico:
            contig_mrna_dico[(contig_mrna[0],contig_mrna[1])] = "ok"
    unique_contig_mrna = list(contig_mrna_dico.keys())
    print("unique_contig_mrna")
    print(unique_contig_mrna)
    for contig_mrna in [ unique_contig_mrna[0] ] : # on n'explore pas tous les contig, que le 1er
        nb_seq_processed +=1
        _buf  = translate_protein(contig_mrna)
        flag_complete = _buf[0]
        dna_sequence = _buf[1]
        print(protein_hmm_info)
        nb_SET = protein_hmm_info[0]
        if nb_SET > 1 :
            print("\nUnable to deal with severel SET domains\n")
            nb_sequences_mutiple_SET += 1
            continue
        start = protein_hmm_info[1] - 1
        end = protein_hmm_info[2] - 1 
        if (end+1)*3 > len(dna_sequence):
            if flag_complete == False:
                print("Partial sequence is too short")
            else:
                print("Full sequence is too short")
                sys.exit("Full sequence is too short")
        else :
            SET_domain_protein = sequence[start:end+1]
            SET_domain_dna = dna_sequence[start*3:(end+1)*3]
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
                id=seqid,
                name=seqid,
                description="dna SET domain of "+seqid,
            )
            # SET_sequences_dna_dico[seqid]=(record_dna)
            SET_sequences_dna.append(record_dna)

            record_prot = SeqRecord(
                Seq(SET_domain_protein),
                id=seqid,
                name=seqid,
                description="dnaprotein SET domain of "+seqid,
            )
            SET_sequences_prot.append(record_prot)


print(SET_sequences_dna)       
print(SET_sequences_prot)       
if nb_seq_processed_long_enough >= 1 :
    SeqIO.write(SET_sequences_prot,args.output+".prot", "fasta")
    SeqIO.write(SET_sequences_dna,args.output, "fasta")






print("Ok.")
flog.write("Nb of sequences :                           "+str(nb_seq)+"\n")
flog.write("Nb of sequences with multiple SET domains : "+str(nb_sequences_mutiple_SET)+"\n")
flog.write("Nb of processed sequences :                 "+str(nb_seq_processed)+"\n")
flog.write("Nb of processed sequences long enough :     "+str(nb_seq_processed_long_enough)+"\n")


