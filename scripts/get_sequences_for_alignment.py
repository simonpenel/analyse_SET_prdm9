import argparse
import os
import sys
import pandas as pd
import re
import numpy as np
from Bio.Seq import Seq
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
import subprocess

parser = argparse.ArgumentParser()

parser.add_argument('-d', '--dir', type=str, required=True, help='output dir')
parser.add_argument('-i', '--input', type=str, required=True, help='tabulat blast output firs hits')
parser.add_argument('-q', '--query', type=str, required=True, help='fasta file of queries')
parser.add_argument('-s', '--subject', type=str, required=True, help='fasta file of subjects')
parser.add_argument('-o', '--output', type=str, required=True, help='output')
args = parser.parse_args()

def distance_pos_3(s1:str,s2:str):
    distance = 0
    l = len(s1)
    if l != len(s2):
        print(str(len(s1)))
        print(str(len(s2)))
        sys.exit("Error in distance_pos_3: sequences have different length .")
    for i in range(0,l-2,3) :
        if s1[i+2] != "-" and s2[i+2] != "-" :
            if s1[i+2] != s2[i+2] :
                distance +=1
    return distance


# load protein sequence

dico_query_fasta = SeqIO.index(args.query, 'fasta')
dico_subject_fasta = SeqIO.index(args.subject, 'fasta')

# output file
f = open(args.output, "w")

with open(args.input, 'r') as reader:
        print("Reading blast...")
        for line in reader:
            split_line = line.split('\t')
            query = split_line[0]
            subject = split_line[1]
            if query == subject :
                f.write(query+"\t"+subject+"\t0\n")
                continue    
            query_sequence = dico_query_fasta[query]
            subject_sequence = dico_subject_fasta[subject]
            SeqIO.write([query_sequence,subject_sequence],args.dir+"/"+query+".fasta", "fasta")
            subprocess.run(["seaview","-o", args.dir+"/"+query+".aln","-align_at_protein_level","-align",args.dir+"/"+query+".fasta"])
            subprocess.run(["seaview","-o", args.dir+"/"+query+".nucl.aln","-align",args.dir+"/"+query+".fasta"])
            #subprocess.run(["clustalo","--force","-i",args.dir+"/"+query+".fasta","-o",args.dir+"/"+query+".aln"])
            print("process alignment "+args.dir+"/"+query+".aln")
            alignment = SeqIO.index(args.dir+"/"+query+".aln", 'fasta')
            print("ok")
            query_sequence = alignment[query]
            subject_sequence = alignment[subject]
            distance = distance_pos_3(query_sequence.seq,subject_sequence.seq)

            f.write(query+"\t"+subject+"\t"+str(distance)+"\n") 
     
f.close()

