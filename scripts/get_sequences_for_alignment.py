import argparse
import os
import sys
import pandas as pd
import re
import numpy as np
from Bio import SeqIO
parser = argparse.ArgumentParser()

parser.add_argument('-i', '--input', type=str, required=True, help='tabulat blast output firs hits')
parser.add_argument('-q', '--query', type=str, required=True, help='fasta file of queries')
parser.add_argument('-s', '--subject', type=str, required=True, help='fasta file of subjects')
parser.add_argument('-o', '--output', type=str, required=True, help='output')
args = parser.parse_args()

# load protein sequence

dico_query_fasta = SeqIO.index(args.query, 'fasta')
dico_subject_fasta = SeqIO.index(args.subject, 'fasta')

# output file
f = open(args.output, "w")

with open(args.input, 'r') as reader:
        print("Reading blast...")
        for line in reader:
            print(line)
            split_line = line.split('\t')
            query = split_line[0]
            query_sequence = dico_query_fasta[query]
            subject = split_line[1]
            subject_sequence = dico_subject_fasta[subject]
            print("query sequence:") 
            print(query_sequence)          
            print("subject sequence:") 
            print(subject_sequence)       
f.close()

