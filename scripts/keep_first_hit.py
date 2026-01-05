import argparse
import os
import sys
import pandas as pd
import re
import numpy as np
parser = argparse.ArgumentParser()

parser.add_argument('-i', '--input', type=str, required=True, help='tabulat blast output')
parser.add_argument('-o', '--output', type=str, required=True, help='first hit for each query')
args = parser.parse_args()

# output file
f = open(args.output, "w")

with open(args.input, 'r') as reader:
        queries = []
        print("Reading blast...")
        for line in reader:
            split_line = line.split('\t')
            print(split_line)
            query = split_line[0]
            if query in queries:
                continue
            else:
                print("First hit")
                f.write(line)
                queries.append(query)
f.close()

