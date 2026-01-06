## snakemake for analysis the dna sequences of the SET domains 

# Import python modules
# ---------------------
import os
import json

# Function to load JSON files
# ---------------------------
def load_json(file_path):
    with open(file_path, "r") as file:
        return json.load(file)

# Assign environment variables
# ----------------------------
globals().update(load_json("../environment_path.json"))


# Configuration
# -------------
configfile: "analyse.json"
configfile: "assemblies.json"

# List of assemblies
# ------------------
ACCESSNB = config["assembly_list"]




# Name of the resources directory. 
# --------------------------------
PROTEIN_RESOURCES_DIR_NAME  = config["protein_resources_dir_name"]

# Name of the GENEWISE results directory. 
# --------------------------------
GENEWISE_RESULTS_DIR_NAME  = config["genewise_results_dir_name"]

storagetype  = config["storagetype"]






# Rules
# -----

# -----------------------------------------------
# all : inputs define the to be files generated .
# -----------------------------------------------
rule all:
    input:
        SET_dna_fasta = expand("SET_dna_fasta/{accession}/SET_dna.fasta",accession=ACCESSNB),
        SET_dna_fasta_genewise = expand("SET_dna_fasta/{accession}/SET_dna_genewise.fasta",accession=ACCESSNB),
        blast_input = "blastdb/complete_prdm9.fasta",
        blast_db="blastdb/blast_db",
        SET_blastout =  expand("SET_blastout/{accession}/SET_dna.blastout",accession=ACCESSNB),
        SET_blastout_genewise =  expand("SET_blastout/{accession}/SET_dna_genewise.blastout",accession=ACCESSNB),
        blast_first_hits=expand("SET_blastout/{accession}/SET_dna_first_hit.blastout",accession=ACCESSNB),
        blast_first_hits_genewise=expand("SET_blastout/{accession}/SET_dna_genewise_first_hit.blastout",accession=ACCESSNB),
        sequences=expand("SET_blastout/{accession}/queries.lst",accession=ACCESSNB),
        sequences_genewise=expand("SET_blastout/{accession}/queries_genewise.lst",accession=ACCESSNB)
# --------------------------------------
# get_genome_seq_fasta
# get the fasta sequence of the assembly
# --------------------------------------
rule get_genome_seq_fasta:
    input:
        # path to the fasta file
        fasta = pathGTDriftData+ "genome_assembly/{accession}/genome_seq/genomic.fna.path"
    output:
        # fasta file
        fasta = temp(pathGTDriftData+ "genome_assembly/{accession}/genome_seq/genomic.fna")
    shell:
        """
        export  genomic=`cat {input.fasta}`
        echo "Genome sequence fasta file : $genomic"
        if [ {storagetype} == irods ];
            then
            echo "iget  /lbbeZone/home/penel/gtdrift/genome_seq/$genomic"
            ls {pathGTDriftData}"genome_assembly/{wildcards.accession}/genome_seq/"
            iget -f /lbbeZone/home/penel/gtdrift/genome_seq/$genomic {output.fasta}
        else
            echo "symbolic link  {pathGTDriftData}genome_assembly/{wildcards.accession}/genome_seq/$genomic to  {output.fasta}"
            ln -s {pathGTDriftData}genome_assembly/{wildcards.accession}/genome_seq/$genomic {output.fasta}
        fi
        """

# -------------------------------------------------------
# get_SET_dna
# analyse of the dna sequences of the SET domain
# -------------------------------------------------------
rule get_SET_dna:
    """
    get the dna sequence of the SET domains.
    """
    input:   
        # SET domains predicted by HMM
        hmm_set_prediction = pathGTDriftData
            + "genome_assembly/{accession}/analyses/" + PROTEIN_RESOURCES_DIR_NAME
            + "summary_hmmsearch_{accession}_SET.csv",  
        # prdm9 protein candidates  
        summary = pathGTDriftData
        + "genome_assembly/{accession}/analyses/"+PROTEIN_RESOURCES_DIR_NAME + "whole_summary.csv",
        # fasta of all the proteins
        fasta_protein = pathGTDriftData + "genome_assembly/{accession}/annotation/protein.faa",
        # gff file of the assembly
        gff = pathGTDriftData + "genome_assembly/{accession}/annotation/genomic.gff",
        # fasta of the dna sequences of the assembly
        fasta_dna = pathGTDriftData+ "genome_assembly/{accession}/genome_seq/genomic.fna"
    output:
        cds_dna_fasta = "SET_dna_fasta/{accession}/SET_dna.fasta",    
        log = "SET_dna_fasta/{accession}/log",
        warn = "SET_dna_fasta/{accession}/warnings"
    shell:
        """
        python3 ../scripts/get_SET_dna_fasta.py  -i {input.hmm_set_prediction} -s {input.summary} -p {input.fasta_protein} -g {input.gff}  -d {input.fasta_dna} -o {output.cds_dna_fasta} -l {output.log} -w {output.warn}
        """


# -------------------------------------------------------
# get_SET_dna_genewise
# analyse of the dna sequences predicted by genewise of the SET domain
# -------------------------------------------------------
rule get_SET_dna_genewise:
    """
    get the dna sequence of the SET domains predicted by genewise.
    """
    input:   
        # SET domains predicted by HMM
        hmm_set_prediction = pathGTDriftData
            + "genome_assembly/{accession}/analyses/" + GENEWISE_RESULTS_DIR_NAME
            + "summary_hmmsearch_{accession}_SET.csv",  
        # prdm9 protein candidates  
        summary = pathGTDriftData
        + "genome_assembly/{accession}/analyses/"+GENEWISE_RESULTS_DIR_NAME + "whole_summary_genewise.csv",            
        # Genewise output
        genewise = "/beegfs/banque/peneldb/gtdrift_template/pipeline/scripts/analyses/genewise_analysis/results/{accession}/Step3_genewise/gw.concat",
    output:
        SET_dna_fasta_genewise = "SET_dna_fasta/{accession}/SET_dna_genewise.fasta",
        cds_dna_fasta_genewise = "SET_dna_fasta/{accession}/cds_genewise.fasta",
        res =  "SET_dna_fasta/{accession}/SET_dna_genewise.txt",
        log = "SET_dna_fasta/{accession}/genewise_log",
    shell:
        """
        python3 ../scripts/genewise_parser_SET.py -s {input.summary}  -p {input.hmm_set_prediction} -i {input.genewise} -a {wildcards.accession}  -o {output.res} -c {output.cds_dna_fasta_genewise}  -f {output.SET_dna_fasta_genewise}  -l {output.log} 
        """


# -------------------------------------------------------
# get_complete_dna
# get dna sequence of complete prdm9
# -------------------------------------------------------
rule get_complete_dna:
    """
    get dna sequence of complete prdm9
    """
    input:   
        # prdm9 protein candidates  
        summary = pathGTDriftData
        + "genome_assembly/{accession}/analyses/"+PROTEIN_RESOURCES_DIR_NAME + "whole_summary.csv",
        # fasta of all the proteins
        fasta_protein = pathGTDriftData + "genome_assembly/{accession}/annotation/protein.faa",
        # gff file of the assembly
        gff = pathGTDriftData + "genome_assembly/{accession}/annotation/genomic.gff",
        # fasta of the dna sequences of the assembly
        fasta_dna = pathGTDriftData+ "genome_assembly/{accession}/genome_seq/genomic.fna"
    output:
        cds_dna_fasta = "complete_dna/{accession}/cds_dna.fasta",    
        log = "complete_dna//{accession}/log",
        warn = "complete_dna//{accession}/warnings"
    shell:
        """
        python3 ../scripts/extract_complete_prdm9.py  -s {input.summary} -p {input.fasta_protein} -g {input.gff}  -d {input.fasta_dna} -o {output.cds_dna_fasta} -l {output.log} -w {output.warn}
        """


# -------------------------------------------------------
# get_complete_dna_genewise
# get dna sequence of complete prdm9
# -------------------------------------------------------
rule get_complete_dna_genewose:
    """
    get dna sequence of complete prdm9 predicted my genewise
    """
    input:
        # Genewise output
        # ----------------
        genewise = "/beegfs/banque/peneldb/gtdrift_template/pipeline/scripts/analyses/genewise_analysis/results/{accession}/Step3_genewise/gw.concat",   
        # prdm9 protein candidates  
        summary = pathGTDriftData
        + "genome_assembly/{accession}/analyses/"+GENEWISE_RESULTS_DIR_NAME + "whole_summary_genewise.csv",
        # fasta of all the proteins
        fasta_protein = pathGTDriftData + "genome_assembly/{accession}/annotation/protein.faa",
        # gff file of the assembly
        gff = pathGTDriftData + "genome_assembly/{accession}/annotation/genomic.gff",
        # fasta of the dna sequences of the assembly
        fasta_dna = pathGTDriftData+ "genome_assembly/{accession}/genome_seq/genomic.fna",
        parsed = "../../syntenie_prdm9/mamalian_proteins/analyse_gff/analyse.{accession}.csv"
    output:
        cds_dna_fasta = "complete_dna_genewise/{accession}/cds_dna.fasta",    
        log = "complete_dna_genewise/{accession}/log"
    shell:
        """
        python3 ../scripts/genewise_extract_complete_prdm9.py    -a {wildcards.accession} -p  {input.parsed} -s {input.summary} -i {input.genewise} -f {output.cds_dna_fasta}  -l  {output.log} 
        """


# -------------------------------------------------------
# concat_complete_prdm9
# concatenate complete prdm9 candidates
# -------------------------------------------------------
rule concat_complete_prdm9:
    """
    concatenate complete prdm9 candidates
    """
    input: 
        complete_prdm9_dna_fasta = expand("complete_dna/{accession}/cds_dna.fasta",accession=ACCESSNB),
        complete_prdm9_genewise_dna_fasta = expand("complete_dna_genewise/{accession}/cds_dna.fasta",accession=ACCESSNB)
    output:
        "blastdb/complete_prdm9.fasta"
    shell:
        """
        cat {input.complete_prdm9_dna_fasta} {input.complete_prdm9_genewise_dna_fasta} > {output}
        """
# -------------------------------------------------------
# build_blast_db
# build the database of complete prdm9 candidates
# -------------------------------------------------------
rule build_blast_db:
    """
    build the database of complete prdm9 candidates
    """
    input: 
        concat = "blastdb/complete_prdm9.fasta"
    output:
        blast_db=directory("blastdb/blast_db")
    shell:
        """
        makeblastdb  -in {input.concat} -out {output.blast_db}/concatenated_prdm9 -dbtype nucl -title concatenated_prdm9
        """ 

# -------------------------------------------------------
# blast_compare
# run a blast of all SET domains from annotated  against complete prdm9 candidates
# -------------------------------------------------------
rule blast_compare:
    """
    Compare SET domains from annotated vs complete prdm9 candidates
    """    
    input:
        blast_db="blastdb/blast_db",
        SET_sequences="SET_dna_fasta/{accession}/SET_dna.fasta"
    output:
        blast_out="SET_blastout/{accession}/SET_dna.blastout"
    shell:
        """
        blastn   -query {input.SET_sequences} -db {input.blast_db}/concatenated_prdm9 -out {output.blast_out} -evalue 1e-3  -outfmt 6 -num_threads 10
        """


# -------------------------------------------------------
# blast_compare_genewise
# run a blast of all SET domains from genewise  against complete prdm9 candidates
# -------------------------------------------------------
rule blast_compare_genewise:
    """
    Compare SET domains  from genewise vs complete prdm9 candidates
    """    
    input:
        blast_db="blastdb/blast_db",
        SET_sequences="SET_dna_fasta/{accession}/SET_dna_genewise.fasta"
    output:
        blast_out="SET_blastout/{accession}/SET_dna_genewise.blastout"
    shell:
        """
        blastn   -query {input.SET_sequences} -db {input.blast_db}/concatenated_prdm9 -out {output.blast_out} -evalue 1e-3  -outfmt 6 -num_threads 10
        """


# -------------------------------------------------------
# blast_first_hits
# keep first hits of blast results
# -------------------------------------------------------
rule blast_first_hit:    
    """
    Keep first hits of blast results from annotated sequences
    """    
    input:
        blast_out="SET_blastout/{accession}/SET_dna.blastout"
    output:
        blast_first_hits="SET_blastout/{accession}/SET_dna_first_hit.blastout"
    shell:
        """
        python3 ../scripts/keep_first_hit.py -i {input.blast_out} -o {output} 
        """

# -------------------------------------------------------
# blast_first_hits_genewise
# keep first hits of blast results from genewise
# -------------------------------------------------------
rule blast_first_hit_genewise:    
    """
    Keep first hits of blast results from genewise
    """    
    input:
        blast_out="SET_blastout/{accession}/SET_dna_genewise.blastout"
    output:
        blast_first_hits="SET_blastout/{accession}/SET_dna_genewise_first_hit.blastout"
    shell:
        """
        python3 ../scripts/keep_first_hit.py -i {input.blast_out} -o {output} 
        """

# -------------------------------------------------------
# get_sequence_for_alignement
# -------------------------------------------------------
rule get_sequence_for_alignement:
    """
    Get sequence for alignement
    """    
    input:
        blast_first_hits="SET_blastout/{accession}/SET_dna_first_hit.blastout",
        query_fasta="SET_dna_fasta/{accession}/SET_dna.fasta",
        subject_fasta="blastdb/complete_prdm9.fasta"
    output:
        sequences="SET_blastout/{accession}/queries.lst"
    shell:
        """
        python3 ../scripts/get_sequences_for_alignment.py  -d "SET_blastout/{wildcards.accession}" -i {input.blast_first_hits} -q {input.query_fasta} -s  {input.subject_fasta} -o {output} 
        """

# -------------------------------------------------------
# get_sequence_for_alignement_genewise
# -------------------------------------------------------
rule get_sequence_for_alignement_genewise:
    """
    Get sequence for alignement_genewise
    """    
    input:
        blast_first_hits="SET_blastout/{accession}/SET_dna_genewise_first_hit.blastout",
        query_fasta="SET_dna_fasta/{accession}/SET_dna_genewise.fasta",
        subject_fasta="blastdb/complete_prdm9.fasta"
    output:
        sequences="SET_blastout/{accession}/queries_genewise.lst"
    shell:
        """
        python3 ../scripts/get_sequences_for_alignment.py  -d "SET_blastout/{wildcards.accession}" -i {input.blast_first_hits} -q {input.query_fasta} -s  {input.subject_fasta} -o {output} 
        """

# -------------------------------------------------------
# blast_first_hits
# concatenate the 2 blast output
# -------------------------------------------------------
#rule blast_concat:    
#    """
#    Concatenate the 2 blast output
#    """    
#    input:
#        blast_out_genewise="SET_blastout/{accession}/SET_dna_genewise.blastout",
#        blast_out="SET_blastout/{accession}/SET_dna.blastout""
#    output:
#        blast_first_hits="SET_blastout/{accession}/SET_dna_all.blastout"
#    shell:
#        """
#        cat {input.blast_out} {input.blast_out_genewise} > {output}
#        """