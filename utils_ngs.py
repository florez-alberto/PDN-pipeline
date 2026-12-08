import os
import re
import gzip
import logging
from collections import Counter
from itertools import compress
import csv
import pandas as pd
import numpy as np

logger = logging.getLogger("annex1")


def _log(msg):
    if logger.handlers:
        logger.info(msg)
    else:
        print(msg)


def _open_text(path):
    # transparently read plain or gzip-compressed text files
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def trim(filename,output_path,left_limit=10,right_limit=120, min_length=80):
    f=_open_text(filename)
    x=f.readline()
    file= open(output_path, 'w+') 
    while x!='': 
        file.write(x)
        x=f.readline() #2 line
        if len(x)>min_length:
            file.write(x[left_limit:right_limit]+'\n' )
        else:
            file.write(x)
        x=f.readline() 
        file.write('+\n')
        x=f.readline() #4 line the phred score
        if len(x)>min_length:
            file.write(x[left_limit:right_limit]+'\n' )
        else:
            file.write(x)
        x=f.readline() #return to first line
    file.close()

def filterer(input_file, output_file, min_phred_score=66):
    sequences=[]
    accepted_sequences=[]
    f=open(input_file,'r')
    x='nice header \n'
    while x!='':
        x=f.readline() #1 name
        x=f.readline() #2 line the sequence data
        sequences.append(x[:-1])
        x=f.readline() #3 line
        x=f.readline() #4 line the phred score
        splitted_string=list(x)[:-1]
        phred_score_converted= [ord(i) for i in splitted_string]
        accepted=True
        for i in phred_score_converted:
            if i<min_phred_score:
                accepted=False
        accepted_sequences.append(accepted)
    output= list(compress(sequences, accepted_sequences))
    print_msg = "the total number of sequences is: " + str(len(sequences))
    _log(print_msg)
    _log("the number of unique raw sequences is: " + str(len(set(sequences))))
    _log("the filtered sequence number is: " + str(len(output)))
    file= open(output_file, 'w+')
    with file as filehandle:
        for listitem in output:
            filehandle.write('%s\n' % listitem)

def filterer_tolerant2(input_file, output_file, tolerance=1, min_phred_score=66,min_tolerance_phred_score=65):
    sequences = []
    accepted_sequences = []
    f = _open_text(input_file)
    x='nice header \n'
    while x!='':
        x=f.readline()
        if x=='':
            break
        if "@" in x[0]:
            line = f.readline()
            sequence = line[:-1]
            line = f.readline()
            if line != "+\n":
                continue
            line = f.readline()
            phred_scores = line[:-1]
            phred_score_converted = [ord(i) for i in phred_scores]
            sequences.append(sequence)
            tolerance_counter = 0
            min_thereshold_not_passed = True
            for i in phred_score_converted:
                if i < min_phred_score:
                    tolerance_counter = tolerance_counter + 1
                if i < min_tolerance_phred_score:
                    min_thereshold_not_passed = False
            if tolerance_counter < tolerance and min_thereshold_not_passed:
                accepted_sequences.append(sequence)
    _log("The total number of sequences is: " + str(len(sequences)))
    _log("the number of unique raw sequences is: " + str(len(set(sequences))))
    _log("The filtered sequence number is: " + str(len(accepted_sequences)))
    _log("the number of unique accepted raw sequences is: " + str(len(set(accepted_sequences))))
    file= open(output_file, 'w+')
    with file as filehandle:
        for listitem in accepted_sequences:
            filehandle.write('%s\n' % listitem)
    file.close()
    sequence_counts = Counter(sequences)
    with open(output_file[:-6]+"totalunique.csv", 'w+', newline='') as csvfile:
        csv_writer = csv.writer(csvfile)
        csv_writer.writerow(['Sequence', 'Count'])
        for sequence, count in sequence_counts.items():
            csv_writer.writerow([sequence, count])
    return {
        "raw_total": len(sequences),
        "raw_unique": len(set(sequences)),
        "filtered_total": len(accepted_sequences),
        "filtered_unique": len(set(accepted_sequences)),
    }

DEFAULT_MOCK_DOWNSTREAM = "GAACGTACGTACGTACGTACGTACGTACGTACGTACGTACG"

# Synthetic test clones (45 nt inserts + weights) used when templates are passed
# to generate_mock_fastq; includes synonymous codon variants (to exercise
# phenoGeno) and amber TAG codons (to exercise TAG filtering).
SYNTHETIC_LIBRARY_A = [
    ("GCTACCGACTGGTTCCTGAAGCTGGTTCAGGCTATGGGTACCTCC", 0.22),
    ("GCGACGGATTGGTTTCTCAAACTGGTGCAGGCCATGGGCACGAGT", 0.08),
    ("GCCACTGATTGGTTCCTCAAGCTTGTTCAAGCTATGGGAACTTCT", 0.05),
    ("GTTTCCAACCCGTGGCTGCTGTTCCTGAAACTGCCGGCTCAGTCC", 0.20),
    ("GTGAGTAATCCTTGGTTGCTCTTTCTCAAGTTGCCTGCCCAGAGC", 0.06),
    ("ATGGACTACGCCTGGCTGCTGTACCTGAAACAGCCGGAAACCTCC", 0.14),
    ("ATCGACTACAACCCGTACCTGTTCCTGACCCTGCCGGCTCAGCAG", 0.10),
    ("TGGGACTACAACCAGTGGCTGTTCCTGATGCTGCCGGTTTCCGGT", 0.08),
    ("CTGGACTACCAGTAGCTGTTCCTGAAACTGCCGGCTTCCCAGACC", 0.04),
    ("GTTGACTACTAGCCGTTCCTGCTGAAACTGCCGGCTTCCACCGGT", 0.03),
]

SYNTHETIC_LIBRARY_B = [
    ("GCTACCGACTGGTTCCTGAAGCTGGTTCAGGCTATGGGTACCTCC", 0.30),
    ("GCGACGGATTGGTTTCTCAAACTGGTGCAGGCCATGGGCACGAGT", 0.10),
    ("GCCACTGATTGGTTCCTCAAGCTTGTTCAAGCTATGGGAACTTCT", 0.07),
    ("GTTTCCAACCCGTGGCTGCTGTTCCTGAAACTGCCGGCTCAGTCC", 0.12),
    ("GTGAGTAATCCTTGGTTGCTCTTTCTCAAGTTGCCTGCCCAGAGC", 0.04),
    ("ATGGACTACGCCTGGCTGCTGTACCTGAAACAGCCGGAAACCTCC", 0.18),
    ("ATCGACTACAACCCGTACCTGTTCCTGACCCTGCCGGCTCAGCAG", 0.06),
    ("TGGGACTACAACCAGTGGCTGTTCCTGATGCTGCCGGTTTCCGGT", 0.05),
    ("CTGGACTACCAGTAGCTGTTCCTGAAACTGCCGGCTTCCCAGACC", 0.05),
    ("GTTGACTACTAGCCGTTCCTGCTGAAACTGCCGGCTTCCACCGGT", 0.03),
]


def generate_mock_fastq(output_path, template_sequence="GCCGGCCATGGCGATGGCTGACTACGCTGACCTAGCTAGCTAGGCATCGATCGATCGATCGAACGTACGTACGTACGTACGTACGTACGTACGTACGTACG", number_of_sequences=100, upstream_sequence="GCCGGCCATGGCG", left_margin=15, total_length=125, decay_model="exponential", decay_rate=0.0008, min_val=35, max_val=40, score_type="phred", noise_level=0.0, score_noise=0.0, templates=None, **kwargs):
    # generates a synthetic fastq file with the mock-fastq-generator package
    # (pip install mock-fastq-generator).
    #   templates: optional list of (45nt_insert, weight) pairs to build a
    #     multi-clone synthetic library; when None, uses template_sequence.
    #   noise_level: per-base mutation rate of the sequence — keep it at 0.0
    #     (or very small) so the primer survives and clean_sequences() can
    #     extract the insert.
    #   score_noise: std-dev of extra additive Gaussian noise applied to the
    #     phred quality scores (in phred units).
    import random
    from mock_fastq_generator import assemble_sequences
    from mock_fastq_generator.io import write_fastq
    parent_dir = os.path.dirname(os.path.abspath(output_path))
    if parent_dir:
        os.makedirs(parent_dir, exist_ok=True)

    if templates is not None:
        total_weight = sum(w for _, w in templates)
        counts = [max(1, int(round(number_of_sequences * (w / total_weight)))) for _, w in templates]
        counts[0] += number_of_sequences - sum(counts)
        records = []
        for (insert_seq, _), n_reads in zip(templates, counts):
            if n_reads <= 0:
                continue
            full_template = upstream_sequence + insert_seq + DEFAULT_MOCK_DOWNSTREAM
            records.extend(
                assemble_sequences(
                    template_sequence=full_template,
                    upstream_sequence=upstream_sequence,
                    left_margin=left_margin,
                    total_length=total_length,
                    number_of_sequences=n_reads,
                    decay_model=decay_model,
                    decay_rate=decay_rate,
                    min_val=min_val,
                    max_val=max_val,
                    score_type=score_type,
                    noise_level=noise_level,
                    **kwargs,
                )
            )
        random.shuffle(records)
    else:
        records = assemble_sequences(
            template_sequence=template_sequence,
            upstream_sequence=upstream_sequence,
            left_margin=left_margin,
            total_length=total_length,
            number_of_sequences=number_of_sequences,
            decay_model=decay_model,
            decay_rate=decay_rate,
            min_val=min_val,
            max_val=max_val,
            score_type=score_type,
            noise_level=noise_level,
            **kwargs
        )
    if score_noise > 0:
        import numpy as np
        offset = 33 if score_type.lower() == "phred" else 0
        lo, hi = min_val + offset, max_val + offset
        for record in records:
            q = np.array([ord(c) for c in record[3]], dtype=float)
            q = np.round(q + np.random.normal(0, score_noise, len(q)))
            record[3] = "".join(chr(int(v)) for v in np.clip(q, lo, hi))
    write_fastq(output_path, records, compress=str(output_path).endswith(".gz"))
    return output_path


def read_fastq_file(path):
    NGS_sequences=[]
    # open file and read the content in a list
    with _open_text(path) as filehandle:
        for line in filehandle:
            # remove linebreak which is the last character of the string
            currentPlace = line[:-1]
            # add item to the list
            NGS_sequences.append(currentPlace)
    return NGS_sequences

def find_primer_sequence(sequence, primer_sequence, target_DNA_length):
    if re.search(primer_sequence,sequence):
        replaced_sequence= re.sub('.*'+primer_sequence, '', sequence)
        final_element=replaced_sequence[0:target_DNA_length]
        if len(final_element)==target_DNA_length:
            return(final_element)
        else:
            return(False)
    else:
        return(False) 

def clean_sequences(NGS_sequences, primer_sequence='GCCGGCCATGGCG', target_DNA_length=45):
    NGS_clean_seqs=[]
    for n in NGS_sequences:
        new_value= find_primer_sequence(n,primer_sequence,target_DNA_length)
        if new_value:
            NGS_clean_seqs.append(new_value)

    return(NGS_clean_seqs)

def translate_dna(sequence):
    codontable = {
    'ATA':'I', 'ATC':'I', 'ATT':'I', 'ATG':'M',
    'ACA':'T', 'ACC':'T', 'ACG':'T', 'ACT':'T',
    'AAC':'N', 'AAT':'N', 'AAA':'K', 'AAG':'K',
    'AGC':'S', 'AGT':'S', 'AGA':'R', 'AGG':'R',
    'CTA':'L', 'CTC':'L', 'CTG':'L', 'CTT':'L',
    'CCA':'P', 'CCC':'P', 'CCG':'P', 'CCT':'P',
    'CAC':'H', 'CAT':'H', 'CAA':'Q', 'CAG':'Q',
    'CGA':'R', 'CGC':'R', 'CGG':'R', 'CGT':'R',
    'GTA':'V', 'GTC':'V', 'GTG':'V', 'GTT':'V',
    'GCA':'A', 'GCC':'A', 'GCG':'A', 'GCT':'A',
    'GAC':'D', 'GAT':'D', 'GAA':'E', 'GAG':'E',
    'GGA':'G', 'GGC':'G', 'GGG':'G', 'GGT':'G',
    'TCA':'S', 'TCC':'S', 'TCG':'S', 'TCT':'S',
    'TTC':'F', 'TTT':'F', 'TTA':'L', 'TTG':'L',
    'TAC':'Y', 'TAT':'Y', 'TAA':'_', 'TAG':'Q', #here TAG for Q instead of _ because of supE gene
    'TGC':'C', 'TGT':'C', 'TGA':'*', 'TGG':'W',
    }
    codon = [sequence[i:i+3] for i in range(0, len(sequence), 3)]
    kv = [codontable[k] for k in codon if k in codontable]
    return ''.join(kv)

def translate_dna_TAG(sequence):
    codontable = {
    'ATA':'I', 'ATC':'I', 'ATT':'I', 'ATG':'M',
    'ACA':'T', 'ACC':'T', 'ACG':'T', 'ACT':'T',
    'AAC':'N', 'AAT':'N', 'AAA':'K', 'AAG':'K',
    'AGC':'S', 'AGT':'S', 'AGA':'R', 'AGG':'R',
    'CTA':'L', 'CTC':'L', 'CTG':'L', 'CTT':'L',
    'CCA':'P', 'CCC':'P', 'CCG':'P', 'CCT':'P',
    'CAC':'H', 'CAT':'H', 'CAA':'Q', 'CAG':'Q',
    'CGA':'R', 'CGC':'R', 'CGG':'R', 'CGT':'R',
    'GTA':'V', 'GTC':'V', 'GTG':'V', 'GTT':'V',
    'GCA':'A', 'GCC':'A', 'GCG':'A', 'GCT':'A',
    'GAC':'D', 'GAT':'D', 'GAA':'E', 'GAG':'E',
    'GGA':'G', 'GGC':'G', 'GGG':'G', 'GGT':'G',
    'TCA':'S', 'TCC':'S', 'TCG':'S', 'TCT':'S',
    'TTC':'F', 'TTT':'F', 'TTA':'L', 'TTG':'L',
    'TAC':'Y', 'TAT':'Y', 'TAA':'_', 'TAG':'_', #here TAG for Q instead of _ because of supE gene
    'TGC':'C', 'TGT':'C', 'TGA':'_', 'TGG':'W',
    }
    codon = [sequence[i:i+3] for i in range(0, len(sequence), 3)]
    kv = [codontable[k] for k in codon if k in codontable]
    return ''.join(kv)

def identify_amber_codon(sequence):
    codon = [sequence[i:i+3] for i in range(0, len(sequence), 3)]
    if 'TAG' in codon:
        return(True)
    else:
        return(False)

#first iteration prepare the files for the database
def find_unique_count_of_DNA_sequences(NGS_clean_seqs):
    return dict(Counter(NGS_clean_seqs))

#first iteration prepare the files for the database
def find_unique_count_of_DNA_sequences_with_no_TAG(NGS_clean_seqs):
    return dict(Counter(sequence for sequence in NGS_clean_seqs if not identify_amber_codon(sequence)))


def find_unique_count_of_protein_sequences(NGS_clean_seqs):
    return dict(Counter(translate_dna(sequence) for sequence in NGS_clean_seqs))


def find_unique_count_of_protein_sequences_TAG(NGS_clean_seqs):
    return dict(Counter(translate_dna_TAG(sequence) for sequence in NGS_clean_seqs if not identify_amber_codon(sequence)))


def export_unique_count_of_DNA_sequences(NGS_clean_sequences, output_file):
    sequence_counts = Counter(NGS_clean_sequences)
    with open(output_file, 'w+', newline='') as csvfile:
        csv_writer = csv.writer(csvfile)
        csv_writer.writerow(['Sequence', 'Count']) 
        for sequence, count in sequence_counts.items():
            csv_writer.writerow([sequence, count])

def export_unique_count_of_protein_sequences(NGS_clean_seqs, output_file):
    NGS_unique_count_of_sequences=find_unique_count_of_protein_sequences(NGS_clean_seqs)
    with open(output_file, 'w+', newline='') as csvfile:
        csv_writer = csv.writer(csvfile)
        csv_writer.writerow(['Sequence', 'Count']) 
        for sequence, count in NGS_unique_count_of_sequences.items():
            csv_writer.writerow([sequence, count])

def export_unique_count_of_no_TAG_protein_sequences(NGS_clean_seqs, output_file):
    NGS_unique_count_of_sequences=find_unique_count_of_protein_sequences_TAG(NGS_clean_seqs)
    with open(output_file, 'w+', newline='') as csvfile:
        csv_writer = csv.writer(csvfile)
        csv_writer.writerow(['Sequence', 'Count']) 
        for sequence, count in NGS_unique_count_of_sequences.items():
            csv_writer.writerow([sequence, count])

#second iteration, find the phenotype and genotype, MSA alignment
def translate_NGS_clean_seqs_for_phenoGeno (NGS_clean_seqs):
    NGS_translated=[''.join([sequence,translate_dna(sequence)]) for sequence in NGS_clean_seqs]
    return(NGS_translated)

def translate_NGS_clean_seqs_TAG_for_phenoGeno (NGS_clean_seqs):
    NGS_translated=[''.join([sequence,translate_dna_TAG(sequence)]) for sequence in NGS_clean_seqs]
    return(NGS_translated)

def filter_sequences_for_phenoGeno(NGS_translated, target_DNA_length=45, min_count=5):
    #require target_DNA_sequence to be a multiple of 3
    if target_DNA_length % 3 != 0:
        raise ValueError("target_DNA_length must be a multiple of 3")
    intermediate= Counter(NGS_translated)
    filtered= [[''.join(key)[target_DNA_length:],''.join(key)[:-int(target_DNA_length/3)],value] for key,value in intermediate.items() if value>min_count]
    return(filtered)

def sort_unique_count_and_make_pehoGeno(filtered):
    NGS_unique_count_of_sequences = {}
    NGS_pheno_to_geno = {}
    for item in filtered: 
            if NGS_unique_count_of_sequences.get(item[0]) == None:
                    NGS_pheno_to_geno[item[0]] = [ [item[1], item[2]] ]
                    NGS_unique_count_of_sequences[item[0]] = item[2]
            else:
                    NGS_pheno_to_geno[item[0]].append([item[1], item[2]])
                    previous_count=NGS_unique_count_of_sequences[item[0]]
                    NGS_unique_count_of_sequences[item[0]]=previous_count+item[2]
    return(NGS_unique_count_of_sequences, NGS_pheno_to_geno)

def export_phenoGeno(NGS_pheno_to_geno, filename):
    with open(filename, 'w+') as f:
        for key,element in NGS_pheno_to_geno.items():
            f.write(key+ "\n" )
            for item in element:
                f.write(str(item)+"\n")
            f.write("\n" )
        f.close()

# Function to count unique triplets in a DNA sequence
# def count_triplets(sequence):
def find_probability_of_sequence(sequence, file):
    aminoacids= ["*","A", "C", "D", "E", "F", "G", "H", "I", "K", "L", "M", "N", "P", "Q", "R", "S", "T", "V", "W", "Y"]
    prob_NNS = [1, 2, 1, 1, 1, 1, 2, 1, 1, 1, 3, 1, 1, 2, 1, 3, 3, 2, 2, 1, 1]
    prob_DKS = [0, 0, 1, 0, 0, 1, 2, 0, 1, 0, 1, 1, 0, 0, 0, 1, 1, 0, 2, 1, 0]  
    positions_FR= [prob_NNS, 0, prob_NNS, prob_NNS, 0, prob_NNS, 0, 0, 0, 0, prob_NNS,prob_NNS,0,prob_NNS,0]
    positions_RR= [prob_DKS, 0, prob_DKS,0,0,prob_NNS,prob_DKS,prob_DKS,prob_DKS,prob_DKS,0,prob_DKS,0,0,0 ]
    if file[0]=="R":
        positional_probs=positions_RR
    else:
        positional_probs=positions_FR      
    positions = [aminoacids.index(char) if char in aminoacids else 0 for char in sequence]
    number_of_combinations=1
    for i in range(len(positions)):
        if positional_probs[i]!=0:
            number_of_combinations=number_of_combinations*positional_probs[i][positions[i]]
    return(number_of_combinations)

def rank_and_give_positional_info_PhenoGeno(NGS_pheno_to_geno, file):
    dfs = []
    # Create an empty DataFrame
    columns = ['sequence', 'number_of_elements_in_the_origin_list', "posible_combinations"]
    columns.extend([f'pos{i}' for i in range(1, 16)])
    # Populate the DataFrame
    for key, value in NGS_pheno_to_geno.items():
        posible_combinations=find_probability_of_sequence(key, file)
        column_to_append=[key, len(value),posible_combinations]
        sequence_list = [item[0] for item in value]
        num_elements = len(sequence_list)
        sequences=[sequence[0] for sequence in value]
        codons_per_position=[]
        for i in range(len(key)):
            codons_per_position.append([sequence[i*3:i*3+3] for sequence in sequences])
        # Count unique elements in each sublist
        unique_counts = [len(set(codon)) for codon in codons_per_position]
        column_to_append.extend(unique_counts)
        dfs.append(pd.DataFrame([column_to_append], columns=columns))
    # Concatenate all DataFrames
    if not dfs:
        return pd.DataFrame(columns=columns)
    df = pd.concat(dfs, ignore_index=True)
    # Sort the DataFrame
    df = df.sort_values(by=['number_of_elements_in_the_origin_list'], ascending=False)
    return(df)

def export_phenoGeno_ranked(df, filename):
    df.to_csv(filename, sep='\t', index=False)

def export_file_for_MSA(NGS_unique_count_of_sequences, filename):
    with open(filename, 'w+') as MSA_file:
        i=1
        for key,value in NGS_unique_count_of_sequences.items():
            if not "_" in key:
                for x in range(value):
                    MSA_file.write('>s'+str(i) + '\n')
                    i=i+1
                    MSA_file.write(str(key) + '\n')
        MSA_file.close()

#prepare a file for phred score visualization
def export_phred_score_per_position(input_file, output_file):
    score=[]
    position=[]

    f = _open_text(input_file)
    x='nice header \n'
    while x!='':
        x=f.readline()
        if x=='':
            break
        if "@" in x[0]:
            line = f.readline()
            sequence = line[:-1]
            line = f.readline()
            if line != "+\n":
                continue
            line = f.readline()
            phred_scores = line[:-1]
            phred_score_converted = [ord(i) for i in phred_scores]
            for i in range(len(phred_score_converted)):
                score.append(phred_score_converted[i])
                position.append(i)
    with open(output_file, 'w+') as csvfile:
        csv_writer = csv.writer(csvfile)
        csv_writer.writerow(['Position', 'Phred Score']) 
        for i in range(len(score)):
            csv_writer.writerow([position[i], score[i]])

