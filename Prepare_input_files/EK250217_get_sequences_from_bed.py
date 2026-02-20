# to run before running the script
# conda activate /DATA/usr/v.franceschini/micromamba/envs/deaper_torch

import os
import pandas as pd
from tqdm import tqdm
import sys
import argparse

sys.path.append(
    "/DATA/usr/v.franceschini/GitHub/SuRE-CNN/"
)
from utils.utils_dataloader import SamCoord_2_Seq

def generate_sequences(fragment, genome, positions):
    sequences = {}
    chr = "chr" + str(fragment["chr"])
    prom_id = fragment["PROM"]

    start = fragment["start"]
    end = fragment["end"]

    for strand in ["+", "-"]:
        ref_seq = SamCoord_2_Seq(
            [chr, start, end, strand], [None, None], genome=genome
        )
        
        plus_minus = "PLUS" if strand == "+" else "MINUS"
        sequences[f"{prom_id}_REF_{plus_minus}_m{pos[0]}_p{pos[1]}"] = ref_seq


    return sequences

 
# ==============================================================================
# ARGUMENTS
def parse_arguments():
    parser = argparse.ArgumentParser(description="Get sequences from VCF")
    parser.add_argument(
        "--vcf",
        required=True,
        type=str,
        help="path to input bed file",
    )
    parser.add_argument(
        "--output",
        required=True,
        type=str,
        help="output fasta file",
    )
    parser.add_argument(
        "--genome",
        default="/DATA/usr/v.franceschini/GENOMES/hg19_ch1-22_XYM.fa",
        type=str,
        help="path to genome fasta",
    )

    return parser.parse_args()


# ==============================================================================
# MAIN
args = parse_arguments()
genome = args.genome
vcf = pd.read_csv(
    args.vcf,
    sep="\t",
    header=None,
    comment="#",
    usecols=[0, 1, 2, 3, 4],
    names=["chr", "position", "SNP_ID", "ref", "alt"],
)
total = len(vcf.index)


# get the sequences and save fasta file
with open(args.output, "w") as fasta:
    for i, fragment in tqdm(vcf.iterrows(), total=total, ncols=80):
        # Get the sequences
        sequences = generate_sequences(fragment, genome, positions)
        # Write the sequences to the fasta file
        for seq_id, seq in sequences.items():
            fasta.write(f">{seq_id}\n{seq}\n")
            
            
