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
    snp_id = fragment["SNP_ID"]
    for pos in positions:
        start = fragment["position"] - pos[0]
        end = fragment["position"] + pos[1]

        for strand in ["+", "-"]:
            ref_seq = SamCoord_2_Seq(
                [chr, start, end, strand], [None, None], genome=genome
            )
            alt_seq = SamCoord_2_Seq(
                [chr, start, end, strand],
                [pos[0] - 1, fragment["alt"]],
                genome=genome
            )
            plus_minus = "PLUS" if strand == "+" else "MINUS"
            sequences[f"{snp_id}_REF_{plus_minus}_m{pos[0]}_p{pos[1]}"] = ref_seq
            sequences[f"{snp_id}_ALT_{plus_minus}_m{pos[0]}_p{pos[1]}"] = alt_seq

    return sequences


# ==============================================================================
# ARGUMENTS
def parse_arguments():
    parser = argparse.ArgumentParser(description="Get sequences from VCF")
    parser.add_argument(
        "--vcf",
        required=True,
        type=str,
        help="path to vcf file (1000G.EUR.QC.*.vcf.gz)",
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
# Define positions to place the SNP in (not always in the middle m300_p300)
positions = [
    (50, 550),
    (100, 500),
    (150, 450),
    (200, 400),
    (250, 350),
    (300, 300),
    (350, 250),
    (400, 200),
    (450, 150),
    (500, 100),
    (550, 50),
]

with open(args.output, "w") as fasta:
    for i, fragment in tqdm(vcf.iterrows(), total=total, ncols=80):
        # Get the sequences
        sequences = generate_sequences(fragment, genome, positions)
        # Write the sequences to the fasta file
        for seq_id, seq in sequences.items():
            fasta.write(f">{seq_id}\n{seq}\n")
