# Make fasta files
`run_bed_to_fasta_info.txt` -- describes how to convert bed files to fasta files using bedtools

`run_vcf_to_fasta_script_info.txt` -- describes how to convert vcf files to fasta files using one of two custom scripts
- `VF250122_get_sequences_from_vcf.py` -- creates for each variant and each allele eleven fasta sequences where the SNP is located in different positions (50 bp increments)
- `VF250122_get_sequences_from_vcf_centered.py` -- creates for each variant and each allele one 601 bp fasta sequences with the SNP in the center
