#!/usr/bin/env python3
"""
Concatenate multiple gene alignments into a single super-alignment.
Extracts genome IDs from the delimiter-prefixed sequence headers.
"""

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from collections import defaultdict

# Read inputs from snakemake
alignment_files = snakemake.input["alignments"]
output_file = snakemake.output[0]
delimiter = snakemake.params["delimiter"]

# Store sequences for each genome across all gene alignments
# Structure: {genome_id: {gene_file: sequence}}
genome_sequences = defaultdict(dict)
gene_lengths = {}  # Track alignment length for each gene

# Read all alignment files
for aln_file in alignment_files:
    gene_name = aln_file  # Store the file path as identifier
    sequences = SeqIO.parse(aln_file, "fasta")

    # Track alignment length (should be same for all sequences in this file)
    aln_length = None

    for record in sequences:
        # Extract genome_id from prefix (everything before the delimiter)
        genome_id = str(record.id).split(delimiter)[0]

        # Store the sequence
        genome_sequences[genome_id][gene_name] = str(record.seq)

        # Record alignment length
        if aln_length is None:
            aln_length = len(record.seq)

    gene_lengths[gene_name] = aln_length

# Get all unique genome IDs
all_genome_ids = sorted(genome_sequences.keys())

# Build concatenated sequences
concatenated_records = []

for genome_id in all_genome_ids:
    concat_seq = ""

    # For each gene alignment, add the sequence or gaps if missing
    for aln_file in alignment_files:
        if aln_file in genome_sequences[genome_id]:
            concat_seq += genome_sequences[genome_id][aln_file]
        else:
            # Genome is missing this gene - add gaps
            print(aln_file, genome_id)
            concat_seq += "-" * gene_lengths[aln_file]

    # Create SeqRecord with genome_id directly
    record = SeqRecord(
        Seq(concat_seq),
        id=genome_id,
        description=""
    )
    concatenated_records.append(record)

# Write concatenated alignment
SeqIO.write(concatenated_records, output_file, "fasta")

print(f"Concatenated {len(alignment_files)} gene alignments")
print(f"Total alignment length: {len(concatenated_records[0].seq)} bp")
print(f"Number of genomes: {len(concatenated_records)}")
