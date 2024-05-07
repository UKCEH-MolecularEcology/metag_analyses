#!/bin/python

import sys
from Bio import SeqIO

# Check if the correct number of command-line arguments is provided
if len(sys.argv) != 3:
    print("Usage: python filter_contigs.py <input.fasta> <output.fasta>")
    sys.exit(1)

# Get input and output file paths from command-line arguments
input_file = sys.argv[1]
output_file = sys.argv[2]

# Open input and output files
with open(output_file, "w") as out_f:
    # Iterate over each record in the input file
    for record in SeqIO.parse(input_file, "fasta"):
        # Check if the sequence length is >= 1500 bp
        if len(record.seq) >= 1500:
            # Write the record to the output file
            SeqIO.write(record, out_f, "fasta")

