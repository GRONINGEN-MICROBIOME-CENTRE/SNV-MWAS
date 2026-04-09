#!/usr/bin/env python3
import sys
import csv
from collections import defaultdict

def parse_gff3(gff3_file):
    """Parse GFF3 file and return a dictionary of gene positions"""
    gene_positions = {}
    with open(gff3_file) as f:
        for line in f:
            if line.startswith('#'):
                continue
            fields = line.strip().split('\t')
            if len(fields) < 9:
                continue
            
            chrom = fields[0]
            start = fields[3]
            end = fields[4]
            attributes = dict(attr.split('=', 1) for attr in fields[8].split(';') if '=' in attr)
            gene_id = attributes.get('ID', '')
            
            if gene_id:
                gene_positions[gene_id] = (chrom, start, end)
    return gene_positions

def process_annotation(uniprot_file, gff3_positions, column_name, output_file):
    """Process annotation file and output results"""
    with open(uniprot_file) as f:
        reader = csv.DictReader(f, delimiter='\t')
        
        # Check if column exists
        if column_name not in reader.fieldnames:
            print(f"Error: Column '{column_name}' does not exist in the file")
            print("Available columns:", ', '.join(reader.fieldnames))
            sys.exit(1)
            
        with open(output_file, 'w') as out:
            writer = csv.writer(out, delimiter='\t')
            
            for row in reader:
                gene_id = row['ID']
                if gene_id not in gff3_positions:
                    continue
                    
                chrom, start, end = gff3_positions[gene_id]
                value = row[column_name]
                
                if not value or value == '.' or value.upper() == 'NA':
                    continue
                else:
                    # If value contains semicolons, split and write one row per element
                    for val in value.split(';'):
                        val = val.strip()
                        if val and val.upper() != 'NA':  # Skip empty values after splitting and 'NA' values
                            writer.writerow([chrom, start, end, gene_id, val])

def main():
    if len(sys.argv) != 5:
        print("Usage: python3 getRange.v1.0.py <gff3_file> <uniprot_file> <column_name> <output_file>")
        sys.exit(1)
        
    gff3_file = sys.argv[1]
    uniprot_file = sys.argv[2]
    column_name = sys.argv[3]
    output_file = sys.argv[4]
    
    # Parse GFF3 file
    print("Parsing GFF3 file...")
    gene_positions = parse_gff3(gff3_file)
    
    # Process annotation file and output results
    print("Processing annotation file...")
    process_annotation(uniprot_file, gene_positions, column_name, output_file)
    print(f"Processing complete, results saved to: {output_file}")

if __name__ == '__main__':
    main() 