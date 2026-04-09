#!/usr/bin/env python3
import sys
import gzip
import random
import argparse
import re

def parse_arguments():
    """Parse command line arguments"""
    parser = argparse.ArgumentParser(description="Permute genotypes in a VCF file for specified SNVs.")
    parser.add_argument("-i", "--input", required=True, help="Input genotype VCF file (gzipped)")
    parser.add_argument("-s", "--snv_list", required=True, help="File containing list of SNV IDs")
    parser.add_argument("-n", "--num_permutations", type=int, default=1000,
                       help="Number of genotype permutations (default: 1000)")
    return parser.parse_args()

def process_contig(line):
    """Process contig line to modify chromosome length in metadata
    
    Args:
        line (str): Original contig line from VCF header
        
    Returns:
        str: Modified contig line with updated length
    """
    match = re.search(r'ID=([^,]+)', line)
    contig_id = match.group(1) if match else None
    match = re.search(r'length=(\d+)', line)
    if contig_id and match:
        new_length = int(match.group(1)) * 10000
        return f'##contig=<ID={contig_id},length={new_length}>'
    return line.strip()

def main():
    """Main processing function"""
    args = parse_arguments()
    snv_ids = set()

    # Load target SNV IDs from file
    with open(args.snv_list) as f:
        for line in f:
            if clean_id := line.strip():
                snv_ids.add(clean_id)

    # Initialize position counter for new variants
    current_pos = 1  
    meta_lines = []
    header_written = False

    with gzip.open(args.input, 'rt') as vcf:
        for line in vcf:
            if line.startswith('##'):
                # Process metadata lines
                if line.startswith('##contig'):
                    meta_lines.append(process_contig(line))
                else:
                    meta_lines.append(line.strip())
            
            elif line.startswith('#CHROM'):
                # Write metadata and header
                sys.stdout.write('\n'.join(meta_lines) + '\n')
                sys.stdout.write(line)
                header_written = True
            
            elif header_written:  # Process data lines after header
                fields = line.strip().split('\t')
                if len(fields) < 9 or fields[2] not in snv_ids:
                    continue

                # Extract base information from original variant
                chrom = fields[0]
                original_id = fields[2]
                samples = fields[9:]

                # Write original genotype with _0 suffix
                sys.stdout.write('\t'.join([
                    chrom,                       # CHROM
                    str(current_pos),            # New position
                    f"{original_id}_0",          # Modified ID
                    fields[3],                   # REF
                    fields[4],                   # ALT
                    fields[5],                   # QUAL
                    fields[6],                   # FILTER
                    fields[7],                   # INFO
                    fields[8],                   # FORMAT
                    '\t'.join(samples)           # Original genotypes
                ]) + '\n')
                current_pos += 1

                # Generate and write permutations
                for i in range(1, args.num_permutations + 1):
                    shuffled = samples.copy()
                    random.shuffle(shuffled)
                    sys.stdout.write('\t'.join([
                        chrom,                   # CHROM
                        str(current_pos),        # New position
                        f"{original_id}_{i}",    # Permutation ID
                        fields[3],              # REF
                        fields[4],              # ALT
                        fields[5],              # QUAL
                        fields[6],              # FILTER
                        fields[7],              # INFO
                        fields[8],              # FORMAT
                        '\t'.join(shuffled)      # Shuffled genotypes
                    ]) + '\n')
                    current_pos += 1

if __name__ == "__main__":
    main()
