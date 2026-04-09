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
    """Process contig line to modify chromosome length in metadata"""
    match = re.search(r'ID=([^,]+)', line)
    contig_id = match.group(1) if match else None
    match = re.search(r'length=(\d+)', line)
    if contig_id and match:
        new_length = int(match.group(1)) * 10000
        return f'##contig=<ID={contig_id},length={new_length}>'
    return line.strip()

def is_missing(gt):
    """Check if genotype is missing by GT field"""
    # Split genotype field and check first component (GT)
    gt_part = gt.split(':', 1)[0]  # Split on first colon only
    return gt_part in {'.', './.', '.|.'}

def main():
    """Main processing function"""
    args = parse_arguments()
    snv_ids = set()

    # Load target SNV IDs
    with open(args.snv_list) as f:
        for line in f:
            if clean_id := line.strip():
                snv_ids.add(clean_id)

    current_pos = 1
    meta_lines = []
    header_written = False

    with gzip.open(args.input, 'rt') as vcf:
        for line in vcf:
            if line.startswith('##'):
                if line.startswith('##contig'):
                    meta_lines.append(process_contig(line))
                else:
                    meta_lines.append(line.strip())
            
            elif line.startswith('#CHROM'):
                sys.stdout.write('\n'.join(meta_lines) + '\n')
                sys.stdout.write(line)
                header_written = True
            
            elif header_written and (fields := line.strip().split('\t')):
                if len(fields) < 9 or fields[2] not in snv_ids:
                    continue

                chrom, original_id = fields[0], fields[2]
                samples = fields[9:]
                
                # Identify valid samples (non-missing)
                valid_data = [(i, gt) for i, gt in enumerate(samples) if not is_missing(gt)]
                valid_indices = [i for i, gt in valid_data]
                valid_genotypes = [gt for i, gt in valid_data]

                # Write original variant
                sys.stdout.write('\t'.join([
                    chrom,
                    str(current_pos),
                    f"{original_id}_0",
                    *fields[3:9],
                    '\t'.join(samples)
                ]) + '\n')
                current_pos += 1

                # Generate permutations
                for perm_id in range(1, args.num_permutations + 1):
                    shuffled = valid_genotypes.copy()
                    random.shuffle(shuffled)
                    
                    # Reconstruct samples with preserved missing values
                    new_samples = samples.copy()
                    for idx, gt in zip(valid_indices, shuffled):
                        new_samples[idx] = gt
                    
                    sys.stdout.write('\t'.join([
                        chrom,
                        str(current_pos),
                        f"{original_id}_{perm_id}",
                        *fields[3:9],
                        '\t'.join(new_samples)
                    ]) + '\n')
                    current_pos += 1

if __name__ == "__main__":
    main()
