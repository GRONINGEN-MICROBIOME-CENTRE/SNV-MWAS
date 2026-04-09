import sys
import gzip
import random
import argparse
import re

def parse_arguments():
    parser = argparse.ArgumentParser(description="Permute genotypes in a VCF file for specified SNVs.")
    parser.add_argument("-i", "--input", required=True, help="Input genotype VCF file (gzipped)")
    parser.add_argument("-s", "--snv_list", required=True, help="File containing list of SNV IDs")
    parser.add_argument("-o", "--output", required=True, help="Output genotype VCF file (gzipped)")
    parser.add_argument("-n", "--num_permutations", type=int, default=1000, help="Number of genotype permutations (default: 1000)")
    return parser.parse_args()

def main():
    args = parse_arguments()

    input_vcf = args.input
    snv_id_file = args.snv_list
    output_vcf = args.output
    num_permutations = args.num_permutations

    # Read SNV IDs
    snv_ids = set()
    with open(snv_id_file, 'rt') as f:
        for line in f:
            snv_id = line.strip()
            if snv_id:
                snv_ids.add(snv_id)

    # Process VCF
    meta_lines = []
    header_line = None
    processed_rows = []

    with gzip.open(input_vcf, 'rt') as vcf:
        for line in vcf:
            if line.startswith('##'):
                # Modify contig length to be 10000 times original
                match = re.match(r'##contig=<ID=(.*?),length=(\d+)>', line)
                if match:
                    contig_id, original_length = match.groups()
                    new_length = int(original_length) * 10000
                    line = f'##contig=<ID={contig_id},length={new_length}>'
                meta_lines.append(line.strip())
            elif line.startswith('#CHROM'):
                header_line = line.strip()
            else:
                fields = line.strip().split('\t')
                if len(fields) < 9:
                    continue
                
                current_id = fields[2]
                if current_id not in snv_ids:
                    continue
                
                # Extract sample genotypes
                samples = fields[9:]
                
                # Add original permutation (_0)
                processed_rows.append({
                    'id': f"{current_id}_0",
                    'chrom': fields[0],
                    'ref': fields[3],
                    'alt': fields[4],
                    'qual': fields[5],
                    'filter': fields[6],
                    'info': fields[7],
                    'format': fields[8],
                    'samples': samples.copy()
                })
                
                # Generate permutations
                for i in range(1, num_permutations + 1):
                    shuffled = samples.copy()
                    random.shuffle(shuffled)
                    processed_rows.append({
                        'id': f"{current_id}_{i}",
                        'chrom': fields[0],
                        'ref': fields[3],
                        'alt': fields[4],
                        'qual': fields[5],
                        'filter': fields[6],
                        'info': fields[7],
                        'format': fields[8],
                        'samples': shuffled
                    })

    # Preserve modified contig information in metadata
    new_meta = meta_lines.copy()

    # Generate output lines with sequential positions
    output_lines = []
    current_pos = 1
    for row in processed_rows:
        output_lines.append(
            '\t'.join([
                row['chrom'],  # Keep original chromosome
                str(current_pos),
                row['id'],
                row['ref'],
                row['alt'],
                row['qual'],
                row['filter'],
                row['info'],
                row['format']
            ] + row['samples']) + '\n'
        )
        current_pos += 1

    # Write output VCF
    with gzip.open(output_vcf, 'wt') as out:
        # Write metadata
        out.write('\n'.join(new_meta) + '\n')
        # Write header
        out.write(header_line + '\n')
        # Write data lines
        out.writelines(output_lines)

if __name__ == "__main__":
    main()
