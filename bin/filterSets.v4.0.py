#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
import sys
from typing import List, Set, Dict
from collections import Counter

def read_snp_list(snp_file: str, exclude_chrs: List[str] = None) -> Set[str]:
    """Read SNP list file and return a set of SNPs, optionally excluding SNPs from specific chromosomes"""
    snp_set = set()
    
    with open(snp_file, 'r') as f:
        for line in f:
            snp = line.strip()
            if not snp:
                continue
                
            # If exclude_chrs is provided, check if the SNP should be excluded
            if exclude_chrs:
                try:
                    chr_id = snp.split('_')[0]
                    if chr_id in exclude_chrs:
                        continue
                except IndexError:
                    # If SNP ID doesn't match the expected format, skip it
                    continue
            
            snp_set.add(snp)
    
    return snp_set

def read_set_file(set_file: str) -> Dict[str, List[str]]:
    """Read set file and return a dictionary with set names as keys and SNP lists as values"""
    sets_dict = {}
    current_set = None
    current_snps = []
    
    with open(set_file, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
                
            if line == 'END':
                if current_set:
                    sets_dict[current_set] = current_snps
                    current_snps = []
                current_set = None
            elif current_set is None:
                current_set = line
            else:
                current_snps.append(line)
    
    # Handle the last set if there's no END marker
    if current_set and current_snps:
        sets_dict[current_set] = current_snps
    
    return sets_dict

def filter_sets(sets_dict: Dict[str, List[str]], snp_set: Set[str], min_snps: int, max_snps: int = None) -> Dict[str, List[str]]:
    """Filter sets to keep only those containing between min_snps and max_snps SNPs from the SNP list"""
    filtered_sets = {}
    
    for set_name, snps in sets_dict.items():
        # Find SNPs in the current set that are present in the SNP list
        matching_snps = [snp for snp in snps if snp in snp_set]
        matching_count = len(matching_snps)
        
        # Check if the set meets both minimum and maximum SNP count requirements
        if matching_count >= min_snps and (max_snps is None or matching_count <= max_snps):
            # Only keep SNPs that are in the SNP list
            filtered_sets[set_name] = matching_snps
    
    return filtered_sets

def write_filtered_sets(filtered_sets: Dict[str, List[str]], output_file: str):
    """Write filtered sets to output file"""
    with open(output_file, 'w') as f:
        for set_name, snps in filtered_sets.items():
            f.write(f"{set_name}\n")
            for snp in snps:
                f.write(f"{snp}\n")
            f.write("END\n\n")

def get_chromosome_stats(filtered_sets: Dict[str, List[str]]) -> Dict[str, Dict[str, int]]:
    """Calculate chromosome statistics for each set"""
    stats = {}
    for set_name, snps in filtered_sets.items():
        # Count SNPs per chromosome
        chr_counts = Counter()
        for snp in snps:
            try:
                chr_id = snp.split('_')[0]
                chr_counts[chr_id] += 1
            except IndexError:
                continue
        stats[set_name] = dict(chr_counts)
    return stats

def write_chromosome_stats(stats: Dict[str, Dict[str, int]], output_file: str):
    """Write chromosome statistics to output file"""
    with open(output_file, 'w') as f:
        # Write header
        f.write("Set\tChr_count\tTotal_SNPs\tMedian_SNPs_per_Chr\n")
        
        for set_name, chr_counts in stats.items():
            # Calculate total SNPs
            total_snps = sum(chr_counts.values())
            # Calculate median SNPs per chromosome
            snps_per_chr = list(chr_counts.values())
            median_snps = sorted(snps_per_chr)[len(snps_per_chr)//2] if snps_per_chr else 0
            
            f.write(f"{set_name}\t{len(chr_counts)}\t{total_snps}\t{median_snps}\n")

def write_detailed_chromosome_stats(stats: Dict[str, Dict[str, int]], output_file: str):
    """Write detailed chromosome statistics to output file in long format"""
    with open(output_file, 'w') as f:
        # Write header
        f.write("Set\tChr\tSNP_number\n")
        
        # Write data for each set and chromosome
        for set_name, chr_counts in stats.items():
            for chr_id, count in chr_counts.items():
                f.write(f"{set_name}\t{chr_id}\t{count}\n")

def main():
    parser = argparse.ArgumentParser(description='Filter sets to keep only those containing between N and M SNPs from the SNP list')
    parser.add_argument('-s', '--snp-file', required=True, help='Path to the SNP list file')
    parser.add_argument('-i', '--input-file', required=True, help='Path to the input set file')
    parser.add_argument('-o', '--output-file', required=True, help='Path to the output file')
    parser.add_argument('-n', '--min-snps', type=int, required=True, help='Minimum number of SNPs from the SNP list required in each set')
    parser.add_argument('-m', '--max-snps', type=int, help='Maximum number of SNPs from the SNP list allowed in each set (optional)')
    parser.add_argument('-e', '--exclude-chrs', nargs='+', help='Chromosomes to exclude from the SNP list (optional)')
    
    args = parser.parse_args()
    
    # Read SNP list, excluding specified chromosomes if provided
    snp_set = read_snp_list(args.snp_file, args.exclude_chrs)
    
    # Read set file
    sets_dict = read_set_file(args.input_file)
    
    # Filter sets
    filtered_sets = filter_sets(sets_dict, snp_set, args.min_snps, args.max_snps)
    
    # Write results
    write_filtered_sets(filtered_sets, args.output_file)
    
    # Calculate and write chromosome statistics
    stats = get_chromosome_stats(filtered_sets)
    chr_stats_file = args.output_file + '.chr_count'
    detailed_chr_stats_file = args.output_file + '.chr_details'
    write_chromosome_stats(stats, chr_stats_file)
    write_detailed_chromosome_stats(stats, detailed_chr_stats_file)
    
    # Print statistics
    print(f"Original number of sets: {len(sets_dict)}")
    print(f"Number of sets after filtering: {len(filtered_sets)}")
    print(f"Results written to: {args.output_file}")
    print(f"Chromosome count statistics written to: {chr_stats_file}")
    print(f"Detailed chromosome statistics written to: {detailed_chr_stats_file}")

if __name__ == '__main__':
    main() 
