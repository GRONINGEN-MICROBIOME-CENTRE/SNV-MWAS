#!/usr/bin/env python3
import argparse
import glob
import numpy as np
import pandas as pd
from collections import defaultdict
from pathlib import Path
import sys

def process_matrix(matrix_path, distance_sums, species_counts):
    """
    Process a single distance matrix file and update the running sums and counts.
    
    Args:
        matrix_path: Path to the distance matrix file
        distance_sums: Dictionary storing running sums of distances
        species_counts: Dictionary storing counts of shared species
    """
    try:
        # Read the matrix file
        df = pd.read_csv(matrix_path, sep='\t', index_col=0)
        
        # Convert to numpy array for faster processing
        matrix = df.values
        samples = df.index.tolist()
        
        # Get upper triangle indices
        n = len(samples)
        rows, cols = np.triu_indices(n, k=1)
        
        # Update sums and counts for each pair of samples
        for i, j in zip(rows, cols):
            sample1, sample2 = samples[i], samples[j]
            pair = tuple(sorted([sample1, sample2]))
            distance = matrix[i, j]
            
            # Update running sums and counts
            distance_sums[pair] += distance
            species_counts[pair] += 1
                
    except Exception as e:
        print(f"Error processing {matrix_path}: {str(e)}", file=sys.stderr)

def create_output_matrices(distance_sums, species_counts):
    """
    Create output matrices from the accumulated sums and counts.
    
    Args:
        distance_sums: Dictionary of accumulated distances
        species_counts: Dictionary of accumulated counts
    
    Returns:
        tuple: (average_distance_matrix, species_count_matrix)
    """
    # Get all unique samples
    all_samples = sorted(set(sample for pair in distance_sums.keys() for sample in pair))
    n_samples = len(all_samples)
    
    # Create sample to index mapping
    sample_to_idx = {sample: idx for idx, sample in enumerate(all_samples)}
    
    # Initialize numpy arrays
    avg_dist_array = np.zeros((n_samples, n_samples))
    species_count_array = np.zeros((n_samples, n_samples), dtype=int)
    
    # Fill arrays
    for (sample1, sample2), total_distance in distance_sums.items():
        i, j = sample_to_idx[sample1], sample_to_idx[sample2]
        count = species_counts[(sample1, sample2)]
        
        # Calculate average distance
        avg_distance = total_distance / count
        
        # Update both symmetric positions
        avg_dist_array[i, j] = avg_dist_array[j, i] = avg_distance
        species_count_array[i, j] = species_count_array[j, i] = count
    
    # Convert to DataFrames
    avg_dist_matrix = pd.DataFrame(avg_dist_array, index=all_samples, columns=all_samples)
    species_count_matrix = pd.DataFrame(species_count_array, index=all_samples, columns=all_samples)
    
    return avg_dist_matrix, species_count_matrix

def main():
    # Parse command line arguments
    parser = argparse.ArgumentParser(description='Calculate average genetic distances across multiple species matrices')
    parser.add_argument('input_pattern', help='Glob pattern for input matrix files (e.g., "/my/folder/*/dist/*.tsv")')
    parser.add_argument('--output-dir', default='.', help='Output directory for result matrices')
    args = parser.parse_args()
    
    # Initialize dictionaries to store running sums and counts
    distance_sums = defaultdict(float)
    species_counts = defaultdict(int)
    
    # Process each matrix file
    matrix_files = glob.glob(args.input_pattern)
    if not matrix_files:
        print(f"No files found matching pattern: {args.input_pattern}", file=sys.stderr)
        sys.exit(1)
    
    print(f"Found {len(matrix_files)} matrix files to process...")
    
    for matrix_file in matrix_files:
        print(f"Processing {matrix_file}...", file=sys.stderr)
        process_matrix(matrix_file, distance_sums, species_counts)
    
    print("Creating output matrices...", file=sys.stderr)
    avg_dist_matrix, species_count_matrix = create_output_matrices(distance_sums, species_counts)
    
    # Create output directory if it doesn't exist
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    # Save results
    avg_dist_matrix.to_csv(output_dir / 'average_distances.tsv', sep='\t')
    species_count_matrix.to_csv(output_dir / 'shared_species_counts.tsv', sep='\t')
    
    print("Processing completed successfully!", file=sys.stderr)
    print(f"Results saved to {output_dir}/average_distances.tsv and {output_dir}/shared_species_counts.tsv")

if __name__ == '__main__':
    main()

