import os
import glob
import argparse
import pandas as pd

def parse_arguments():
    """Parse command-line arguments"""
    parser = argparse.ArgumentParser(
        description='Merge TSV files with phenotype PRS scores',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument('-i', '--input_dir', 
                        default='./',
                        help='Directory containing input files')
    parser.add_argument('-p', '--pattern', 
                        default='*.*.*.Regenie.PRS.tsv',
                        help='Filename pattern to match (supports wildcards)')
    parser.add_argument('-o', '--output', 
                        default='merged_prs.tsv',
                        help='Output file path')
    parser.add_argument('--overwrite',
                        action='store_true',
                        help='Overwrite existing output file')
    parser.add_argument('--fill_na',
                        default='NA',
                        help='Value to fill missing data')
    parser.add_argument('--suffix',
                        default='',
                        help='Custom suffix to append to species names in column headers')
    return parser.parse_args()

def validate_args(args):
    """Validate input arguments"""
    if not os.path.isdir(args.input_dir):
        raise FileNotFoundError(f"Input directory not found: {args.input_dir}")
    
    if os.path.exists(args.output) and not args.overwrite:
        raise FileExistsError(f"Output file exists: {args.output}, use --overwrite to force overwrite")

def main():
    args = parse_arguments()
    validate_args(args)

    # Locate input files
    search_path = os.path.join(args.input_dir, args.pattern)
    files = glob.glob(search_path)
    
    if not files:
        raise ValueError(f"No matching files found: {search_path}")

    # Process each file
    dfs = []
    for file in files:
        filename = os.path.basename(file)
        parts = filename.split('.')
        if len(parts) < 3:
            print(f"Skipping file not matching naming rules: {filename}")
            continue
        
        species = parts[1]
        
        try:
            df = pd.read_csv(
                file, 
                sep='\t', 
                usecols=['ID', parts[2]],
                dtype={'ID': str}
            )
        except Exception as e:
            print(f"Failed to read {filename}: {str(e)}")
            continue
        
        # Add custom suffix to column name
        column_name = f"X{species}{args.suffix}"
        df = df.rename(columns={parts[2]: column_name})
        df = df.set_index('ID')
        dfs.append(df)

    # Merge data
    merged_df = pd.concat(dfs, axis=1, join='outer')
    merged_df = merged_df.fillna(args.fill_na)
    
    # Sort columns alphabetically (ID first)
    merged_df = merged_df.reset_index()
    sorted_columns = ['ID'] + sorted(merged_df.columns.drop('ID'))
    merged_df = merged_df[sorted_columns]
    
    # Ensure output directory exists
    output_dir = os.path.dirname(args.output) or '.'  # Handle empty directory case
    os.makedirs(output_dir, exist_ok=True)
    
    # Save sorted result
    merged_df.to_csv(args.output, sep='\t', index=False)
    print(f"Merge complete! Results saved to: {args.output}")

if __name__ == '__main__':
    main()
