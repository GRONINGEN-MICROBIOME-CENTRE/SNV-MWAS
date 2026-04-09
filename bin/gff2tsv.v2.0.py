#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
gff2tsv.v1.0.py: Converts GFF3 files to TSV format with specified annotations, including enhanced Dbxref processing.
"""

import argparse
import sys

def parse_attributes(attr_str):
    """Parse the attribute string from GFF3 into a dictionary."""
    attributes = {}
    for part in attr_str.split(';'):
        part = part.strip()
        if part and '=' in part:
            key, value = part.split('=', 1)
            attributes[key] = value
    return attributes

def process_dbxref(dbxref_str):
    """Extract annotations from Dbxref entries into structured dictionaries with COG support."""
    ec, go, kegg, refseq, so, uniparc = [], [], [], [], [], []
    uniref100, uniref50, uniref90 = [], [], []
    cog, cog_category = [], []
    
    for item in dbxref_str.split(','):
        item = item.strip()
        if not item or ':' not in item:
            continue
        key, value = item.split(':', 1)
        
        if key == 'COG':
            if value.startswith('COG'):
                cog.append(value)
            elif len(value) == 1:
                cog_category.append(value)
        elif key == 'EC':
            ec.append(f"{key}:{value}")
        elif key == 'GO':
            go.append(f"{key}:{value}")
        elif key == 'KEGG':
            kegg.append(f"{key}:{value}")
        elif key == 'RefSeq':
            refseq.append(value)
        elif key == 'SO':
            so.append(f"{key}:{value}")
        elif key == 'UniParc':
            uniparc.append(value)
        elif key == 'UniRef':
            if value.startswith('UniRef100'):
                uniref100.append(value)
            elif value.startswith('UniRef50'):
                uniref50.append(value)
            elif value.startswith('UniRef90'):
                uniref90.append(value)
    
    return {
        'EC': ','.join(ec) if ec else 'NA',
        'GO': ','.join(go) if go else 'NA',
        'KEGG': ','.join(kegg) if kegg else 'NA',
        'RefSeq': ','.join(refseq) if refseq else 'NA',
        'SO': ','.join(so) if so else 'NA',
        'UniParc': ','.join(uniparc) if uniparc else 'NA',
        'UniRef100': ','.join(uniref100) if uniref100 else 'NA',
        'UniRef50': ','.join(uniref50) if uniref50 else 'NA',
        'UniRef90': ','.join(uniref90) if uniref90 else 'NA',
        'COG': ','.join(cog) if cog else 'NA',
        'COG_category': ','.join(cog_category) if cog_category else 'NA'
    }

def main():
    parser = argparse.ArgumentParser(description='Convert GFF3 annotations to TSV format with enhanced Dbxref handling.')
    parser.add_argument('-i', '--input', required=True, help='Input GFF3 file path')
    parser.add_argument('-o', '--output', help='Output TSV file path (default: stdout)')
    parser.add_argument('-f', '--fields', nargs='+', 
                        default=['Name', 'Product', 'EC', 'GO', 'KEGG', 'RefSeq', 'SO', 'UniParc', 
                                 'UniRef100', 'UniRef90', 'UniRef50', 'gene', 'COG', 'COG_category'],
                        help='Annotations to extract (default: all fields)')
    
    valid_fields = {'Name', 'Product', 'EC', 'GO', 'KEGG', 'RefSeq', 'SO', 'UniParc', 
                    'UniRef100', 'UniRef90', 'UniRef50', 'gene', 'COG', 'COG_category'}
    args = parser.parse_args()
    
    for field in args.fields:
        if field not in valid_fields:
            sys.exit(f"Error: Invalid field '{field}'. Valid options are {', '.join(valid_fields)}")
    
    output_fields = ['CHR', 'ID'] + args.fields
    
    with open(args.input, 'r') as infile:
        outfile = open(args.output, 'w') if args.output else sys.stdout
        outfile.write('\t'.join(output_fields) + '\n')
        
        for line in infile:
            if line.startswith('#') or not line.strip():
                continue
            parts = line.strip().split('\t')
            if len(parts) < 9:
                continue
            
            chr_id = parts[0]
            attrs = parse_attributes(parts[8])
            dbxref_data = process_dbxref(attrs.get('Dbxref', ''))
            
            row_data = {
                'CHR': chr_id,
                'ID': attrs.get('ID', 'NA'),
                'Name': attrs.get('Name', 'NA'),
                'Product': attrs.get('product', 'NA'),
                'gene': attrs.get('gene', 'NA'),
                **dbxref_data
            }
            
            try:
                output_row = [row_data[field] for field in output_fields]
                outfile.write('\t'.join(output_row) + '\n')
            except KeyError as e:
                sys.exit(f"Error: Field {e} not found in processed data.")
        
        if args.output:
            outfile.close()

if __name__ == '__main__':
    main()
