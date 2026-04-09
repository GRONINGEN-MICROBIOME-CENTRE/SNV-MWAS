#!/usr/bin/perl
use strict;
use warnings;

# Script Name: impactLevel.v1.0.pl
# Description: This script processes a tab-delimited table, adds a new column based on specific conditions,
#              and swaps the newly added column with the 12th column.
# Usage: perl impactLevel.v1.0.pl < input.txt

while (<>) {
    chomp;
    my @cols = split /\t/, $_;  # Assuming input data is tab-separated
    my $new_col;
    
    # Determine the value of the new column based on column 10
    if ($cols[9] eq "Protein-coding") {
        my @split_vals = split /\|/, $cols[11];
        $new_col = $split_vals[2] // "Undefined";
    } else {
        $new_col = "Undefined";
    }
    
    # Capitalize the first letter and lowercase the rest
    $new_col = ucfirst(lc($new_col));
    
    # Insert the new column before the 12th column
    splice(@cols, 11, 0, $new_col);
    
    # Print the modified row to standard output
    print join("\t", @cols), "\n";
}

