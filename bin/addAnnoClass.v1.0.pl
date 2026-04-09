#!/usr/bin/perl
use strict;
use warnings;

# This script reads a table with 13 columns from standard input.
# It computes a new column value based on the content of column 11 (index 10):
#   - "synonymous_variant" -> "Synonymous_variant"
#   - "missense_variant"    -> "Missense_variant"
#   - "Non-protein-coding"  -> "Start_or_stop_codon"
#   - Any other value       -> "Non_protein_coding"
# The new column is then swapped with the original column 13.
# The final output order is: columns 1-12, new column, original column 13.
# Output is sent to standard output.

while (<>) {
    chomp;
    # Split the input line by tab characters into an array.
    my @cols = split(/\t/, $_);

    # Determine the new column value based on column 11.
    my $new_value = "";
    if ($cols[10] eq "synonymous_variant") {
        $new_value = "Synonymous_variant";
    } elsif ($cols[10] eq "missense_variant") {
        $new_value = "Missense_variant";
    } elsif ($cols[10] eq "Non-protein-coding") {
        $new_value = "Non_protein_coding";
    } else {
        $new_value = "Start_or_stop_codon";
    }

    # Save the original column 13 (index 12).
    my $original_col13 = $cols[12];

    # Replace the original column 13 with the new column.
    $cols[12] = $new_value;
    # Append the original column 13 to the end of the array.
    push(@cols, $original_col13);

    # Output the modified line with columns separated by tabs.
    print join("\t", @cols), "\n";
}

