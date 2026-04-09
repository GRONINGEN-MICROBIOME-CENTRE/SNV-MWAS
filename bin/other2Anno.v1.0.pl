#!/usr/bin/perl
use strict;
use warnings;

# Check if required arguments are provided
if (@ARGV != 3) {
    die "Usage: perl other2Anno.v1.0.pl <SNV_table> <nonCDS_table> <gff3_file>\n";
}

# Read input file names
my ($snv_file, $noncds_file, $gff3_file) = @ARGV;

# Hash to store non-CDS feature annotations
my %noncds_info;

# Read non-CDS SNV file
open my $noncds_fh, "<", $noncds_file or die "Cannot open $noncds_file: $!\n";
while (<$noncds_fh>) {
    chomp;
    my @cols = split /\t/;
    my $snv_id = $cols[1];
    $noncds_info{$snv_id} = [ @cols[6..8] ];
}
close $noncds_fh;

# Hash to store GFF3 strand information
my %gff_strand;

# Read GFF3 file
open my $gff_fh, "<", $gff3_file or die "Cannot open $gff3_file: $!\n";
while (<$gff_fh>) {
    chomp;
    next if /^#/;  # Skip header lines
    my @cols = split /\t/;
    next unless $cols[2];
    my ($id) = $cols[8] =~ /ID=([^;]+)/;
    $gff_strand{$id} = $cols[6] if defined $id;
}
close $gff_fh;

# Process SNV file and output results
open my $snv_fh, "<", $snv_file or die "Cannot open $snv_file: $!\n";
while (<$snv_fh>) {
    chomp;
    my @cols = split /\t/;
    my $snv_id = $cols[1];
    
    if ($cols[6] ne 'NA' && $cols[7] ne 'NA') {
        print join("\t", @cols), "\n";
    } elsif (exists $noncds_info{$snv_id}) {
        my ($feature_type, $feature_id, $feature_pos) = @{ $noncds_info{$snv_id} };
        my $strand = exists $gff_strand{$feature_id} ? $gff_strand{$feature_id} : 'NA';
        $cols[6] = $feature_type;
        $cols[7] = $feature_id;
        $cols[8] = $strand;
        $cols[9] = 'Non-protein-coding';
        $cols[10] = 'Non-protein-coding';
        $cols[11] = join(",", $feature_type, $feature_id, $feature_pos);
        print join("\t", @cols), "\n";
    } else {
        print join("\t", @cols), "\n";
    }
}
close $snv_fh;

