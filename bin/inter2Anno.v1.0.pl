#!/usr/bin/perl
use strict;
use warnings;

# Check if the correct number of arguments is provided
if (@ARGV != 3) {
    die "Usage: perl inter2Anno.v1.0.pl <SNV_file> <Intergenic_SNV_file> <GFF3_file>\n";
}

# Read input files
my ($snv_file, $intergenic_file, $gff3_file) = @ARGV;

# Hash to store intergenic SNV annotations
my %intergenic_info;

# Read the intergenic SNV file
open(INTER, "<", $intergenic_file) or die "Cannot open $intergenic_file: $!";
while (<INTER>) {
    chomp;
    my @cols = split /\t/;
    my $snv_id = $cols[1];
    $intergenic_info{$snv_id} = {
        feature_type1 => $cols[6],
        feature_id1 => $cols[7],
        direction1 => $cols[8],
        distance1 => $cols[9],
        feature_type2 => $cols[10],
        feature_id2 => $cols[11],
        direction2 => $cols[12],
        distance2 => $cols[13],
    };
}
close INTER;

# Hash to store feature strand direction from GFF3
my %gff3_strand;

# Read the GFF3 file
open(GFF, "<", $gff3_file) or die "Cannot open $gff3_file: $!";
while (<GFF>) {
    chomp;
    next if /^#/; # Skip comments
    my @cols = split /\t/;
    my $feature_type = $cols[2];
    my $strand = $cols[6];
    if ($cols[8] =~ /ID=([^;]+)/) {
        my $feature_id = $1;
        $gff3_strand{$feature_id} = $strand;
    }
}
close GFF;

# Read and process the SNV file
open(SNV, "<", $snv_file) or die "Cannot open $snv_file: $!";
while (<SNV>) {
    chomp;
    my @cols = split /\t/;
    my $snv_id = $cols[1];
    
    # If feature type and ID are not NA, output as is
    if ($cols[6] ne "NA" && $cols[7] ne "NA") {
        print join("\t", @cols), "\n";
    } else {
        # Check intergenic SNV info
        if (exists $intergenic_info{$snv_id}) {
            my $info = $intergenic_info{$snv_id};
            my $strand = exists $gff3_strand{$info->{feature_id1}} ? $gff3_strand{$info->{feature_id1}} : "NA";
            
            # Update columns 7-12
            $cols[6] = $info->{feature_type1};
            $cols[7] = $info->{feature_id1};
            $cols[8] = $strand;
            $cols[9] = "Non-protein-coding";
            $cols[10] = "Non-protein-coding";
            $cols[11] = "$info->{feature_type1},$info->{feature_id1},$info->{direction1},$info->{distance1}|$info->{feature_type2},$info->{feature_id2},$info->{direction2},$info->{distance2}";
        }
        print join("\t", @cols), "\n";
    }
}
close SNV;

