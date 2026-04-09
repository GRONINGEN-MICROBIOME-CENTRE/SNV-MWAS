#!/usr/bin/perl
use strict;
use warnings;

# Check input arguments
if (@ARGV != 3) {
    die "Usage: perl vcf2Anno.v1.0.pl <SNV_table> <VCF_file> <GFF3_file>\n";
}

# Read input file names
my ($snv_file, $vcf_file, $gff_file) = @ARGV;

# Hash to store VCF annotation info
my %vcf_annotations;

# Read VCF file
open(VCF, "<", $vcf_file) or die "Cannot open VCF file: $vcf_file\n";
while (<VCF>) {
    chomp;
    next if /^#/;  # Skip header lines
    my @fields = split /\t/;
    my $snv_id = $fields[2];  # Use SNV ID as key
    
    if ($fields[7] =~ /ANN=([^;]+)/) {
        my $annotation = $1;
        my @ann_fields = split /\|/, $annotation;
        my $feature_id = $ann_fields[4] || "NA";
        my $impact_class = $ann_fields[1] || "NA";
        
        $vcf_annotations{$snv_id} = {
            feature_id   => $feature_id,
            impact_class => $impact_class,
            impact_detail => $fields[7]
        };
    } else {
        $vcf_annotations{$snv_id} = {
            feature_id   => "NA",
            impact_class => "NA",
            impact_detail => "NA"
        };
    }
}
close(VCF);

# Hash to store GFF3 feature strand info
my %feature_strand;

# Read GFF3 file
open(GFF, "<", $gff_file) or die "Cannot open GFF3 file: $gff_file\n";
while (<GFF>) {
    chomp;
    my @fields = split /\t/;
    next unless $fields[2] eq "CDS";
    
    if ($fields[8] =~ /ID=([^;]+)/) {
        my $feature_id = $1;
        my $strand = $fields[6];
        $feature_strand{$feature_id} = $strand;
    }
}
close(GFF);

# Process SNV table
open(SNV, "<", $snv_file) or die "Cannot open SNV table: $snv_file\n";
while (<SNV>) {
    chomp;
    my @fields = split /\t/;
    my $snv_id = $fields[1];
    
    my $annotation = $vcf_annotations{$snv_id} || { feature_id => "NA", impact_class => "NA", impact_detail => "NA" };
    my $feature_id = $annotation->{feature_id};
    my $impact_class = $annotation->{impact_class};
    my $impact_detail = $annotation->{impact_detail};
    my $feature_direction = exists $feature_strand{$feature_id} ? $feature_strand{$feature_id} : "NA";
    my $feature_type = ($feature_id eq "NA") ? "NA" : "CDS";
    my $region = ($feature_id eq "NA") ? "NA" : "Protein-coding";
    
    print join("\t", @fields, $feature_type, $feature_id, $feature_direction, $region, $impact_class, $impact_detail), "\n";
}
close(SNV);

