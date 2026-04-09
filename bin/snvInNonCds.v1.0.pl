#!/usr/bin/perl
use strict;
use warnings;

# Check for correct number of arguments
die "Usage: $0 <gff3_file> <snv_file>\n" unless @ARGV == 2;

my ($gff3_file, $snv_file) = @ARGV;

# Hash to store GFF3 annotations
my %annotations;

# Read GFF3 file
open my $gff_fh, '<', $gff3_file or die "Cannot open $gff3_file: $!\n";
while (<$gff_fh>) {
    chomp;
    next if /^#/; # Skip comment lines
    my @fields = split /\t/;
    next unless @fields >= 9; # Ensure valid GFF3 format
    
    my ($chr, $source, $feature, $start, $end, $score, $strand, $phase, $attributes) = @fields;
    
    # Extract feature ID from attributes
    my ($id) = $attributes =~ /ID=([^;]+)/;
    next unless defined $id;
    
    # Store feature details
    push @{$annotations{$chr}}, {
        start => $start,
        end   => $end,
        strand => $strand,
        feature => $feature,
        id => $id
    };
}
close $gff_fh;

# Read SNV file and check positions
open my $snv_fh, '<', $snv_file or die "Cannot open $snv_file: $!\n";
while (<$snv_fh>) {
    chomp;
    my @fields = split /\t/;
    next unless @fields >= 6;
    
    my ($chr, $snv_id, $num, $pos, $ref, $alt) = @fields;
    my ($feature_type, $feature_id, $relative_pos) = ('NA', 'NA', 'NA');
    
    if (exists $annotations{$chr}) {
        foreach my $region (@{$annotations{$chr}}) {
            if ($pos >= $region->{start} && $pos <= $region->{end}) {
                $feature_type = $region->{feature};
                $feature_id = $region->{id};
                
                # Calculate relative position based on strand
                if ($region->{strand} eq '+') {
                    $relative_pos = $pos - $region->{start} + 1;
                } else {
                    $relative_pos = $region->{end} - $pos + 1;
                }
                last; # Stop once the first matching region is found
            }
        }
    }
    
    print join("\t", @fields, $feature_type, $feature_id, $relative_pos), "\n";
}
close $snv_fh;

