#!/usr/bin/env perl
use strict;
use warnings;

# =============================================================================
# Script: snvInter.v2.0.pl
#
# Description:
#   This script processes an input GFF3 file (gene/feature annotation) and an
#   SNV table file. For each SNV in the SNV file that is NOT located within any
#   feature defined in the GFF3 file, the script finds the two nearest (adjacent)
#   features. For each neighbor, it reports:
#
#       - feature_type (from column 3 of the GFF3),
#       - feature_id (extracted from the attribute field as ID=<feature_id>;),
#       - whether the SNV is upstream or downstream relative to the feature,
#         taking the feature’s strand into account (if upstream, the distance is
#         printed with a negative sign),
#       - and the distance between the SNV and the feature.
#
#   If the SNV falls within a feature, that SNV is skipped.
#
#   When outputting a line (which is based on the original SNV file with 6 columns),
#   eight additional columns are appended (4 columns per neighbor). If only one neighbor
#   exists, the other neighbor’s columns are set to "NA".
#
#   In the output line, if both neighbors are available, the following ordering rules apply:
#       1. If one side is missing (NA), then the non‐NA neighbor info is placed in the left 
#          appended columns.
#       2. Otherwise, if one neighbor’s relative orientation is "upstream" and the other is 
#          "downstream", the upstream neighbor is placed first.
#       3. If both neighbors are of the same orientation (both upstream or both downstream),
#          the one with the shorter (absolute) distance is placed first.
#
# Input files:
#   1. GFF3 annotation file. The 3rd column is feature_type; the last column contains 
#      additional annotation where the feature ID is given as "ID=<feature_id>;" at the start.
#
#   2. SNV table file. No header line, tab-delimited with six columns:
#         chrom, SNV_id, 0, SNV_coordinate (1-based), reference allele, alternative allele.
#
# Output:
#   The original 6 columns of the SNV file plus 8 additional columns:
#         neighbor1: feature_type, feature_id, relation (upstream/downstream), distance,
#         neighbor2: feature_type, feature_id, relation (upstream/downstream), distance.
#
# Usage:
#   snvInter.v2.0.pl <gff3_file> <snv_file>
#
# =============================================================================

# Check for correct number of arguments
if (@ARGV != 2) {
    die "Usage: $0 <gff3_file> <snv_file>\n";
}

my ($gff3_file, $snv_file) = @ARGV;

# -------------------------------
# 1. Read and parse the GFF3 file
# -------------------------------
# We will store features in a hash of arrays keyed by chromosome.
# Each feature is stored as a hash reference containing: start, end, strand, type, and id.
my %features;

open my $gff_fh, '<', $gff3_file or die "Cannot open $gff3_file: $!\n";
while (<$gff_fh>) {
    chomp;
    next if /^#/;  # Skip header or comment lines
    my @cols = split /\t/;
    # GFF3 lines should have at least 9 columns
    next unless @cols >= 9;
    my ($chr, $source, $type, $start, $end, $score, $strand, $phase, $attr) = @cols;
    
    # Extract feature_id from the attribute field.
    # Expected format: "ID=<feature_id>;" at the beginning.
    my $id;
    if ($attr =~ /ID=([^;]+)/) {
        $id = $1;
    } else {
        $id = "NA";
    }
    
    my $feature = {
        start  => $start,
        end    => $end,
        strand => $strand,
        type   => $type,
        id     => $id,
    };
    
    push @{ $features{$chr} }, $feature;
}
close $gff_fh;

# For each chromosome, sort the features by their start coordinate
foreach my $chr (keys %features) {
    my @sorted = sort { $a->{start} <=> $b->{start} } @{ $features{$chr} };
    $features{$chr} = \@sorted;
}

# ---------------------------------------------------
# 2. Process the SNV file and determine adjacent features
# ---------------------------------------------------
open my $snv_fh, '<', $snv_file or die "Cannot open $snv_file: $!\n";
while (<$snv_fh>) {
    chomp;
    my @fields = split /\t/;
    
    # Expecting exactly 6 columns:
    # chrom, SNV_id, 0, SNV_coordinate, reference allele, alternative allele.
    next unless @fields == 6;
    my ($chr, $snv_id, $dummy, $snv_pos, $ref, $alt) = @fields;
    
    # If there are no features for this chromosome, output SNV with NA for neighbors.
    if (not exists $features{$chr}) {
        print join("\t", $chr, $snv_id, $dummy, $snv_pos, $ref, $alt,
                   "NA","NA","NA","NA", "NA","NA","NA","NA"), "\n";
        next;
    }
    
    my $chr_features = $features{$chr};
    my $inside_feature = 0;  # Flag to check if SNV is inside any feature
    
    # Check if SNV is located within any feature region.
    foreach my $feat (@$chr_features) {
        if ($snv_pos >= $feat->{start} && $snv_pos <= $feat->{end}) {
            $inside_feature = 1;
            last;
        }
    }
    # If SNV is inside a feature, skip output.
    next if $inside_feature;
    
    # -------------------------------------------------
    # Find the immediate left and right neighboring features
    # -------------------------------------------------
    my $left_feat;
    my $right_feat;
    
    # For left neighbor: choose the feature with the greatest end that is less than SNV position.
    foreach my $feat (@$chr_features) {
        if ($feat->{end} < $snv_pos) {
            if (not defined $left_feat or $feat->{end} > $left_feat->{end}) {
                $left_feat = $feat;
            }
        }
    }
    
    # For right neighbor: choose the feature with the smallest start that is greater than SNV position.
    foreach my $feat (@$chr_features) {
        if ($feat->{start} > $snv_pos) {
            if (not defined $right_feat or $feat->{start} < $right_feat->{start}) {
                $right_feat = $feat;
            }
        }
    }
    
    # -------------------------------------------------
    # For each neighbor, compute the relative relation and distance.
    # The distance is measured from the SNV to the nearest feature boundary.
    # Additionally, if the SNV is "upstream" relative to a feature, the distance
    # is reported with a negative sign.
    #
    # For a feature on the '+' strand:
    #     if SNV < feature start --> SNV is upstream; distance = feature_start - SNV (printed as negative)
    #     if SNV > feature end   --> SNV is downstream; distance = SNV - feature_end (positive)
    #
    # For a feature on the '-' strand:
    #     if SNV < feature start --> SNV is downstream; distance = feature_start - SNV (positive)
    #     if SNV > feature end   --> SNV is upstream; distance = SNV - feature_end (printed as negative)
    # -------------------------------------------------
    my @candidate_neighbors;  # This will hold neighbor info hashrefs.
    
    if ($left_feat) {
        # SNV is to the right of left feature, so SNV > left_feat->{end}
        my $dist = $snv_pos - $left_feat->{end};
        my $relation;
        if ($left_feat->{strand} eq '+') {
            $relation = 'downstream';
        } elsif ($left_feat->{strand} eq '-') {
            $relation = 'upstream';
        } else {
            $relation = 'NA';
        }
        # If the relation is upstream, output distance as negative.
        $dist = -$dist if $relation eq 'upstream';
        push @candidate_neighbors, {
            type     => $left_feat->{type},
            id       => $left_feat->{id},
            relation => $relation,
            distance => $dist,
        };
    }
    
    if ($right_feat) {
        # SNV is to the left of right feature, so SNV < right_feat->{start}
        my $dist = $right_feat->{start} - $snv_pos;
        my $relation;
        if ($right_feat->{strand} eq '+') {
            $relation = 'upstream';
        } elsif ($right_feat->{strand} eq '-') {
            $relation = 'downstream';
        } else {
            $relation = 'NA';
        }
        $dist = -$dist if $relation eq 'upstream';
        push @candidate_neighbors, {
            type     => $right_feat->{type},
            id       => $right_feat->{id},
            relation => $relation,
            distance => $dist,
        };
    }
    
    # -------------------------------------------------
    # Determine the final order of neighbor outputs.
    #
    # Ordering rules:
    #   (1) If only one neighbor exists, output its info in the left appended columns and NA for the other.
    #   (2) If both neighbors exist and one of them has a "upstream" relation while the other is "downstream",
    #       then the upstream neighbor is output first.
    #   (3) If both neighbors have the same relation (both upstream or both downstream),
    #       then the neighbor with the shorter absolute distance (i.e. closer) is output first.
    # -------------------------------------------------
    my @ordered_neighbors;
    if (scalar(@candidate_neighbors) == 0) {
        # No neighbors found; fill both with NAs.
        @ordered_neighbors = (
            { type => 'NA', id => 'NA', relation => 'NA', distance => 'NA' },
            { type => 'NA', id => 'NA', relation => 'NA', distance => 'NA' }
        );
    }
    elsif (scalar(@candidate_neighbors) == 1) {
        # Only one neighbor available.
        @ordered_neighbors = (
            $candidate_neighbors[0],
            { type => 'NA', id => 'NA', relation => 'NA', distance => 'NA' }
        );
    }
    else {
        # Two neighbors available. Check if their relative relations differ.
        if ($candidate_neighbors[0]{relation} ne $candidate_neighbors[1]{relation}) {
            # Place the neighbor with relation "upstream" on the left.
            if ($candidate_neighbors[0]{relation} eq 'upstream') {
                @ordered_neighbors = ($candidate_neighbors[0], $candidate_neighbors[1]);
            } else {
                @ordered_neighbors = ($candidate_neighbors[1], $candidate_neighbors[0]);
            }
        } else {
            # Both neighbors are either upstream or both downstream.
            # Order by absolute distance (closer neighbor comes first).
            if (abs($candidate_neighbors[0]{distance}) <= abs($candidate_neighbors[1]{distance})) {
                @ordered_neighbors = ($candidate_neighbors[0], $candidate_neighbors[1]);
            } else {
                @ordered_neighbors = ($candidate_neighbors[1], $candidate_neighbors[0]);
            }
        }
    }
    
    # -------------------------------------------------
    # Print the output line:
    # Original SNV columns (6 columns) plus the 8 neighbor columns.
    # Order: neighbor1's info (feature_type, feature_id, relation, distance) then neighbor2's info.
    # -------------------------------------------------
    print join("\t",
        $chr, $snv_id, $dummy, $snv_pos, $ref, $alt,
        $ordered_neighbors[0]{type}, $ordered_neighbors[0]{id}, $ordered_neighbors[0]{relation}, $ordered_neighbors[0]{distance},
        $ordered_neighbors[1]{type}, $ordered_neighbors[1]{id}, $ordered_neighbors[1]{relation}, $ordered_neighbors[1]{distance}
    ), "\n";
}
close $snv_fh;

# =============================================================================
# End of script.
# =============================================================================

