#!/usr/bin/perl -w
use strict;
use File::Basename;
use File::Path;
use Getopt::Long;

# Parse command line arguments
my $output_dir = "combined_contigs";
my $extension = "fna";
my $output_suffix = "_combined.fasta";
my $help = 0;

GetOptions(
    "output_dir=s" => \$output_dir,
    "extension=s" => \$extension,
    "output_suffix=s" => \$output_suffix,
    "help|h" => \$help
);

# Display help message
if ($help || @ARGV == 0) {
    print "Usage: $0 [options] <input_files>\n";
    print "Options:\n";
    print "  --output_dir <dir>    Output directory (default: combined_contigs)\n";
    print "  --extension <ext>     File extension to remove (default: fna)\n";
    print "  --output_suffix <suffix> Output file suffix (default: _combined.fasta)\n";
    print "  --help, -h            Show this help message\n";
    print "\n";
    print "Examples:\n";
    print "  $0 *.fasta\n";
    print "  $0 --output_dir results --extension fasta *.fasta\n";
    print "  $0 --output_dir output *.fna *.fa\n";
    print "  $0 --output_suffix _merged.fa *.fasta\n";
    print "  $0 --output_dir results --output_suffix .combined *.fna\n";
    exit(0);
}

# Create output directory if it doesn't exist
unless (-d $output_dir) {
    mkpath($output_dir) or die "Error creating output directory $output_dir: $!\n";
}

# Process each input file
foreach my $input_file (@ARGV) {
    # Check if file exists
    unless (-f $input_file) {
        warn "Warning: File $input_file does not exist, skipping...\n";
        next;
    }
    
    # Get basename and create output filename
    my $basename = basename($input_file, ".$extension");
    my $output_file = "$output_dir/${basename}$output_suffix";
    
    print "Processing: $input_file -> $output_file\n";
    
    # Open input file
    open(IN0, $input_file) || die "Error opening $input_file: $!\n";
    
    # Open output file
    open(OUT, ">$output_file") || die "Error creating output file $output_file: $!\n";
    
    # Write new FASTA header
    print OUT ">$basename\n";
    
    # Skip first sequence header
    <IN0>;
    
    # Process sequences
    while (<IN0>) {
        chomp;
        if ($_ =~ m/^>(.*)/) {
            # Skip sequence headers
            next;
        } else {
            # Print sequence content without newline
            print OUT $_;
        }
    }
    
    # Add final newline
    print OUT "\n";
    
    # Close files
    close(IN0);
    close(OUT);
    
    print "Completed: $output_file\n";
}

print "\nAll files processed successfully!\n";
print "Output directory: $output_dir\n";
exit(0);
