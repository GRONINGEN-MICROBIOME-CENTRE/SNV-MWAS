#!/usr/bin/perl -w
use strict;

open(IN0, $ARGV[0]) or die $!;

while (<IN0>){
	chomp;
	my @line = split /\t/;

	if($line[2] eq 'CDS'){
		print "$line[0]\t$line[1]\tgene\t$line[3]\t$line[4]\t$line[5]\t$line[6]\t$line[7]\t$line[8]\n";
	
		my $transcript_field = $line[8] =~ s/ID\=(.*?)\;/ID\=$1_mRNA\;Parent\=$1\;/r;
		$transcript_field = $transcript_field =~ s/locus_tag\=(.*?)\;/locus_tag\=$1_mRNA\;/r;
		print "$line[0]\t$line[1]\tmRNA\t$line[3]\t$line[4]\t$line[5]\t$line[6]\t$line[7]\t$transcript_field\n";
	
		my $CDS_field = $line[8] =~ s/ID\=(.*?)\;/ID\=$1_CDS\;Parent\=$1_mRNA\;/r;
		$CDS_field = $CDS_field =~ s/locus_tag\=(.*?)\;/locus_tag\=$1_CDS\;/r;
		print "$line[0]\t$line[1]\tCDS\t$line[3]\t$line[4]\t$line[5]\t$line[6]\t$line[7]\t$CDS_field\n";
	}elsif($line[2] eq 'rRNA'){
		print "$line[0]\t$line[1]\tgene\t$line[3]\t$line[4]\t$line[5]\t$line[6]\t$line[7]\t$line[8]\n";

		my $transcript_field = $line[8] =~ s/ID\=(.*?)\;/ID\=$1_rRNA\;Parent\=$1\;/r;
		$transcript_field = $transcript_field =~ s/locus_tag\=(.*?)\;/locus_tag\=$1_rRNA\;/r;
		print "$line[0]\t$line[1]\trRNA\t$line[3]\t$line[4]\t$line[5]\t$line[6]\t$line[7]\t$transcript_field\n";
	}elsif($line[2] eq 'tRNA'){
		print "$line[0]\t$line[1]\tgene\t$line[3]\t$line[4]\t$line[5]\t$line[6]\t$line[7]\t$line[8]\n";

		my $transcript_field = $line[8] =~ s/ID\=(.*?)\;/ID\=$1_tRNA\;Parent\=$1\;/r;
		$transcript_field = $transcript_field =~ s/locus_tag\=(.*?)\;/locus_tag\=$1_tRNA\;/r;
		print "$line[0]\t$line[1]\ttRNA\t$line[3]\t$line[4]\t$line[5]\t$line[6]\t$line[7]\t$transcript_field\n";
	}elsif($line[2] eq 'tmRNA'){
		print "$line[0]\t$line[1]\tgene\t$line[3]\t$line[4]\t$line[5]\t$line[6]\t$line[7]\t$line[8]\n";

		my $transcript_field = $line[8] =~ s/ID\=(.*?)\;/ID\=$1_tmRNA\;Parent\=$1\;/r;
		$transcript_field = $transcript_field =~ s/locus_tag\=(.*?)\;/locus_tag\=$1_tmRNA\;/r;
		print "$line[0]\t$line[1]\ttmRNA\t$line[3]\t$line[4]\t$line[5]\t$line[6]\t$line[7]\t$transcript_field\n";

#		my $CDS_field = $line[8] =~ s/ID\=(.*?)\;/ID\=$1_tmRNA\;Parent\=$1_tmRNA\;/r;
#		$CDS_field = $CDS_field =~ s/locus_tag\=(.*?)\;/locus_tag\=$1_tmRNA\;/r;
#		print "$line[0]\t$line[1]\tCDS\t$line[3]\t$line[4]\t$line[5]\t$line[6]\t$line[7]\t$CDS_field\n";
	}elsif($line[2] =~ /CRISPR/){
		next;
	}
}
close IN0;

