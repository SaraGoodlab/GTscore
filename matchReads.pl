#!/usr/bin/env perl
use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin/lib";
use Getopt::Long qw(GetOptions);
use GTscore::IO qw(read_fastq sample_files validate_id stage_directory publish_outputs
                   output_handle close_output);
use GTscore::Panel qw(load_panel classify_read primer_loci);

my ($panel_file, $manifest, $prefix, $input_dir, $output_dir) = ('', '', '', '', '.');
my ($format, $match_type) = ('fq', 'primerProbe');
my ($full, $help);
my $usage = "Usage: perl matchReads.pl -p panel.tsv --files samples.tsv [--matchType primer|primerProbe]\n"
          . "    [--inDir DIR] [--outDir DIR] [--i fq|fastqgz|auto] [--prefix PREFIX] [--useFullPrimer]\n";
GetOptions('p=s' => \$panel_file, 'files=s' => \$manifest, 'prefix=s' => \$prefix,
           'matchType=s' => \$match_type, 'inDir=s' => \$input_dir, 'outDir=s' => \$output_dir,
           'i=s' => \$format, 'useFullPrimer' => \$full, 'help' => \$help) && !@ARGV or die $usage;
if ($help) { print $usage; exit 0; }
die $usage unless length($panel_file) && length($manifest) && $match_type =~ /\A(?:primer|primerProbe)\z/;
validate_id($prefix, 'output prefix') if length $prefix;

my $panel = load_panel($panel_file, $full, 'alphabetical');
my @samples = sample_files($manifest, $input_dir);
my $stage = stage_directory($output_dir);
my $name = "${prefix}matchedReads_${match_type}Aligned.txt";
my $out = output_handle($stage, $name);
print {$out} "Sample\tLocus\tSequence\tCount\n";
for my $entry (sort { $a->[0] cmp $b->[0] } @samples) {
    my ($sample, $path) = @$entry;
    my %sequences;
    read_fastq($path, $format, sub { ++$sequences{uc($_[1])}; });
    my %by_locus;
    for my $sequence (keys %sequences) {
        my @loci;
        if ($match_type eq 'primer') {
            @loci = map { $_->{id} } primer_loci($panel, $sequence);
        } else {
            my ($category, undef, $hits) = classify_read($panel, $sequence);
            @loci = map { $_->[0] } @$hits if $category eq 'matched';
        }
        $by_locus{$_}{$sequence} = $sequences{$sequence} for @loci;
    }
    for my $locus (sort keys %by_locus) {
        for my $sequence (sort keys %{$by_locus{$locus}}) {
            print {$out} join("\t", $sample, $locus, $sequence, $by_locus{$locus}{$sequence}), "\n";
        }
    }
}
close_output($out, $name);
publish_outputs($stage, $output_dir);
