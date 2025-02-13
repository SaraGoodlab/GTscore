#!/usr/bin/env perl
use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin/lib";
use Getopt::Long qw(GetOptions);
use GTscore::IO qw(sample_files validate_id stage_directory publish_outputs
                   output_handle close_output);
use GTscore::Panel qw(load_panel classify_read primer_loci);
use GTscore::Counter qw(each_sequence_batch);
use GTscore::DetailRuns qw(add_detail_run finish_detail_runs);

my ($panel_file, $manifest, $prefix, $input_dir, $output_dir) = ('', '', '', '', '.');
my ($format, $match_type) = ('auto', 'primerProbe');
my ($full, $help);
my $batch_size = 25000;
my $usage = "Usage: perl matchReads.pl --panel panel.tsv --samples samples.tsv [--matchType primer|primerProbe]\n"
          . "    [--in-dir DIR] [--out-dir DIR] [--input-format auto|fq|fastqgz (default auto)] [--prefix PREFIX] [--useFullPrimer]\n"
          . "    [--batchSize N] (distinct sequences per batch, default 25000)\n";
GetOptions('p|panel=s' => \$panel_file, 'files|samples=s' => \$manifest, 'prefix=s' => \$prefix,
           'matchType=s' => \$match_type, 'inDir|in-dir=s' => \$input_dir, 'outDir|out-dir=s' => \$output_dir,
           'i|input-format=s' => \$format, 'batchSize=i' => \$batch_size, 'useFullPrimer' => \$full, 'help' => \$help) && !@ARGV or die $usage;
if ($help) { print $usage; exit 0; }
die $usage unless length($panel_file) && length($manifest) && $match_type =~ /\A(?:primer|primerProbe)\z/;
die "--batchSize requires a positive integer\n" unless $batch_size > 0;
validate_id($prefix, 'output prefix') if length $prefix;

my $panel = load_panel($panel_file, $full, 'alphabetical');
my @samples = sample_files($manifest, $input_dir);
my $stage = stage_directory($output_dir);
my $name = "${prefix}matchedReads_${match_type}Aligned.txt";
my $out = output_handle($stage, $name);
print {$out} "Sample\tLocus\tSequence\tCount\n";
for my $entry (sort { $a->[0] cmp $b->[0] } @samples) {
    my ($sample, $path) = @$entry;
    my @runs;
    my $write_match = sub {
        my ($key, $count) = @_;
        my ($locus, $sequence) = split /\0/, $key, 2;
        print {$out} join("\t", $sample, $locus, $sequence, $count), "\n"
            or die "Cannot write $name: $!\n";
    };
    each_sequence_batch($path, $format, $batch_size, sub {
        my ($sequences, $final) = @_;
        my %by_locus;
        for my $sequence (sort keys %$sequences) {
            my @loci;
            if ($match_type eq 'primer') {
                @loci = map { $_->{id} } primer_loci($panel, $sequence);
            } else {
                my $result = classify_read($panel, $sequence);
                @loci = map { $_->[0] } @{$result->{matches}};
            }
            push @{$by_locus{$_}}, $sequence for @loci;
        }
        my $produce = sub {
            my ($emit) = @_;
            for my $locus (sort keys %by_locus) {
                # The NUL keeps the merge ordered by locus, then sequence.
                $emit->("$locus\0$_", $sequences->{$_}, '') for @{$by_locus{$locus}};
            }
        };
        if ($final && !@runs) {
            $produce->($write_match);
        } else {
            add_detail_run($stage, \@runs, $produce);
        }
    });
    finish_detail_runs($stage, \@runs, $write_match) if @runs;
}
close_output($out, $name);
publish_outputs($stage, $output_dir);
