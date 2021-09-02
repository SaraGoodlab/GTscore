#!/usr/bin/env perl
use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin/lib";
use Getopt::Long qw(GetOptions);
use File::Temp qw(tempfile);
use GTscore::IO qw(read_fastq sample_files validate_id stage_directory publish_outputs
                   output_handle close_output);
use GTscore::Panel qw(load_panel classify_read haplotype_alleles);
use GTscore::DetailRuns qw(add_detail_run finish_detail_runs);

my ($panel_file, $manifest, $prefix, $input_dir, $output_dir) = ('', '', '', '', '.');
my ($format, $order) = ('fq', 'alphabetical');
my $batch_size = 25000;
my ($full, $print_matched, $print_discarded, $help);
my $usage = "Usage: perl AmpliconReadCounter.pl -p panel.tsv --files samples.tsv\n"
          . "    [--inDir DIR] [--outDir DIR] [--i fq|fastqgz|auto] [--prefix PREFIX]\n"
          . "    [--useFullPrimer] [--alleleOrder original|alphabetical] [--printMatched] [--printDiscarded]\n"
          . "    [--batchSize N] (distinct sequences per batch, default 25000)\n";
GetOptions('p=s' => \$panel_file, 'files=s' => \$manifest, 'prefix=s' => \$prefix,
           'inDir=s' => \$input_dir, 'outDir=s' => \$output_dir, 'i=s' => \$format,
           'useFullPrimer' => \$full, 'alleleOrder=s' => \$order,
           'printMatched' => \$print_matched, 'printDiscarded' => \$print_discarded,
           'batchSize=i' => \$batch_size,
           'help' => \$help) && !@ARGV or die $usage;
if ($help) { print $usage; exit 0; }
die $usage unless length($panel_file) && length($manifest);
die "--batchSize requires a positive integer\n" unless $batch_size > 0;
validate_id($prefix, 'output prefix') if length $prefix;

my $panel = load_panel($panel_file, $full, $order);
my @samples = sample_files($manifest, $input_dir);
my $stage = stage_directory($output_dir);
for my $locus (@{$panel->{loci}}) {
    $locus->{alleles} = haplotype_alleles($locus);
}

my $individual_name = $prefix . 'GTscore_individualSummary.txt';
my $individual = output_handle($stage, $individual_name);
print {$individual} join("\t", 'Sample', 'Total Reads', 'Off-target Reads', 'Primer Only Reads',
    'Primer Probe Reads', 'Off-target Proportion', 'Primer Only Proportion',
    'Primer Probe Proportion', 'Ambiguous Reads', 'Ambiguous Proportion'), "\n";

my (%locus_primer, %locus_matched, %locus_ambiguous);
my (@snp_offsets, @hap_offsets);
my ($spool, $spool_name) = tempfile('counts-XXXXXXXX', DIR => $stage, UNLINK => 1);
binmode $spool, ':raw' or die "Cannot set count spool mode: $!\n";

sub spool_counts {
    my ($loci, $counts) = @_;
    my $start = tell $spool;
    die "Cannot locate count spool: $!\n" if $start < 0;
    for my $locus (@$loci) {
        my $row = $counts->{$locus->{id}} // {};
        print {$spool} join(',', map { $row->{$_} // 0 } @{$locus->{alleles}}), "\n"
            or die "Cannot spool counts: $!\n";
    }
    return $start;
}
for my $entry (@samples) {
    my ($sample, $path) = @$entry;
    my %sequences;
    my (%snp_counts, %hap_counts, %totals, %detail);
    if ($print_matched) {
        $detail{matched} = output_handle($stage, "$prefix${sample}_matchedReads.txt");
        print {$detail{matched}} "Sequence\tCount\n";
    }
    if ($print_discarded) {
        $detail{ambiguous} = output_handle($stage, "$prefix${sample}_ambiguousReads.txt");
        $detail{primer_only} = output_handle($stage, "$prefix${sample}_unmatchedReads.txt");
        $detail{off_target} = $detail{primer_only};
        print {$detail{ambiguous}} "Sequence\tCount\n";
        print {$detail{primer_only}} "Sequence\tCount\n";
    }

    my $count_sequence = sub {
        my ($sequence, $count) = @_;
        my ($category, $loci, $matches, $complete) = classify_read($panel, $sequence);
        $totals{$category} += $count;
        $locus_primer{$loci->[0]} += $count if @$loci == 1;
        if ($category eq 'matched') {
            my ($locus) = @$loci;
            $locus_matched{$locus} += $count;
            for my $hit (@$matches) {
                $snp_counts{$hit->[0]}{$hit->[1]} += $count;
            }
            if ($complete) {
                my $haplotype = join '', map { $_->[1] } @$matches;
                $hap_counts{$locus}{$haplotype} += $count;
            }
        } elsif ($category eq 'ambiguous') {
            $locus_ambiguous{$_} += $count for @$loci;
        }
        return $category;
    };

    my $write_detail = sub {
        my ($sequence, $count, $category) = @_;
        print {$detail{$category}} "$sequence\t$count\n"
            or die "Cannot write $sample $category read details: $!\n";
    };
    my @detail_runs;
    my $flush = sub {
        my ($final) = @_;
        return unless %sequences;
        if (%detail) {
            my $sorted_details = sub {
                my ($emit) = @_;
                for my $sequence (sort keys %sequences) {
                    my $count = $sequences{$sequence};
                    my $category = $count_sequence->($sequence, $count);
                    $emit->($sequence, $count, $category) if exists $detail{$category};
                }
            };
            if ($final && !@detail_runs) {
                $sorted_details->($write_detail);
            } else {
                add_detail_run($stage, \@detail_runs, $sorted_details);
            }
        } else {
            while (my ($sequence, $count) = each %sequences) {
                $count_sequence->($sequence, $count);
            }
        }
        %sequences = ();
    };
    my $total = read_fastq($path, $format, sub {
        ++$sequences{uc($_[1])};
        $flush->(0) if keys(%sequences) >= $batch_size;
    });
    $flush->(1);
    finish_detail_runs($stage, \@detail_runs, $write_detail) if @detail_runs;
    close_output($detail{$_}, "$sample $_ reads")
        for grep { exists $detail{$_} } qw(matched ambiguous primer_only);

    my @counts = map { $totals{$_} // 0 } qw(off_target primer_only matched ambiguous);
    my @proportions = map { $total ? sprintf('%.2f', $_ / $total) : 'NA' } @counts;
    print {$individual} join("\t", $sample, $total, @counts[0..2], @proportions[0..2],
                             $counts[3], $proportions[3]), "\n";

    push @snp_offsets, spool_counts($panel->{snps}, \%snp_counts);
    push @hap_offsets, spool_counts($panel->{loci}, \%hap_counts);
}
close_output($individual, $individual_name);

my $summary_name = $prefix . 'GTscore_locusSummary.txt';
my $summary = output_handle($stage, $summary_name);
print {$summary} "Locus\tPrimer Reads\tPrimer Probe Reads\tPrimer Probe Proportion\tAmbiguous Reads\n";
for my $locus (@{$panel->{loci}}) {
    my $id = $locus->{id};
    my $primer = $locus_primer{$id} // 0;
    my $matched = $locus_matched{$id} // 0;
    my $proportion = $primer ? sprintf('%.2f', $matched / $primer) : 'NA';
    print {$summary} join("\t", $id, $primer, $matched, $proportion, $locus_ambiguous{$id} // 0), "\n";
}
close_output($summary, $summary_name);

sub write_tables {
    my ($kind, $loci, $sample_offsets, $with_correction) = @_;
    my $locus_name = "${prefix}LocusTable_$kind.txt";
    my $read_name = "${prefix}AlleleReads_$kind.txt";
    my $locus_table = output_handle($stage, $locus_name);
    my $read_table = output_handle($stage, $read_name);
    print {$locus_table} "Locus_ID\tploidy\talleles", $with_correction ? "\tcorrectionFactors\n" : "\n";
    print {$read_table} join("\t", '', map { $_->[0] } @samples), "\n";
    my @offsets = @$sample_offsets;
    # Read enough rows per sample to amortize seeks while bounding the transpose buffer.
    my $block_size = int(65536 / @samples);
    $block_size = 1 if $block_size < 1;
    $block_size = 128 if $block_size > 128;
    for (my $start = 0; $start < @$loci; $start += $block_size) {
        my $end = $start + $block_size - 1;
        $end = $#$loci if $end > $#$loci;
        my @columns;
        for my $sample (0..$#samples) {
            seek $spool, $offsets[$sample], 0 or die "Cannot seek count spool: $!\n";
            my @cells;
            for ($start..$end) {
                my $cell = <$spool>;
                die "Incomplete count spool for $samples[$sample][0]\n" unless defined $cell;
                chomp $cell;
                push @cells, $cell;
            }
            $offsets[$sample] = tell $spool;
            push @columns, \@cells;
        }
        for my $i ($start..$end) {
            my $locus = $loci->[$i];
            my @row = ($locus->{id}, $locus->{ploidy}, join(',', @{$locus->{alleles}}));
            push @row, join(',', @{$locus->{correction}}) if $with_correction;
            print {$locus_table} join("\t", @row), "\n";
            print {$read_table} join("\t", $locus->{id}, map { $_->[$i - $start] } @columns), "\n";
        }
    }
    close_output($locus_table, $locus_name);
    close_output($read_table, $read_name);
}

write_tables('singleSNPs', $panel->{snps}, \@snp_offsets, $panel->{correction});
write_tables('haplotypes', $panel->{loci}, \@hap_offsets, 0);
close_output($spool, $spool_name);
unlink $spool_name or die "Cannot remove the count spool: $!\n";
publish_outputs($stage, $output_dir);
print "Counted reads for " . scalar(@samples) . " samples\n";
