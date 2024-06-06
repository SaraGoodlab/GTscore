#!/usr/bin/env perl
use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin/lib";
use Getopt::Long qw(GetOptions);
use Digest::SHA qw(sha256_hex);
use File::Copy qw(copy);
use File::Spec;
use File::Temp qw(tempdir tempfile);
use File::Path qw(remove_tree);
use JSON::PP qw(encode_json);
use GTscore::IO qw(read_fastq sample_files validate_id stage_directory publish_outputs
                   output_handle close_output);
use GTscore::Panel qw(load_panel classify_read haplotype_alleles);
use GTscore::DetailRuns qw(add_detail_run finish_detail_runs);
use GTscore::SampleJobs qw(file_digest file_stamp run_sample_jobs read_sample_result);

my ($panel_file, $manifest, $prefix, $input_dir, $output_dir) = ('', '', '', '', '.');
my ($format, $order) = ('fq', 'alphabetical');
my $batch_size = 25000;
my ($workers, $retries, $sequence_budget, $checkpoint_dir) = (1, 0, 0, '');
my ($full, $print_matched, $print_discarded, $input_digests, $help);
my $usage = "Usage: perl AmpliconReadCounter.pl -p panel.tsv --files samples.tsv\n"
          . "    [--inDir DIR] [--outDir DIR] [--i fq|fastqgz|auto] [--prefix PREFIX]\n"
          . "    [--useFullPrimer] [--alleleOrder original|alphabetical] [--printMatched] [--printDiscarded]\n"
          . "    [--batchSize N] (distinct sequences per batch per worker, default 25000)\n"
          . "    [--workers N] [--checkpointDir DIR] [--retries N] (defaults: 1 worker, 0 retries)\n"
          . "    [--sequenceBudget N] (distinct sequences across workers, 0 disables the limit)\n"
          . "    [--inputDigests] (write FASTQ SHA-256 digests for provenance)\n";
GetOptions('p=s' => \$panel_file, 'files=s' => \$manifest, 'prefix=s' => \$prefix,
           'inDir=s' => \$input_dir, 'outDir=s' => \$output_dir, 'i=s' => \$format,
           'useFullPrimer' => \$full, 'alleleOrder=s' => \$order,
           'printMatched' => \$print_matched, 'printDiscarded' => \$print_discarded,
           'batchSize=i' => \$batch_size,
           'workers=i' => \$workers, 'checkpointDir=s' => \$checkpoint_dir, 'retries=i' => \$retries,
           'sequenceBudget=i' => \$sequence_budget,
           'inputDigests' => \$input_digests,
           'help' => \$help) && !@ARGV or die $usage;
if ($help) { print $usage; exit 0; }
die $usage unless length($panel_file) && length($manifest);
die "--batchSize requires a positive integer\n" unless $batch_size > 0;
die "--workers requires a positive integer\n" unless $workers > 0;
die "--retries requires a nonnegative integer\n" unless $retries >= 0;
die "--sequenceBudget requires a nonnegative integer\n" unless $sequence_budget >= 0;
validate_id($prefix, 'output prefix') if length $prefix;

my ($panel_digest, $panel_stamp) = length($checkpoint_dir) ? file_digest($panel_file) : ();
my $panel = load_panel($panel_file, $full, $order);
die "Input changed while loading $panel_file\n"
    if defined($panel_stamp) && file_stamp($panel_file) ne $panel_stamp;
my @samples = sample_files($manifest, $input_dir);
if ($sequence_budget) {
    $batch_size = $sequence_budget if $sequence_budget < $batch_size;
    my $worker_limit = int($sequence_budget / $batch_size);
    $workers = $worker_limit if $workers > $worker_limit;
    my $active_workers = $workers < @samples ? $workers : scalar @samples;
    print "Sequence budget allows $active_workers workers with batches of up to $batch_size sequences\n";
}
my $stage = stage_directory($output_dir);
for my $locus (@{$panel->{loci}}) {
    $locus->{alleles} = haplotype_alleles($locus);
}

my %detail_names = (
    $print_matched ? (matched => 'matchedReads.txt') : (),
    $print_discarded ? (ambiguous => 'ambiguousReads.txt', primer_only => 'unmatchedReads.txt') : (),
);

sub count_sample {
    my ($sample, $path, $dir, $stem) = @_;
    my %sequences;
    my (%snp_counts, %hap_counts, %totals, %detail, %locus_counts);
    for my $category (keys %detail_names) {
        $detail{$category} = output_handle($dir, $stem . $detail_names{$category});
        print {$detail{$category}} "Sequence\tCount\n";
    }
    $detail{off_target} = $detail{primer_only} if $print_discarded;

    my $count_sequence = sub {
        my ($sequence, $count) = @_;
        my ($category, $loci, $matches, $complete) = classify_read($panel, $sequence);
        $totals{$category} += $count;
        $locus_counts{$loci->[0]}{primer} += $count if @$loci == 1;
        if ($category eq 'matched') {
            my ($locus) = @$loci;
            $locus_counts{$locus}{matched} += $count;
            for my $hit (@$matches) {
                $snp_counts{$hit->[0]}{$hit->[1]} += $count;
            }
            if ($complete) {
                my $haplotype = join '', map { $_->[1] } @$matches;
                $hap_counts{$locus}{$haplotype} += $count;
            }
        } elsif ($category eq 'ambiguous') {
            $locus_counts{$_}{ambiguous} += $count for @$loci;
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
                add_detail_run($dir, \@detail_runs, $sorted_details);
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
    finish_detail_runs($dir, \@detail_runs, $write_detail) if @detail_runs;
    close_output($detail{$_}, "$sample $_ reads") for keys %detail_names;
    return { total => $total, categories => \%totals, loci => \%locus_counts,
             snps => \%snp_counts, haplotypes => \%hap_counts };
}

my ($work, @results, @digests);
if ($workers > 1 || $retries || length($checkpoint_dir) || $input_digests) {
    my $signature;
    if (length $checkpoint_dir) {
        my @implementation = ($0, map { $INC{$_} } sort grep { m{^GTscore/} } keys %INC);
        my @code = map { scalar file_digest($_) } @implementation;
        $signature = sha256_hex(encode_json([
            $panel_digest, @code, "$^V", $batch_size, $order,
            map { $_ ? 1 : 0 } ($full, $print_matched, $print_discarded),
        ]));
    }
    $work = tempdir('sample-jobs-XXXXXXXX', DIR => $stage);
    @results = run_sample_jobs(\@samples, {
        workers => $workers, retries => $retries, work => $work, cache => $checkpoint_dir,
        format => $format, signature => $signature, digests => $input_digests ? \@digests : undef,
    }, \&count_sample);
}

my $individual_name = $prefix . 'GTscore_individualSummary.txt';
my $individual = output_handle($stage, $individual_name);
print {$individual} join("\t", 'Sample', 'Total Reads', 'Off-target Reads', 'Primer Only Reads',
    'Primer Probe Reads', 'Off-target Proportion', 'Primer Only Proportion',
    'Primer Probe Proportion', 'Ambiguous Reads', 'Ambiguous Proportion'), "\n";

my %locus_counts;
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

for my $i (0..$#samples) {
    my ($sample, $path) = @{$samples[$i]};
    my $stem = "$prefix${sample}_";
    my $result;
    if (@results) {
        $result = read_sample_result($results[$i]);
        for my $name (values %detail_names) {
            my $from = File::Spec->catfile($results[$i], $name);
            my $to = File::Spec->catfile($stage, $stem . $name);
            copy($from, $to) or die "Cannot copy $from to $to: $!\n";
        }
    } else {
        $result = count_sample($sample, $path, $stage, $stem);
    }
    my $total = $result->{total};
    my @counts = map { $result->{categories}{$_} // 0 } qw(off_target primer_only matched ambiguous);
    my @proportions = map { $total ? sprintf('%.2f', $_ / $total) : 'NA' } @counts;
    print {$individual} join("\t", $sample, $total, @counts[0..2], @proportions[0..2],
                             $counts[3], $proportions[3]), "\n";

    while (my ($id, $counts) = each %{$result->{loci}}) {
        $locus_counts{$id}{$_} += $counts->{$_} for keys %$counts;
    }
    push @snp_offsets, spool_counts($panel->{snps}, $result->{snps});
    push @hap_offsets, spool_counts($panel->{loci}, $result->{haplotypes});
}
close_output($individual, $individual_name);

my $summary_name = $prefix . 'GTscore_locusSummary.txt';
my $summary = output_handle($stage, $summary_name);
print {$summary} "Locus\tPrimer Reads\tPrimer Probe Reads\tPrimer Probe Proportion\tAmbiguous Reads\n";
for my $locus (@{$panel->{loci}}) {
    my $id = $locus->{id};
    my $primer = $locus_counts{$id}{primer} // 0;
    my $matched = $locus_counts{$id}{matched} // 0;
    my $proportion = $primer ? sprintf('%.2f', $matched / $primer) : 'NA';
    print {$summary} join("\t", $id, $primer, $matched, $proportion, $locus_counts{$id}{ambiguous} // 0), "\n";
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
remove_tree($work) if defined $work;
if ($input_digests) {
    my $name = $prefix . 'FASTQ_inputDigests.bin';
    my $fh = output_handle($stage, $name);
    # Count followed by sample, absolute path and SHA-256 triples in manifest order.
    print {$fh} scalar(@digests), "\0" or die "Cannot write $name: $!\n";
    for my $input (@digests) {
        print {$fh} join("\0", @$input), "\0" or die "Cannot write $name: $!\n";
    }
    close_output($fh, $name);
}
publish_outputs($stage, $output_dir);
print "Counted reads for " . scalar(@samples) . " samples\n";
