package GTscore::Counter;

use strict;
use warnings;
use Exporter 'import';
use GTscore::IO qw(read_fastq output_handle close_output);
use GTscore::Panel qw(classify_read);
use GTscore::DetailRuns qw(add_detail_run finish_detail_runs);

our @EXPORT_OK = qw(count_sample each_sequence_batch);

sub each_sequence_batch {
    my ($path, $format, $batch_size, $consume) = @_;
    my %sequences;
    my $total = read_fastq($path, $format, sub {
        ++$sequences{uc($_[1])};
        if (keys(%sequences) >= $batch_size) {
            $consume->(\%sequences, 0);
            %sequences = ();
        }
    });
    $consume->(\%sequences, 1) if %sequences;
    return $total;
}

sub count_sample {
    my ($panel, $path, $options, $dir, $stem) = @_;
    my ($format, $batch_size, $detail_names) = @$options{qw(format batch_size details)};
    my (%snp_counts, %hap_counts, %totals, %detail, %locus_counts);
    for my $category (keys %$detail_names) {
        $detail{$category} = output_handle($dir, $stem . $detail_names->{$category});
        print {$detail{$category}} "Sequence\tCount\n";
    }
    $detail{off_target} = $detail{primer_only} if exists $detail{primer_only};

    my $count_sequence = sub {
        my ($sequence, $count) = @_;
        my $result = classify_read($panel, $sequence);
        my ($category, $loci, $matches, $complete) = @$result{qw(category loci matches complete)};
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
            or die "Cannot write $path $category read details: $!\n";
    };
    my @detail_runs;
    my $flush = sub {
        my ($sequences, $final) = @_;
        if (%detail) {
            my $sorted_details = sub {
                my ($emit) = @_;
                for my $sequence (sort keys %$sequences) {
                    my $count = $sequences->{$sequence};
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
            while (my ($sequence, $count) = each %$sequences) {
                $count_sequence->($sequence, $count);
            }
        }
    };
    my $total = each_sequence_batch($path, $format, $batch_size, $flush);
    finish_detail_runs($dir, \@detail_runs, $write_detail) if @detail_runs;
    close_output($detail{$_}, "$path $_ reads") for keys %$detail_names;
    return { total => $total, categories => \%totals, loci => \%locus_counts,
             snps => \%snp_counts, haplotypes => \%hap_counts };
}

1;
