package GTscore::CountTables;

use strict;
use warnings;
use File::Temp qw(tempfile);
use GTscore::IO qw(output_handle close_output);

sub new {
    my ($class, $panel, $stage, $prefix) = @_;
    my ($spool, $spool_name) = tempfile('counts-XXXXXXXX', DIR => $stage, UNLINK => 1);
    binmode $spool, ':raw' or die "Cannot set count spool mode: $!\n";
    my $individual_name = $prefix . 'GTscore_individualSummary.txt';
    my $individual = output_handle($stage, $individual_name);
    print {$individual} join("\t", 'Sample', 'Total Reads', 'Off-target Reads', 'Primer Only Reads',
        'Primer Probe Reads', 'Off-target Proportion', 'Primer Only Proportion',
        'Primer Probe Proportion', 'Ambiguous Reads', 'Ambiguous Proportion'), "\n";
    return bless {
        panel => $panel, stage => $stage, prefix => $prefix,
        individual => $individual, individual_name => $individual_name,
        spool => $spool, spool_name => $spool_name,
        samples => [], snp_offsets => [], hap_offsets => [], locus_counts => {},
    }, $class;
}

sub spool_counts {
    my ($spool, $loci, $counts) = @_;
    my $start = tell $spool;
    die "Cannot locate count spool: $!\n" if $start < 0;
    for my $locus (@$loci) {
        my $row = $counts->{$locus->{id}} // {};
        print {$spool} join(',', map { $row->{$_} // 0 } @{$locus->{alleles}}), "\n"
            or die "Cannot spool counts: $!\n";
    }
    return $start;
}

sub add_sample {
    my ($self, $sample, $result) = @_;
    my ($panel, $spool, $individual) = @$self{qw(panel spool individual)};
    push @{$self->{samples}}, $sample;
    my $total = $result->{total};
    my @counts = map { $result->{categories}{$_} // 0 } qw(off_target primer_only matched ambiguous);
    my @proportions = map { $total ? sprintf('%.2f', $_ / $total) : 'NA' } @counts;
    print {$individual} join("\t", $sample, $total, @counts[0..2], @proportions[0..2],
                             $counts[3], $proportions[3]), "\n";

    while (my ($id, $counts) = each %{$result->{loci}}) {
        $self->{locus_counts}{$id}{$_} += $counts->{$_} for keys %$counts;
    }
    push @{$self->{snp_offsets}}, spool_counts($spool, $panel->{snps}, $result->{snps});
    push @{$self->{hap_offsets}}, spool_counts($spool, $panel->{loci}, $result->{haplotypes});
}

sub write_tables {
    my ($self, $kind, $loci, $sample_offsets, $with_correction) = @_;
    my ($stage, $prefix, $spool, $samples) = @$self{qw(stage prefix spool samples)};
    my $locus_name = "${prefix}LocusTable_$kind.txt";
    my $read_name = "${prefix}AlleleReads_$kind.txt";
    my $locus_table = output_handle($stage, $locus_name);
    my $read_table = output_handle($stage, $read_name);
    print {$locus_table} "Locus_ID\tploidy\talleles", $with_correction ? "\tcorrectionFactors\n" : "\n";
    print {$read_table} join("\t", '', @$samples), "\n";
    my @offsets = @$sample_offsets;
    # Read enough rows per sample to amortize seeks while bounding the transpose buffer.
    my $block_size = int(65536 / @$samples);
    $block_size = 1 if $block_size < 1;
    $block_size = 128 if $block_size > 128;
    for (my $start = 0; $start < @$loci; $start += $block_size) {
        my $end = $start + $block_size - 1;
        $end = $#$loci if $end > $#$loci;
        my @columns;
        for my $sample (0..$#$samples) {
            seek $spool, $offsets[$sample], 0 or die "Cannot seek count spool: $!\n";
            my @cells;
            for ($start..$end) {
                my $cell = <$spool>;
                die "Incomplete count spool for $samples->[$sample]\n" unless defined $cell;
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

sub write {
    my ($self) = @_;
    my ($panel, $stage, $prefix, $spool, $spool_name) = @$self{qw(panel stage prefix spool spool_name)};
    close_output($self->{individual}, $self->{individual_name});

    my $summary_name = $prefix . 'GTscore_locusSummary.txt';
    my $summary = output_handle($stage, $summary_name);
    print {$summary} "Locus\tPrimer Reads\tPrimer Probe Reads\tPrimer Probe Proportion\tAmbiguous Reads\n";
    for my $locus (@{$panel->{loci}}) {
        my $id = $locus->{id};
        my $primer = $self->{locus_counts}{$id}{primer} // 0;
        my $matched = $self->{locus_counts}{$id}{matched} // 0;
        my $proportion = $primer ? sprintf('%.2f', $matched / $primer) : 'NA';
        print {$summary} join("\t", $id, $primer, $matched, $proportion, $self->{locus_counts}{$id}{ambiguous} // 0), "\n";
    }
    close_output($summary, $summary_name);
    $self->write_tables('singleSNPs', $panel->{snps}, $self->{snp_offsets}, $panel->{correction});
    $self->write_tables('haplotypes', $panel->{loci}, $self->{hap_offsets}, 0);
    close_output($spool, $spool_name);
    unlink $spool_name or die "Cannot remove the count spool: $!\n";
}

1;
