package GTscore::Panel;

use strict;
use warnings;
use Exporter 'import';
use GTscore::IO qw(open_input read_line validate_id);

our @EXPORT_OK = qw(load_panel classify_read primer_loci haplotype_alleles);

sub compile_probe {
    my ($probe, $where) = @_;
    my @tokens;
    while ($probe =~ /\G(\[[ACGTRYSWKMBDHVN]+\]|[ACGTRYSWKMBDHVN])([?+*]|\{\d+(?:,\d*)?\})?/gc) {
        my ($base, $quantifier) = ($1, $2 // '');
        $base =~ tr/ACGTRYSWKMBDHVN/TGCAYRSWMKVHDBN/;
        push @tokens, $base . $quantifier;
    }
    die "Invalid probe in $where: $probe\n"
        unless @tokens && (pos($probe) // 0) == length($probe);
    my $reverse = join '', reverse @tokens;
    my $pattern = eval { qr/(?:$probe)|(?:$reverse)/ };
    die "Invalid or empty-matching probe in $where: $probe\n"
        if !defined($pattern) || '' =~ $pattern;
    return $pattern;
}

sub load_panel {
    my ($file, $full_primer, $allele_order) = @_;
    die "Allele order must be alphabetical or original\n"
        unless $allele_order eq 'alphabetical' || $allele_order eq 'original';
    my $fh = open_input($file);
    my $header = read_line($fh);
    die "Missing panel header in $file\n" unless defined $header;
    my @header = split /\t/, $header, -1;
    my $has_correction = @header == 10;
    $header[0] = 'Locus' if @header && lc($header[0]) eq 'locus_id';
    my $expected = join "\t", qw(Locus Ploidy SNPpos Allele1 Allele2 Probe1 Probe2 Primer);
    die "Expected $expected and optionally two correction columns in $file\n"
        unless (@header == 8 || $has_correction) && lc(join("\t", @header[0..7])) eq lc($expected);

    my (@snps, @loci, %locus_for, %snp_at, %patterns);
    my $min_primer_length;
    while (defined(my $line = read_line($fh))) {
        next unless length $line;
        my $where = "$file line $.";
        my @fields = split /\t/, $line, -1;
        die "Expected " . scalar(@header) . " columns in $where\n" unless @fields == @header;
        my ($id, $ploidy, $pos, $a, $b, $p1, $p2, $primer, @correction) = @fields;
        validate_id($id, $where);
        die "Invalid ploidy, position or primer in $where\n"
            unless $ploidy =~ /^\d+$/ && $ploidy > 0 && $pos =~ /^\d+$/ && $primer =~ /^[ACGT]+$/i;
        die "A SNP must have two distinct, nonempty allele labels in $where\n"
            if $a eq $b || $a !~ /^[^,\s]+$/ || $b !~ /^[^,\s]+$/;
        die "Invalid correction factor in $where\n"
            if grep { !/^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$/ } @correction;

        ($primer, $p1, $p2) = map { uc $_ } ($primer, $p1, $p2);
        my $locus = $locus_for{$id};
        if (!$locus) {
            $locus = { id => $id, ploidy => 0 + $ploidy, primer => $primer, snps => [] };
            $locus_for{$id} = $locus;
            push @loci, $locus;
        }
        die "Conflicting ploidy or primer for $id in $where\n"
            if $locus->{ploidy} != $ploidy || $locus->{primer} ne $primer;
        my $snp_id = "${id}_$pos";
        my @alleles = $allele_order eq 'alphabetical' ? sort($a, $b) : ($a, $b);
        my %factor;
        @factor{$a, $b} = @correction if $has_correction;
        my $snp = $snp_at{$id}{0 + $pos};
        if (!$snp) {
            $snp = {
                id => $snp_id, pos => 0 + $pos, alleles => \@alleles,
                probes => [], probe_seen => {},
            };
            $snp->{correction} = [@factor{@alleles}] if $has_correction;
            $snp_at{$id}{0 + $pos} = $snp;
            push @snps, $snp;
            push @{$locus->{snps}}, $snp;
        } else {
            my @previous = @{$snp->{alleles}};
            die "Conflicting alleles for $id position $pos in $where\n"
                unless join(',', sort @previous) eq join(',', sort @alleles);
            if ($has_correction) {
                my @previous_factors = @{$snp->{correction}};
                die "Conflicting correction factors for $id position $pos in $where\n"
                    if $previous_factors[0] != $factor{$previous[0]} ||
                       $previous_factors[1] != $factor{$previous[1]};
            }
        }
        for my $entry ([$a, $p1], [$b, $p2]) {
            my ($allele, $probe) = @$entry;
            next if $snp->{probe_seen}{$allele}{$probe}++;
            push @{$snp->{probes}}, [$allele, $patterns{$probe} //= compile_probe($probe, $where)];
        }
        $min_primer_length = length($primer)
            if !defined($min_primer_length) || length($primer) < $min_primer_length;
    }
    close $fh or die "Cannot close $file: $!\n";
    die "No loci in $file\n" unless @loci;

    my (%by_primer, %lengths);
    for my $locus (@loci) {
        my $primer = $locus->{primer};
        $primer = substr($primer, 0, $min_primer_length) unless $full_primer;
        push @{$by_primer{$primer}}, $locus;
        $lengths{length($primer)} = 1;
        @{$locus->{snps}} = sort { $a->{pos} <=> $b->{pos} } @{$locus->{snps}};
        $_->{ploidy} = $locus->{ploidy} for @{$locus->{snps}};
    }
    return {
        loci => \@loci, snps => \@snps, correction => $has_correction,
        by_primer => \%by_primer, lengths => [sort { $b <=> $a } keys %lengths],
    };
}

sub haplotype_alleles {
    my ($locus) = @_;
    my @haplotypes = ('');
    for my $snp (@{$locus->{snps}}) {
        @haplotypes = map {
            my $prefix = $_;
            map { $prefix . $_ } @{$snp->{alleles}};
        } @haplotypes;
    }
    my %seen;
    die "Haplotype allele labels collide for $locus->{id}\n" if grep { $seen{$_}++ } @haplotypes;
    return [sort @haplotypes];
}

sub primer_loci {
    my ($panel, $sequence) = @_;
    $sequence = uc $sequence;
    my %seen;
    return grep { !$seen{$_->{id}}++ } map {
        @{$panel->{by_primer}{substr($sequence, 0, $_)} // []}
    } grep { $_ <= length($sequence) } @{$panel->{lengths}};
}

sub classify_read {
    my ($panel, $sequence) = @_;
    $sequence = uc $sequence;
    my $primer_candidates;
    for my $length (@{$panel->{lengths}}) {
        next if length($sequence) < $length;
        my $loci = $panel->{by_primer}{substr($sequence, 0, $length)};
        next unless $loci;
        $primer_candidates //= $loci;
        my @supported;
        for my $locus (@$loci) {
            my @matches;
            my $conflict = 0;
            for my $snp (@{$locus->{snps}}) {
                my %matched;
                for my $probe (@{$snp->{probes}}) {
                    my ($allele, $pattern) = @$probe;
                    $matched{$allele} = 1 if !$matched{$allele} && $sequence =~ $pattern;
                }
                my @alleles = keys %matched;
                $conflict = 1 if @alleles > 1;
                push @matches, [$snp->{id}, $alleles[0]] if @alleles == 1;
            }
            if ($conflict || @matches) {
                push @supported, { locus => $locus, matches => \@matches, conflict => $conflict };
            }
        }
        next unless @supported;
        if (@supported > 1 || $supported[0]{conflict}) {
            return ('ambiguous', [map { $_->{locus}{id} } @supported]);
        }
        my ($hit) = @supported;
        return ('matched', [$hit->{locus}{id}], $hit->{matches},
                @{$hit->{matches}} == @{$hit->{locus}{snps}});
    }
    return ('off_target', []) unless $primer_candidates;
    return ('primer_only', [map { $_->{id} } @$primer_candidates]);
}

1;
