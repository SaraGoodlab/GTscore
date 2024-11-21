package GTscore::Panel;

use strict;
use warnings;
use Exporter 'import';
use GTscore::IO qw(open_input read_line validate_id);

our @EXPORT_OK = qw(load_panel classify_read primer_loci haplotype_alleles);

my %probe_bases = (
    A => 'A', C => 'C', G => 'G', T => 'T',
    R => 'AG', Y => 'CT', S => 'CG', W => 'AT', K => 'GT', M => 'AC',
    B => 'CGT', D => 'AGT', H => 'ACT', V => 'ACG', N => 'ACGTN',
);

sub probe_atom {
    my ($token) = @_;
    my %bases;
    $bases{$_} = 1 for map { split //, $probe_bases{$_} } grep { $_ ne '[' && $_ ne ']' } split //, $token;
    my $bases = join '', sort keys %bases;
    return length($bases) == 1 ? $bases : "[$bases]";
}

sub compile_probe {
    my ($probe, $where) = @_;
    my (@forward, @reverse);
    while ($probe =~ /\G(\[[ACGTRYSWKMBDHVN]+\]|[ACGTRYSWKMBDHVN])([?+*]|\{\d+(?:,\d*)?\})?/gc) {
        my ($base, $quantifier) = ($1, $2 // '');
        push @forward, probe_atom($base) . $quantifier;
        $base =~ tr/ACGTRYSWKMBDHVN/TGCAYRSWMKVHDBN/;
        push @reverse, probe_atom($base) . $quantifier;
    }
    die "Invalid probe in $where: $probe\n"
        unless @forward && (pos($probe) // 0) == length($probe);
    my $forward = join '', @forward;
    my $reverse = join '', reverse @reverse;
    my $pattern = eval { qr/(?:$forward)|(?:$reverse)/ };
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
            $locus = { id => $id, ploidy => 0 + $ploidy, assays => {}, snps => [] };
            $locus_for{$id} = $locus;
            push @loci, $locus;
        }
        die "Conflicting ploidy for $id in $where\n" if $locus->{ploidy} != $ploidy;
        my $snp_id = "${id}_$pos";
        my @alleles = $allele_order eq 'alphabetical' ? sort($a, $b) : ($a, $b);
        my %factor;
        @factor{$a, $b} = @correction if $has_correction;
        my $snp = $snp_at{$id}{0 + $pos};
        if (!$snp) {
            $snp = {
                id => $snp_id, pos => 0 + $pos, alleles => \@alleles,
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
        my $assay = $locus->{assays}{$primer}{$snp->{id}} //= { snp => $snp, probes => {} };
        for my $entry ([$a, $p1], [$b, $p2]) {
            my ($allele, $probe) = @$entry;
            $assay->{probes}{$allele}{$probe} = $patterns{$probe} //= compile_probe($probe, $where);
        }
        $min_primer_length = length($primer)
            if !defined($min_primer_length) || length($primer) < $min_primer_length;
    }
    close $fh or die "Cannot close $file: $!\n";
    die "No loci in $file\n" unless @loci;

    my (%groups, %lengths);
    for my $locus (@loci) {
        for my $primer (keys %{$locus->{assays}}) {
            my $prefix = $full_primer ? $primer : substr($primer, 0, $min_primer_length);
            my $candidate = $groups{$prefix}{$locus->{id}} //= { locus => $locus, snps => {} };
            for my $assay (values %{$locus->{assays}{$primer}}) {
                my $site = $candidate->{snps}{$assay->{snp}{id}} //= { snp => $assay->{snp}, probes => {} };
                for my $allele (keys %{$assay->{probes}}) {
                    my $probes = $assay->{probes}{$allele};
                    @{$site->{probes}{$allele}}{keys %$probes} = values %$probes;
                }
            }
            $lengths{length($prefix)} = 1;
        }
        delete $locus->{assays};
        @{$locus->{snps}} = sort { $a->{pos} <=> $b->{pos} } @{$locus->{snps}};
        $_->{ploidy} = $locus->{ploidy} for @{$locus->{snps}};
    }
    my %by_primer;
    for my $prefix (keys %groups) {
        my $loci = $groups{$prefix};
        my @candidates;
        for my $id (sort keys %$loci) {
            my $candidate = $loci->{$id};
            my @sites = sort { $a->{snp}{pos} <=> $b->{snp}{pos} } values %{$candidate->{snps}};
            for my $site (@sites) {
                my $probes = $site->{probes};
                $site->{probes} = [map {
                    my $allele = $_;
                    map { [$allele, $probes->{$allele}{$_}] } sort keys %{$probes->{$allele}};
                } sort keys %$probes];
            }
            $candidate->{snps} = \@sites;
            push @candidates, $candidate;
        }
        $by_primer{$prefix} = \@candidates;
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
    return grep { !$seen{$_->{id}}++ } map { $_->{locus} } map {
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
        for my $candidate (@$loci) {
            my $locus = $candidate->{locus};
            my @matches;
            my $conflict = 0;
            for my $site (@{$candidate->{snps}}) {
                my %matched;
                for my $probe (@{$site->{probes}}) {
                    my ($allele, $pattern) = @$probe;
                    $matched{$allele} = 1 if !$matched{$allele} && $sequence =~ $pattern;
                }
                my @alleles = keys %matched;
                $conflict = 1 if @alleles > 1;
                push @matches, [$site->{snp}{id}, $alleles[0]] if @alleles == 1;
            }
            if ($conflict || @matches) {
                push @supported, { locus => $locus, matches => \@matches, conflict => $conflict };
            }
        }
        next unless @supported;
        if (@supported > 1 || $supported[0]{conflict}) {
            return { category => 'ambiguous', loci => [map { $_->{locus}{id} } @supported],
                     matches => [], complete => 0 };
        }
        my ($hit) = @supported;
        return { category => 'matched', loci => [$hit->{locus}{id}], matches => $hit->{matches},
                 complete => @{$hit->{matches}} == @{$hit->{locus}{snps}} ? 1 : 0 };
    }
    return { category => 'off_target', loci => [], matches => [], complete => 0 } unless $primer_candidates;
    return { category => 'primer_only', loci => [map { $_->{locus}{id} } @$primer_candidates],
             matches => [], complete => 0 };
}

1;
