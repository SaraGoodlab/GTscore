package GTscore::IUPAC;

use strict;
use warnings;
use Exporter 'import';

our @EXPORT_OK = qw(%EXPAND complement char_class);

our %EXPAND = (
    A => 'A', C => 'C', G => 'G', T => 'T',
    R => 'AG', Y => 'CT', S => 'GC', W => 'AT', K => 'GT', M => 'AC',
    B => 'CGT', D => 'AGT', H => 'ACT', V => 'ACG', N => 'ACGT', '-' => '-',
);

sub complement {
    my ($sequence) = @_;
    $sequence =~ tr/ACGTRYSWKMBDHVN/TGCAYRSWMKVHDBN/;
    return $sequence;
}

sub char_class {
    my ($token) = @_;
    $token =~ tr/[]//d;
    my %bases;
    for my $code (split //, $token) {
        $bases{$_} = 1 for split //, $EXPAND{$code};
        $bases{N} = 1 if $code eq 'N';
    }
    my $bases = join '', sort keys %bases;
    return length($bases) == 1 ? $bases : "[$bases]";
}

1;
