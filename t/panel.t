use strict;
use warnings;
use Test::More;
use GTscore::Panel qw(classify_read primer_loci);

sub candidate {
    my ($id, @patterns) = @_;
    my @snps = map { { id => "${id}_$_" } } 1 .. @patterns;
    my @sites = map {
        { snp => $snps[$_], probes => [['A', $patterns[$_][0]], ['C', $patterns[$_][1]]] }
    } 0 .. $#patterns;
    return { locus => { id => $id, snps => \@snps }, snps => \@sites };
}

my $short = candidate('short', [qr/CCC/, qr/GGG/], [qr/CGC/, qr/GCG/]);
my $shared = candidate('shared', [qr/TTT/, qr/GAG/]);
my $long = candidate('long', [qr/CGC/, qr/TCT/]);
my $panel = { lengths => [4, 2], by_primer => { AA => [$short, $shared], AATT => [$long] } };
my @cases = (
    ['GG', 'off_target', []],
    ['AACC', 'primer_only', ['short', 'shared']],
    ['AATTAA', 'primer_only', ['long']],
    ['AACCC', 'matched', ['short'], [['short_1', 'A']], 0],
    ['AACCCGC', 'matched', ['short'], [['short_1', 'A'], ['short_2', 'A']], 1],
    ['AACCCGGG', 'ambiguous', ['short']],
    ['AACCCATTT', 'ambiguous', ['short', 'shared']],
    ['AATTCCC', 'matched', ['short'], [['short_1', 'A']], 0],
    ['AATTCGC', 'matched', ['long'], [['long_1', 'A']], 1],
);
for my $case (@cases) {
    my ($sequence, $category, $loci, $matches, $complete) = @$case;
    my $expected = { category => $category, loci => $loci, matches => $matches // [],
                     complete => $complete // 0 };
    is_deeply(classify_read($panel, lc $sequence), $expected, "$sequence: $category");
}
is_deeply([map { $_->{id} } primer_loci($panel, 'aattcgc')], [qw(long short shared)],
          'primer candidates are ordered by decreasing prefix length');

done_testing;
