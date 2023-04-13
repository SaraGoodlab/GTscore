use strict;
use warnings;
use File::Temp qw(tempdir);
use Test::More;
use GTscore::DetailRuns qw(add_detail_run finish_detail_runs);

my $stage = tempdir(CLEANUP => 1);
my @levels;
my $fan = GTscore::DetailRuns::MERGE_FAN_IN;
my $total = 2 * $fan + 3;
for my $i (reverse 1 .. $total) {
    add_detail_run($stage, \@levels, sub {
        my ($emit) = @_;
        $emit->(sprintf('A%04d', $i), 1, 'matched');
        $emit->('ZZZ', 2, 'off_target');
    });
}
my @rows;
finish_detail_runs($stage, \@levels, sub { push @rows, [@_] });
my @expected = map { [sprintf('A%04d', $_), 1, 'matched'] } 1 .. $total;
push @expected, ['ZZZ', 2 * $total, 'off_target'];
is_deeply(\@rows, \@expected, 'merges and sums sorted runs across levels');
is_deeply([glob "$stage/detail-*"], [], 'consumed runs are removed');

done_testing;
