package GTscore::DetailRuns;

use strict;
use warnings;
use Exporter 'import';
use File::Temp qw(tempfile);
use IO::Handle ();
use GTscore::IO qw(close_output open_input read_line);

our @EXPORT_OK = qw(add_detail_run finish_detail_runs);

# Compact runs in groups so even very large samples need few open files.
use constant MERGE_FAN_IN => 16;

sub write_run {
    my ($stage, $produce) = @_;
    my ($fh, $path);
    $produce->(sub {
        unless ($fh) {
            # The staging directory cleans up failed runs. Merges remove consumed runs.
            ($fh, $path) = tempfile('detail-XXXXXXXX', DIR => $stage, UNLINK => 0);
            binmode $fh, ':raw' or die "Cannot set detail spool mode: $!\n";
        }
        print {$fh} join("\t", @_), "\n" or die "Cannot write $path: $!\n";
    });
    close_output($fh, $path) if $fh;
    return $path;
}

sub advance_run {
    my ($run) = @_;
    my $line = read_line($run->{fh});
    if (!defined $line) {
        die "Cannot read detail spool $run->{path}: $!\n" if $run->{fh}->error();
        close $run->{fh} or die "Cannot close $run->{path}: $!\n";
        return 0;
    }
    $run->{row} = [split /\t/, $line, 3];
    return 1;
}

sub merge_runs {
    my ($paths, $emit) = @_;
    my @active;
    for my $path (@$paths) {
        my $run = { path => $path, fh => open_input($path) };
        push @active, $run if advance_run($run);
    }

    my ($sequence, $count, $category);
    while (@active) {
        my $first = 0;
        for my $i (1 .. $#active) {
            $first = $i if $active[$i]{row}[0] lt $active[$first]{row}[0];
        }
        my $run = $active[$first];
        my ($next_sequence, $next_count, $next_category) = @{$run->{row}};
        if (defined($sequence) && $sequence eq $next_sequence) {
            $count += $next_count;
        } else {
            $emit->($sequence, $count, $category) if defined $sequence;
            ($sequence, $count, $category) = ($next_sequence, $next_count, $next_category);
        }
        splice @active, $first, 1 unless advance_run($run);
    }
    $emit->($sequence, $count, $category) if defined $sequence;

    for my $path (@$paths) {
        unlink $path or die "Cannot remove detail spool $path: $!\n";
    }
}

sub compact_runs {
    my ($stage, $paths) = @_;
    return write_run($stage, sub { merge_runs($paths, $_[0]); });
}

sub add_detail_run {
    my ($stage, $levels, $produce) = @_;
    my $path = write_run($stage, $produce);
    return unless defined $path;
    my $level = 0;
    push @{$levels->[$level]}, $path;
    while (@{$levels->[$level]} == MERGE_FAN_IN) {
        $path = compact_runs($stage, $levels->[$level]);
        $levels->[$level] = [];
        ++$level;
        push @{$levels->[$level]}, $path;
    }
}

sub finish_detail_runs {
    my ($stage, $levels, $emit) = @_;
    my @paths = map { @$_ } @$levels;
    while (@paths > MERGE_FAN_IN) {
        my @group = splice @paths, 0, MERGE_FAN_IN;
        push @paths, compact_runs($stage, \@group);
    }
    merge_runs(\@paths, $emit);
}

1;
