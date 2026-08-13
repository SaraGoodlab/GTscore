package GTscore::SampleJobs;

use strict;
use warnings;
use Config;
use Cwd qw(abs_path);
use Digest::SHA qw(sha256_hex);
use Errno qw(EINTR);
use Exporter 'import';
use File::Path qw(make_path);
use File::Spec;
use File::Temp ();
use JSON::PP qw(encode_json decode_json);
use POSIX qw(_exit);
use Time::HiRes qw(stat);
use GTscore::IO qw(fastq_format open_input output_handle close_output);

our @EXPORT_OK = qw(file_digest file_stamp run_sample_jobs read_sample_result);

sub file_stamp {
    my ($path) = @_;
    my @info = stat($path) or die "Cannot stat $path: $!\n";
    return join ':', @info[0, 1, 7, 9, 10];
}

sub file_digest {
    my ($path) = @_;
    my $before = file_stamp($path);
    my $fh = open_input($path);
    my $digest = Digest::SHA->new(256)->addfile($fh)->hexdigest;
    close $fh or die "Cannot close $path: $!\n";
    die "Input changed while fingerprinting $path\n" if file_stamp($path) ne $before;
    return wantarray ? ($digest, $before) : $digest;
}

sub write_record {
    my ($dir, $name, $data) = @_;
    my $fh = output_handle($dir, $name);
    print {$fh} $data or die "Cannot write $name in $dir: $!\n";
    close_output($fh, "$name in $dir");
}

sub read_sample_result {
    my ($dir) = @_;
    my $path = File::Spec->catfile($dir, 'counts.json');
    my $fh = open_input($path);
    my $digest = <$fh>;
    my $json = <$fh>;
    close $fh or die "Cannot close $path: $!\n";
    die "Damaged sample counts in $path\n" unless defined($json) && $digest eq sha256_hex($json) . "\n";
    return decode_json($json);
}

sub check_sample_stamp {
    my ($path, $stamp, $absolute_path) = @_;
    die "Input changed while counting $path\n" if defined($stamp) &&
        (file_stamp($path) ne $stamp || (abs_path($path) // '') ne $absolute_path);
}

sub run_sample_job {
    my ($settings, $index, $entry, $count) = @_;
    my ($sample, $path) = @$entry;
    my ($work, $cache) = @$settings{qw(work cache)};
    my ($digest, $stamp, $absolute_path);
    if (length($cache) || $settings->{digests}) {
        $absolute_path = abs_path($path) // die "Cannot resolve $path: $!\n";
        ($digest, $stamp) = file_digest($path);
    }
    my $name = "sample-$index";
    if (length $cache) {
        my $format = fastq_format($path, $settings->{format});
        $name = 'sample-' . sha256_hex(encode_json([$sample, $digest, $format, $settings->{signature}]));
    }

    my $root = length($cache) ? $cache : $work;
    my $target = File::Spec->catdir($root, $name);
    my $reused = -d $target;
    if (!$reused) {
        my $temp = File::Temp->newdir('.partial-XXXXXXXX', DIR => $root);
        my $result = $count->($sample, $path, "$temp", '');
        my $json = encode_json($result) . "\n";
        write_record($temp, 'counts.json', sha256_hex($json) . "\n" . $json);
        check_sample_stamp($path, $stamp, $absolute_path);
        if (!rename "$temp", $target) {
            # Another run may have published the same sample while this one counted it.
            die "Cannot publish sample result $target: $!\n" unless length($cache) && -d $target;
            $reused = 1;
        }
    } else {
        check_sample_stamp($path, $stamp, $absolute_path);
    }
    my @record = ($name, $reused ? 1 : 0);
    push @record, $digest, $absolute_path if $settings->{digests};
    write_record($work, "job-$index", join("\0", @record));
}

sub run_sample_jobs {
    my ($samples, $settings, $count) = @_;
    my ($workers, $retries, $work, $cache) = @$settings{qw(workers retries work cache)};
    $workers = @$samples if $workers > @$samples;
    die "Parallel counting requires a Perl build with fork support\n" if $workers > 1 && !$Config{d_fork};
    make_path($cache) if length($cache) && !-d $cache;
    my $run = sub {
        my ($index) = @_;
        for my $attempt (0..$retries) {
            return if eval { run_sample_job($settings, $index, $samples->[$index], $count); 1 };
            my $error = "Counting $samples->[$index][0] failed: $@";
            die $error if $attempt == $retries;
            print STDERR $error, "Retrying $samples->[$index][0]\n";
        }
    };

    my @failed;
    if ($workers == 1) {
        for my $index (0..$#$samples) {
            next if eval { $run->($index); 1 };
            print STDERR $@;
            push @failed, $index;
        }
    } else {
        my %running;
        my $next = 0;
        my $interrupted;
        my $controller = $$;
        local $SIG{INT} = local $SIG{TERM} = sub {
            $interrupted = shift;
            # wait can restart after a signal, so wake it by stopping the workers.
            kill 'TERM', keys %running if $$ == $controller && %running;
        };
        my $ok = eval {
            while (!$interrupted && ($next < @$samples || %running)) {
                while (!$interrupted && $next < @$samples && keys(%running) < $workers) {
                    my $pid = fork;
                    die "Cannot start sample worker: $!\n" unless defined $pid;
                    if ($pid == 0) {
                        $SIG{INT} = $SIG{TERM} = 'DEFAULT';
                        _exit(0) if eval { $run->($next); 1 };
                        print STDERR $@;
                        _exit(1);
                    }
                    $running{$pid} = $next++;
                }
                last if $interrupted;
                my $pid = wait;
                next if $pid < 0 && $! == EINTR;
                die "Cannot wait for sample workers: $!\n" if $pid < 0;
                my $index = delete $running{$pid};
                push @failed, $index if $?;
            }
            die "Counting interrupted by SIG$interrupted\n" if $interrupted;
            1;
        };
        if (!$ok) {
            my $error = $@;
            kill 'TERM', keys %running if %running;
            for my $pid (keys %running) {
                1 while waitpid($pid, 0) < 0 && $! == EINTR;
            }
            die $error;
        }
    }
    die "Read counting failed for: " . join(', ', map { $samples->[$_][0] } sort { $a <=> $b } @failed) . "\n" if @failed;

    my (@results, $reused);
    for my $index (0..$#$samples) {
        my $fh = open_input(File::Spec->catfile($work, "job-$index"));
        local $/;
        my $record = <$fh>;
        close $fh or die "Cannot close sample job record: $!\n";
        my ($name, $hit, $digest, $absolute_path) = split /\0/, $record;
        push @{$settings->{digests}}, [$samples->[$index][0], $absolute_path, $digest] if $settings->{digests};
        push @results, File::Spec->catdir(length($cache) ? $cache : $work, $name);
        $reused += $hit;
    }
    print "Reused $reused of " . scalar(@$samples) . " sample checkpoints\n" if length $cache;
    return @results;
}

1;
