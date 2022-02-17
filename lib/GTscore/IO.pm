package GTscore::IO;

use strict;
use warnings;
use Exporter 'import';
use File::Basename qw(basename);
use File::Spec;
use File::Temp qw(tempdir);
use IO::Uncompress::Gunzip qw($GunzipError);

our @EXPORT_OK = qw(read_fastq fastq_format open_input read_line validate_id sample_files
                    stage_directory publish_outputs output_handle close_output);

sub validate_id {
    my ($id, $where) = @_;
    die "Invalid ID in $where\n"
        unless defined($id) && length($id) && $id !~ m{[\x00-\x1f/\\]} && $id !~ /^\.{1,2}$/;
}

sub open_input {
    my ($path) = @_;
    open my $fh, '<:raw', $path or die "Cannot read $path: $!\n";
    return $fh;
}

sub read_line {
    my ($fh) = @_;
    my $line = <$fh>;
    $line =~ s/\r?\n\z// if defined $line;
    return $line;
}

sub fastq_format {
    my ($path, $format) = @_;
    die "Input format must be fq, fastqgz or auto\n" unless $format =~ /\A(?:fq|fastqgz|auto)\z/;
    return $format if $format ne 'auto';
    return $path =~ /\.gz\z/i ? 'fastqgz' : 'fq';
}

sub read_fastq {
    my ($path, $format, $consume) = @_;
    my $gzip = fastq_format($path, $format) eq 'fastqgz';
    my $fh = $gzip
        ? IO::Uncompress::Gunzip->new($path, MultiStream => 1, Strict => 1, Transparent => 0)
        : open_input($path);
    die "Cannot decompress $path: $GunzipError\n" unless $fh;

    my $record = 0;
    while (defined(my $header = read_line($fh))) {
        ++$record;
        my ($sequence, $plus, $quality) = map { scalar read_line($fh) } 1..3;
        my $where = "$path, FASTQ record $record";
        die "Truncated $where\n" unless defined $quality;
        die "Invalid header in $where\n" unless $header =~ /^@\S/;
        die "Invalid separator in $where\n" unless $plus =~ /^\+/;
        die "Invalid sequence or quality in $where\n"
            if !length($sequence) || $sequence =~ /\s/ || $quality =~ /[^!-~]/ ||
               length($sequence) != length($quality);
        $consume->($header, $sequence, $plus, $quality);
    }
    die "Cannot decompress $path: " . $fh->error() . "\n" if $gzip && $fh->error();
    close $fh or die "Cannot close $path: $!\n";
    return $record;
}

sub sample_files {
    my ($manifest, $input_dir) = @_;
    my $fh = open_input($manifest);
    my (@entries, %seen);
    my $first = 1;
    while (defined(my $line = read_line($fh))) {
        next unless length $line;
        my @fields = split /\t/, $line, -1;
        if ($first && lc($line) eq "sample\tpath") {
            $first = 0;
            next;
        }
        $first = 0;
        die "Expected a path or Sample and Path at $manifest line $.\n" if @fields > 2;
        my ($sample, $path);
        if (@fields == 2) {
            ($sample, $path) = @fields;
        } else {
            $path = $fields[0];
            $sample = basename($path);
            $sample =~ s/\.f(?:ast)?q(?:\.gz)?\z//i;
        }
        validate_id($sample, "$manifest line $.");
        die "Duplicate sample ID '$sample' in $manifest\n" if $seen{$sample}++;
        die "Empty FASTQ path for $sample in $manifest\n" unless length $path;
        if (length($input_dir) && !File::Spec->file_name_is_absolute($path)) {
            $path = File::Spec->catfile($input_dir, $path);
        }
        die "Cannot read FASTQ for $sample: $path\n" unless -f $path && -r $path;
        push @entries, [$sample, $path];
    }
    close $fh or die "Cannot close $manifest: $!\n";
    die "No samples in $manifest\n" unless @entries;
    return @entries;
}

sub stage_directory {
    my ($output_dir) = @_;
    die "Output directory does not exist: $output_dir\n" unless -d $output_dir;
    return tempdir('.gtscore-XXXXXXXX', DIR => $output_dir, CLEANUP => 1);
}

sub output_handle {
    my ($directory, $name, $append) = @_;
    my $path = File::Spec->catfile($directory, $name);
    open my $fh, ($append ? '>>:raw' : '>:raw'), $path or die "Cannot write $path: $!\n";
    return $fh;
}

sub close_output {
    my ($fh, $name) = @_;
    close $fh or die "Cannot finish writing $name: $!\n";
}

sub publish_outputs {
    my ($stage, $out) = @_;
    opendir my $dir, $stage or die "Cannot list $stage: $!\n";
    my @names = sort grep { $_ ne '.' && $_ ne '..' } readdir $dir;
    closedir $dir or die "Cannot close $stage: $!\n";
    my @published;
    for my $name (@names) {
        my $target = File::Spec->catfile($out, $name);
        # Stage on the output filesystem. A link publishes a complete file and cannot overwrite one.
        unless (link(File::Spec->catfile($stage, $name), $target)) {
            my $error = $!;
            unlink @published if @published;
            die "Cannot publish $target: $error. Use a new output directory or prefix.\n";
        }
        push @published, $target;
    }
}

1;
