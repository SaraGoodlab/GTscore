#!/usr/bin/env perl
use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin/lib";
use Getopt::Long qw(GetOptions);
use Digest::SHA qw(sha256_hex);
use File::Copy qw(copy);
use File::Spec;
use File::Temp qw(tempdir);
use File::Path qw(remove_tree);
use JSON::PP qw(encode_json);
use GTscore::IO qw(sample_files validate_id stage_directory publish_outputs
                   output_handle close_output);
use GTscore::Panel qw(load_panel);
use GTscore::Counter qw(count_sample);
use GTscore::CountTables;
use GTscore::SampleJobs qw(file_digest file_stamp run_sample_jobs read_sample_result);

my ($panel_file, $manifest, $prefix, $input_dir, $output_dir) = ('', '', '', '', '.');
my ($format, $order) = ('auto', 'alphabetical');
my $batch_size = 25000;
my $max_haplotype_snps = 8;
my ($workers, $retries, $sequence_budget, $checkpoint_dir) = (1, 0, 0, '');
my ($full, $print_matched, $print_discarded, $input_digests, $help);
my $usage = "Usage: perl AmpliconReadCounter.pl --panel panel.tsv --samples samples.tsv\n"
          . "    [--in-dir DIR] [--out-dir DIR] [--input-format auto|fq|fastqgz (default auto)] [--prefix PREFIX]\n"
          . "    [--useFullPrimer] [--alleleOrder original|alphabetical] [--printMatched] [--printDiscarded]\n"
          . "    [--batchSize N] (distinct sequences per batch per worker, default 25000)\n"
          . "    [--workers N] [--checkpointDir DIR] [--retries N] (defaults: 1 worker, 0 retries)\n"
          . "    [--sequenceBudget N] (distinct sequences across workers, 0 disables the limit)\n"
          . "    [--max-haplotype-snps N] (maximum SNPs per haplotype locus, default $max_haplotype_snps)\n"
          . "    [--inputDigests] (write FASTQ SHA-256 digests for provenance)\n";
GetOptions('p|panel=s' => \$panel_file, 'files|samples=s' => \$manifest, 'prefix=s' => \$prefix,
           'inDir|in-dir=s' => \$input_dir, 'outDir|out-dir=s' => \$output_dir, 'i|input-format=s' => \$format,
           'useFullPrimer' => \$full, 'alleleOrder=s' => \$order,
           'printMatched' => \$print_matched, 'printDiscarded' => \$print_discarded,
           'batchSize=i' => \$batch_size,
           'workers=i' => \$workers, 'checkpointDir=s' => \$checkpoint_dir, 'retries=i' => \$retries,
           'sequenceBudget=i' => \$sequence_budget,
           'max-haplotype-snps=i' => \$max_haplotype_snps,
           'inputDigests' => \$input_digests,
           'help' => \$help) && !@ARGV or die $usage;
if ($help) { print $usage; exit 0; }
die $usage unless length($panel_file) && length($manifest);
die "--batchSize requires a positive integer\n" unless $batch_size > 0;
die "--workers requires a positive integer\n" unless $workers > 0;
die "--retries requires a nonnegative integer\n" unless $retries >= 0;
die "--sequenceBudget requires a nonnegative integer\n" unless $sequence_budget >= 0;
die "--max-haplotype-snps requires a positive integer\n" unless $max_haplotype_snps > 0;
validate_id($prefix, 'output prefix') if length $prefix;

my ($panel_digest, $panel_stamp) = length($checkpoint_dir) ? file_digest($panel_file) : ();
my $panel = load_panel($panel_file, $full, $order, $max_haplotype_snps);
die "Input changed while loading $panel_file\n"
    if defined($panel_stamp) && file_stamp($panel_file) ne $panel_stamp;
my @samples = sample_files($manifest, $input_dir);
if ($sequence_budget) {
    $batch_size = $sequence_budget if $sequence_budget < $batch_size;
    my $worker_limit = int($sequence_budget / $batch_size);
    $workers = $worker_limit if $workers > $worker_limit;
    my $active_workers = $workers < @samples ? $workers : scalar @samples;
    print "Sequence budget allows $active_workers workers with batches of up to $batch_size sequences\n";
}
my $stage = stage_directory($output_dir);

my %detail_names = (
    $print_matched ? (matched => 'matchedReads.txt') : (),
    $print_discarded ? (ambiguous => 'ambiguousReads.txt', primer_only => 'unmatchedReads.txt') : (),
);

my %count_options = (format => $format, batch_size => $batch_size, details => \%detail_names);
my $count = sub {
    my (undef, $path, $dir, $stem) = @_;
    return count_sample($panel, $path, \%count_options, $dir, $stem);
};

my ($work, @results, @digests);
if ($workers > 1 || $retries || length($checkpoint_dir) || $input_digests) {
    my $signature;
    if (length $checkpoint_dir) {
        my @implementation = ($0, map { $INC{$_} } sort grep { m{^GTscore/} } keys %INC);
        my @code = map { scalar file_digest($_) } @implementation;
        $signature = sha256_hex(encode_json([
            $panel_digest, @code, "$^V", $order,
            map { $_ ? 1 : 0 } ($full, $print_matched, $print_discarded),
        ]));
    }
    $work = tempdir('sample-jobs-XXXXXXXX', DIR => $stage);
    @results = run_sample_jobs(\@samples, {
        workers => $workers, retries => $retries, work => $work, cache => $checkpoint_dir,
        format => $format, signature => $signature, digests => $input_digests ? \@digests : undef,
    }, $count);
}

my $tables = GTscore::CountTables->new($panel, $stage, $prefix);
for my $i (0..$#samples) {
    my ($sample, $path) = @{$samples[$i]};
    my $stem = "$prefix${sample}_";
    my $result;
    if (@results) {
        $result = read_sample_result($results[$i]);
        for my $name (values %detail_names) {
            my $from = File::Spec->catfile($results[$i], $name);
            my $to = File::Spec->catfile($stage, $stem . $name);
            copy($from, $to) or die "Cannot copy $from to $to: $!\n";
        }
    } else {
        $result = $count->($sample, $path, $stage, $stem);
    }
    $tables->add_sample($sample, $result);
}
$tables->write();
remove_tree($work) if defined $work;
if ($input_digests) {
    my $name = $prefix . 'FASTQ_inputDigests.bin';
    my $fh = output_handle($stage, $name);
    # Count followed by sample, absolute path and SHA-256 triples in manifest order.
    print {$fh} scalar(@digests), "\0" or die "Cannot write $name: $!\n";
    for my $input (@digests) {
        print {$fh} join("\0", @$input), "\0" or die "Cannot write $name: $!\n";
    }
    close_output($fh, $name);
}
publish_outputs($stage, $output_dir);
print "Counted reads for " . scalar(@samples) . " samples\n";
