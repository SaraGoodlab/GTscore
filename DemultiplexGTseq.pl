#!/usr/bin/env perl
use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin/lib";
use File::Basename qw(basename);
use Getopt::Long qw(GetOptions);
use GTscore::IO qw(read_fastq open_input read_line validate_id stage_directory
                   publish_outputs output_handle close_output);

my ($barcode_file, $sequence_file, $output_dir, $format, $help) = ('', '', '.', 'auto', 0);
my $usage = "Usage: perl DemultiplexGTseq.pl -b barcodes.tsv -s reads.fastq [--out-dir DIR] [--input-format auto|fq|fastqgz (default auto)]\n";
GetOptions('b=s' => \$barcode_file, 's=s' => \$sequence_file, 'outDir|out-dir=s' => \$output_dir,
           'i|input-format=s' => \$format, 'help' => \$help) && !@ARGV or die $usage;
if ($help) { print $usage; exit 0; }
die $usage unless length($barcode_file) && length($sequence_file);

my $barcodes = open_input($barcode_file);
my $header = read_line($barcodes);
die "Expected a header and three columns (sample, i7, i5) in $barcode_file\n"
    unless defined($header) && scalar(split /\t/, $header, -1) == 3;
my %sample_for;
while (defined(my $line = read_line($barcodes))) {
    next unless length $line;
    my @fields = split /\t/, $line, -1;
    die "Expected sample, i7 and i5 in $barcode_file line $.\n"
        unless @fields == 3 && $fields[1] =~ /^[ACGTN]+$/i && $fields[2] =~ /^[ACGTN]+$/i;
    my ($sample, $i7, $i5) = @fields;
    validate_id($sample, "$barcode_file line $.");
    my $barcode = uc("$i7+$i5");
    die "Duplicate barcode '$barcode' in $barcode_file\n" if exists $sample_for{$barcode};
    $sample_for{$barcode} = $sample;
}
close $barcodes or die "Cannot close $barcode_file: $!\n";
die "No barcodes in $barcode_file\n" unless keys %sample_for;

my $base = basename($sequence_file);
$base =~ s/\.f(?:ast)?q(?:\.gz)?\z//i;
my $discard_name = "${base}_discarded.fastq";
my $log_name = "${base}_DemultiplexGTseq_log.txt";
my $discard_summary = "${base}_discardedSummary.txt";
my %output_names = map { ("$_.fastq", 1) } values %sample_for;
die "Sample output collides with discarded output '$discard_name'\n" if $output_names{$discard_name};
$output_names{$discard_name} = 1;
my $stage = stage_directory($output_dir);
for my $name (keys %output_names) {
    close_output(output_handle($stage, $name), $name);
}

my (%buffers, %retained, %discarded);
my ($pending_bytes, $retained_reads, $discarded_reads) = (0, 0, 0);
# The byte limit keeps buffering bounded across any number of barcodes.
my $buffer_limit = 8 * 1024 * 1024;
sub flush_reads {
    for my $name (sort keys %buffers) {
        my $fh = output_handle($stage, $name, 1);
        print {$fh} $buffers{$name} or die "Cannot append to $name: $!\n";
        close_output($fh, $name);
    }
    %buffers = ();
    $pending_bytes = 0;
}

my $total = read_fastq($sequence_file, $format, sub {
    my ($id, @record) = @_;
    my ($index) = $id =~ /:([^:\s]+)\z/;
    my $barcode = defined($index) ? uc($index) : '(missing)';
    my $name = $discard_name;
    if (exists $sample_for{$barcode}) {
        $name = "$sample_for{$barcode}.fastq";
        ++$retained{$barcode};
        ++$retained_reads;
    } else {
        ++$discarded{$barcode};
        ++$discarded_reads;
    }
    my $record = join("\n", $id, @record) . "\n";
    $buffers{$name} .= $record;
    $pending_bytes += length($record);
    flush_reads() if $pending_bytes >= $buffer_limit;
});
flush_reads();

my $log = output_handle($stage, $log_name);
print {$log} "Barcode File: $barcode_file\nSequence File: $sequence_file\n\n";
print {$log} "Total Reads: $total\nRetained Reads: $retained_reads\nDiscarded Reads: $discarded_reads\n\n";
print {$log} "Sample\tBarcode\tReads\n";
for my $barcode (sort { ($retained{$b} // 0) <=> ($retained{$a} // 0) || $a cmp $b } keys %sample_for) {
    print {$log} join("\t", $sample_for{$barcode}, $barcode, $retained{$barcode} // 0), "\n";
}
print {$log} "\nTop 100 Discarded Barcodes:\nBarcode\tSequenceCount\n";
my $discard_log = output_handle($stage, $discard_summary);
print {$discard_log} "Barcode\tSequenceCount\n";
my $rank = 0;
for my $barcode (sort { $discarded{$b} <=> $discarded{$a} || $a cmp $b } keys %discarded) {
    my $row = "$barcode\t$discarded{$barcode}\n";
    print {$log} $row if ++$rank <= 100;
    print {$discard_log} $row;
}
close_output($log, $log_name);
close_output($discard_log, $discard_summary);
publish_outputs($stage, $output_dir);
print "Total Reads: $total\nRetained Reads: $retained_reads\nDiscarded Reads: $discarded_reads\n";
