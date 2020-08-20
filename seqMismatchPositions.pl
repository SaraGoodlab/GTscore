#!/usr/bin/env perl
use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin/lib";
use Getopt::Long qw(GetOptions);
use GTscore::IO qw(open_input read_line validate_id stage_directory publish_outputs output_handle close_output);

my ($reference_file, $matched_file, $prefix, $match_type, $out) = ('', '', '', 'primerProbe', '.');
my $help;
my $usage = "Usage: perl seqMismatchPositions.pl --amplicons reference.fasta --matchedSeqs matched.tsv\n"
          . "    [--matchType primer|primerProbe] [--prefix PREFIX] [--outDir DIR]\n";
GetOptions('amplicons=s' => \$reference_file, 'matchedSeqs=s' => \$matched_file, 'prefix=s' => \$prefix,
           'matchType=s' => \$match_type, 'outDir=s' => \$out, 'help' => \$help) && !@ARGV or die $usage;
if ($help) { print $usage; exit 0; }
die $usage unless length($reference_file) && length($matched_file) && $match_type =~ /\A(?:primer|primerProbe)\z/;
validate_id($prefix, 'output prefix') if length $prefix;

my %base = (
    A => 'A', C => 'C', G => 'G', T => 'T', R => 'AG', Y => 'CT', S => 'CG', W => 'AT',
    K => 'GT', M => 'AC', B => 'CGT', D => 'AGT', H => 'ACT', V => 'ACG', N => 'ACGT', '-' => '-',
);

sub reference_sequences {
    my ($path) = @_;
    my $fh = open_input($path);
    my $header = read_line($fh);
    die "Missing reference header in $path\n" unless defined $header;
    my %refs;
    if ($header =~ /^>/) {
        my $id;
        my $line = $header;
        do {
            if ($line =~ /^>(\S+)/) {
                $id = $1;
                validate_id($id, "$path line $.");
                die "Duplicate reference $id in $path\n" if exists $refs{$id};
                $refs{$id} = '';
            } elsif (length($line)) {
                die "Invalid FASTA in $path line $.\n" unless defined $id;
                $refs{$id} .= uc $line;
            }
        } while (defined($line = read_line($fh)));
    } elsif (lc($header) eq "locus\trefseq") {
        while (defined(my $line = read_line($fh))) {
            next unless length $line;
            my @fields = split /\t/, $line, -1;
            die "Expected Locus and RefSeq in $path line $.\n" unless @fields == 2;
            my ($id, $seq) = @fields;
            validate_id($id, "$path line $.");
            die "Duplicate reference $id in $path\n" if exists $refs{$id};
            $refs{$id} = uc $seq;
        }
    } else {
        die "Expected FASTA or a Locus/RefSeq TSV in $path\n";
    }
    close $fh or die "Cannot close $path: $!\n";
    for my $id (keys %refs) {
        die "Invalid reference sequence for $id in $path\n" unless $refs{$id} =~ /^[ACGTRYSWKMBDHVN-]+$/;
    }
    return \%refs;
}

my $references = reference_sequences($reference_file);
my $fh = open_input($matched_file);
my $header = read_line($fh);
die "Expected a Sample, Locus, Sequence, Count header in $matched_file\n"
    unless defined($header) && lc($header) eq "sample\tlocus\tsequence\tcount";
my (%mismatches, %ref_for);
while (defined(my $line = read_line($fh))) {
    next unless length $line;
    my @fields = split /\t/, $line, -1;
    die "Invalid matched read at $matched_file line $.\n"
        unless @fields == 4 && $fields[2] =~ /^[ACGTRYSWKMBDHVN-]+$/i && $fields[3] =~ /^\d+$/;
    my (undef, $locus, $sequence, $count) = @fields;
    my $tag = $locus;
    $tag =~ s/_\d+\z// if $match_type eq 'primerProbe';
    my $ref = $references->{$tag};
    die "Unknown reference locus '$tag' in $matched_file line $.\n" unless defined $ref;
    $ref_for{$locus} = $ref;
    my $positions = $mismatches{$locus} //= [(0) x length($ref)];
    my $overlap = length($sequence) < length($ref) ? length($sequence) : length($ref);
    $sequence = uc $sequence;
    for my $i (0..$overlap-1) {
        my $query = substr($sequence, $i, 1);
        next unless $query =~ /^[ACGT-]$/;
        my $expected = $base{substr($ref, $i, 1)};
        $positions->[$i] += $count if index($expected, $query) < 0;
    }
}
close $fh or die "Cannot close $matched_file: $!\n";

my $stage = stage_directory($out);
my $name = "${prefix}mismatchPositions_$match_type.txt";
my $result = output_handle($stage, $name);
print {$result} "Locus\tRefSeq\tMismatches\n";
for my $locus (sort keys %mismatches) {
    print {$result} join("\t", $locus, $ref_for{$locus}, join(',', @{$mismatches{$locus}})), "\n";
}
close_output($result, $name);
publish_outputs($stage, $out);
