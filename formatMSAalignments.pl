#!/usr/bin/env perl
use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin/lib";
use Excel::Writer::XLSX;
use Excel::Writer::XLSX::Utility qw(xl_rowcol_to_cell);
use GTscore::IO qw(open_input read_line);

# Format the alignment TSV from alignMatchedSeqs() as a workbook.
# Original script by Garrett McKinney, University of Washington, 2018.
my ($alignment_file, $excel_file) = @ARGV;
die "Usage: perl formatMSAalignments.pl alignment.tsv [output.xlsx]\n"
    unless defined($alignment_file) && -f $alignment_file;
if (!defined $excel_file) {
    $excel_file = $alignment_file;
    $excel_file =~ s/\.[^\/\\.]+\z//;
    $excel_file .= ".xlsx";
}

my $alignment = open_input($alignment_file);
read_line($alignment); # Skip the column header.
my (@sequences, @other_rows);
my $columns = 0;
while (defined(my $line = read_line($alignment))) {
    my ($label, $sequence) = split "\t", $line;
    my $width = length($sequence // '') + 1;
    $columns = $width if $width > $columns;
    my $rows = $line =~ /^\w/ ? \@sequences : \@other_rows;
    push @$rows, [$label, $sequence];
}
close $alignment or die "Cannot close $alignment_file: $!\n";
push @sequences, @other_rows;

my $workbook = Excel::Writer::XLSX->new($excel_file) or die "Cannot write $excel_file\n";
my $worksheet = $workbook->add_worksheet();
my $centered = $workbook->add_format();
$centered->set_align('center');

# The workbook computes the consensus in Excel so it updates after edits.
my @consensus = (
    ['-', '-'], ['N', 'ACGT'], ['V', 'ACG'], ['H', 'ACT'], ['D', 'AGT'], ['B', 'CGT'],
    ['W', 'AT'], ['S', 'GC'], ['M', 'AC'], ['K', 'GT'], ['Y', 'CT'], ['R', 'AG'],
    ['T', 'T'], ['G', 'G'], ['C', 'C'], ['A', 'A'],
);
$worksheet->write(0, 0, 'Consensus');
for my $column (1 .. $columns - 1) {
    my $first = xl_rowcol_to_cell(1, $column);
    my $last = xl_rowcol_to_cell(scalar @sequences, $column);
    my %present = map { $_ => qq(COUNTIF($first:$last,"$_")>0) } qw(A C G T -);
    my $formula = '0';
    for my $rule (reverse @consensus) {
        my ($code, $bases) = @$rule;
        my @checks = map { $present{$_} } split '', $bases;
        my $condition = @checks == 1 ? $checks[0] : 'AND(' . join(',', @checks) . ')';
        $formula = qq(IF($condition,"$code",$formula));
    }
    $worksheet->write_formula(0, $column, $formula);
}

my $row = 1;
for my $entry (@sequences) {
    my ($label, $sequence) = @$entry;
    $worksheet->write($row, 0, $label);
    # Leave gaps in probe alignments blank to distinguish them from read indels.
    $sequence =~ tr/-/ / if defined($label) && $label =~ /^probe/;
    my @bases = split '', $sequence // '';
    for my $i (0 .. $#bases) {
        $worksheet->write($row, $i + 1, $bases[$i], $centered);
    }
    ++$row;
}

$worksheet->set_column(1, $columns, 2);
for my $style (
    ['A', '#C6EFCE', '#006100'],
    ['C', '#00B0F0', '#0F243E'],
    ['G', '#FFC7CE', '#9C0006'],
    ['T', '#FFEB9C', '#9C6500'],
    ['-', '#F2F2F2'],
) {
    my ($base, $background, $foreground) = @$style;
    my %colors = (bg_color => $background);
    $colors{color} = $foreground if defined $foreground;
    $worksheet->conditional_formatting(0, 1, $row, $columns, {
        type => 'text', criteria => 'containing',
        value => $base, format => $workbook->add_format(%colors),
    });
}

$workbook->close() or die "Cannot finish writing $excel_file\n";
