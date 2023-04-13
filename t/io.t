use strict;
use warnings;
use File::Spec;
use File::Temp qw(tempdir);
use Test::More;
use GTscore::IO qw(sample_files);

my $dir = tempdir(CLEANUP => 1);
sub create_file {
    my ($name, $contents) = @_;
    my $path = File::Spec->catfile($dir, $name);
    open my $fh, '>', $path or die "Cannot write $path: $!";
    print {$fh} $contents or die "Cannot write $path: $!";
    close $fh or die "Cannot close $path: $!";
    return $path;
}
my $relative = create_file('sample.1.FASTQ.GZ', '');
my $absolute = create_file('other.fq', '');
my $manifest = create_file('samples.tsv', "\nSaMpLe\tPaTh\r\nsample.1.FASTQ.GZ\r\nID 2\t$absolute\r\n");
is_deeply([sample_files($manifest, $dir)], [['sample.1', $relative], ['ID 2', $absolute]],
          'recognizes the header, derives names, and resolves only relative paths');
$manifest = create_file('headerless.tsv', "explicit\tsample.1.FASTQ.GZ\n");
is_deeply([sample_files($manifest, $dir)], [['explicit', $relative]], 'keeps the first headerless entry');

done_testing;
