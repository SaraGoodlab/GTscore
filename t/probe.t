use strict;
use warnings;
use Test::More;
use GTscore::Panel;

sub probe {
    return GTscore::Panel::compile_probe($_[0], 'test panel');
}

my $purine = probe('ACR');
like('ACA', $purine, 'R accepts A');
like('ACG', $purine, 'R accepts G');
unlike('ACR', $purine, 'R is expanded');
unlike('ACT', $purine, 'R rejects T');
like('CGT', $purine, 'reverse complement expands Y');
like('TGT', $purine, 'reverse complement accepts both Y bases');

my $class = probe('A[RY]{2}G');
like('ACTG', $class, 'class combines expansions and keeps its quantifier');
like('CCAT', $class, 'reverse complement keeps the quantifier with its class');
unlike('ATG', $class, 'class requires both bases');
like('ACN', probe('ACN'), 'N accepts N in the read');

for my $invalid ('A.', '[A', 'N*') {
    eval { probe($invalid) };
    like($@, qr/Invalid .*probe in test panel/, "rejects $invalid");
}

done_testing;
