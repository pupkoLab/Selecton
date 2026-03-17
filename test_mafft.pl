#!/powerapps/share/centos7/perl/perl-5.28.1/bin/perl

$ENV{'MAFFT_BINARIES'} = '/powerapps/share/mafft-6.833/lib';

my $cmd = '/powerapps/share/mafft-6.833/bin/mafft --localpair --maxiterate 1000t /lsweb/josef_results/selecton/1737621417/trans_DNA.txt >  /lsweb/josef_results/selecton/1737621417/AMINO.msa';

`$cmd`;