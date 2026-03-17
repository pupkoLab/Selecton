use lib '/bioseq/Programs/BioPerl-1.6.0/';
use Bio::TreeIO;
use strict;
 
my $InTree=shift;
my $InFormat=shift;
my $OutTree=shift;
my $OutFormat=shift;
chomp ($OutTree);
my $input = new Bio::TreeIO(-file   => $InTree,
			    -format => $InFormat);
#my $tree = $input->next_tree;
my $output = new Bio::TreeIO(-file => ">$OutTree",
			     -format => $OutFormat);

while (my $tree = $input->next_tree)
{
    $output->write_tree($tree);
}
$output->close();
my $tmp=`ls -ltr $OutTree`;
print "$tmp\n";
my @tmp=split(/\s+/,$tmp);
print "SIZE IS: $tmp[4]\n";
if ($tmp[4]==0) {unlink $OutTree;}
sleep (30);
