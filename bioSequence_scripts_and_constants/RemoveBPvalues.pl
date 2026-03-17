#!/usr/bin/perl -w
use strict;
use FileHandle;

####################################################################################################################
# Removes BP values from a tree. BP values are in the following format: seq1)40:0.0001
###################################################################################################################

die "Usage: removeBPvalues.pl <treeFile> <newTreeFile> \n" if (scalar(@ARGV) < 2);

my $speciesTreeFile = $ARGV[0];
my $newFile = $ARGV[1];


open TREE, "<$speciesTreeFile" or die "cannot open file $speciesTreeFile\n";
open NEWTREE, ">$newFile" or die "cannot open file $newFile\n";

my $full_tree = "";

while (my $line2 = <TREE>){ # this assumes there are bootstrap values on the input tree
	chomp $line2;
	$full_tree.=$line2;
}

unless ($full_tree =~ s/\)(\d+(\.\d+)?)/\)/g) {
    die "no bootstrap values found, none removed\n";
}

#if ($full_tree =~ s/\)\d+/\)/g) {
#    print "bootstrap values found and removed, with the naive approch )100) \n";
#}
#elsif ($full_tree =~ s/\[\d+\]\)/\)/g) {
#    print "bootstrap values found and removed, with the naive approch [100]) \n";
#}

print NEWTREE "$full_tree\n";
close (NEWTREE);
close (TREE);
