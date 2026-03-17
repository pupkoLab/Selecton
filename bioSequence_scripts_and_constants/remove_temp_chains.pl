#!/usr/local/bin/perl

use strict;

my $temp_dir = "/bentallab/temp";
my $remove_list_file = $temp_dir."/remove_list.txt";

my $cmd = "ls ".$temp_dir." > ".$remove_list_file;
`$cmd`;
if (-z $remove_list_file) {
	exit;
}
open (RES, $remove_list_file) or exit;
while (my $dir=<RES>){
	chomp $dir;
	if ($dir ne 'batch') {
		my $dir_to_remove = $temp_dir."/".$dir;
		system ("rm -rf $dir_to_remove");
	}
}
close RES;
system ("rm -f $remove_list_file");

