#!/usr/bin/perl

# test if the attahment works
#use lib "/bioseq/bioSequence_scripts_and_constants";
#use GENERAL_CONSTANTS;
#GENERAL_CONSTANTS::send_mail("ConSurf", 'elana.erez@gmail.com', 123, 'send attach', 'attched are the results', "/bioseq/data/results/ConSurf/1209907092/ConSurf_outptus_1209907092.zip");
#
use HandleQueue;


my %que_number_status = ();
&HandleQueue::find_place_in_Q(\%que_number_status);
foreach $key (keys %que_number_status){
    print "$key : $que_number_status{$key}\n";
}