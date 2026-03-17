#!/usr/local/bin/perl

use lib "/bioseq/bioSequence_scripts_and_constants";
use GENERAL_CONSTANTS;

use strict;

my $results_dir = GENERAL_CONSTANTS::SERVERS_RESULTS_DIR;
my $logs_dir = GENERAL_CONSTANTS::SERVERS_LOGS_DIR;
my $bioseq_temp = GENERAL_CONSTANTS::BIOSEQ_TEMP;
my @servers_results_to_remove = ("Selecton", "oneTwoTree", "ConSurf", "ConSeq", "pepitope","Selecton/older_versions", "fastml", "Guidance", "quasimotifinder", "GainLoss", "CoPAP" , "MuD", "ConTemplate", "CLUMPAK", "oneTwoTree", "multicrispr", "MCPep");

my $report = "/bioseq/data/remove_results_report.txt";

my %months = (Jan => {number => 1},
	       Feb => {number => 2},
	       Mar => {number => 3},
	       Apr => {number => 4},
	       May => {number => 5},
	       Jun => {number => 6},
	       Jul => {number => 7},
	       Aug => {number => 8},
	       Sep => {number => 9},
	       Oct => {number => 10},
	       Nov => {number => 11},
	       Dec => {number => 12});

my $date = `date`;
#$date =~ /^\S+\s+(\S+)\s+(\d+)\s+/;
#my $month = $1;
#my $day = $2;

$date =~ /^\S+\s+(\S+)\s+(\d+)\s+\S+\s+\S+\s+(\d+)/;
my $month = $1;
my $day = $2;
my $year = $3;

open REPORT, ">".$report;

my $server = shift;
if (!defined $server) { 
	print "missing server\n";
	exit (0);
}
my $delete_months = shift;
if (!defined $delete_months) { 
	print "missing delete months\n";
	exit (0);
}

remove_server_dirs($server, $delete_months);

close REPORT;
if (!-z $report){
    GENERAL_CONSTANTS::send_mail("bioseq", GENERAL_CONSTANTS::ADMIN_EMAIL, "remove", "Remove dirs report", "there was an error while running the script to remove old results. see: $report");	
}

# remove files from bioseq temp directory (mainly created by consurfdb server)
# system("rm -rf $bioseq_temp".'*');

sub remove_server_dirs{
    my $server= shift;
	my $delete_months= shift;
    my ($dir_month, $dir_day, $dir_name, $dir_time_or_year,  $dir_year, $dir_to_remove, $dir_log_to_remove);
	my $results_list = "/bioseq/data/";
	if ($server =~ /older_versions/){
		$results_list .= "Selecton_older_versions"."_results.txt";}
	else{
		$results_list .= $server."_results.txt";}
   #print "results list: $results_list\n";
	
    chdir $results_dir.$server;
    
    #my $cmd = 'ls -ltr | awk \'{print $6, $7, $9}\'> '.$results_list;
	my $cmd = 'ls -ltr | awk \'{print $6, $7, $8, $9}\'> '.$results_list;
    `$cmd`;
    if (-z $results_list){
        print REPORT "no info in $results_list\n";
        return;
    }
    unless (open RES, $results_list){
        print REPORT "cannot open $results_list $!\n";
        `rm -rf $results_list`;
        return;}
    while (<RES>){
        my $rm_flag = 0;
        #if (/(\w+) (\d+) (\d{10,14})/){
        #    $dir_month = $1;
        #    $dir_day = $2;
        #    $dir_name = $3;
		
		if (/(\w+) (\d+) (\S+) (\d{10,30}(_err)?)/){
            $dir_month = $1;
            $dir_day = $2;
			$dir_time_or_year = $3;
            $dir_name = $4;
			
			if ($dir_time_or_year =~ /\d+\D/) {
				$dir_year = $year;
			}
			else {
				$dir_year = $dir_time_or_year;
			}
			
			chmod 0600, $results_dir.$server."/".$dir_name."/user_email.txt" if (-e $results_dir.$server."/".$dir_name."/user_email.txt");
            remove_system_ER($results_dir.$server."/".$dir_name."/") if ($server eq "pepitope");
            my $month_dif = ($months{$month}{number} - $months{$dir_month}{number}) % 12;
			if ($year != $dir_year) {
				$rm_flag = 1;
			}
            elsif ($month_dif==$delete_months){
                # should remove all days which are equal or smaller than today.
                if ($day > $dir_day){
                    $rm_flag = 1;
                }
            }
            elsif($month_dif>$delete_months){
                $rm_flag = 1;
            }

            if ($rm_flag == 1){
                $dir_to_remove = $results_dir.$server."/".$dir_name;
                $dir_log_to_remove = $logs_dir.$server."/".$dir_name.'*';
                #print "dir log: $dir_log_to_remove\n";
                system ("rm -rf $dir_to_remove");
                system ("rm -rf $dir_log_to_remove");				
                if (-d $dir_to_remove){
                    print REPORT "the directory: $dir_to_remove was not removed\n";
                }
                if (-d $dir_log_to_remove){
                  print REPORT "the directory: $dir_log_to_remove was not removed\n";
                }
            }            
        }
    }
    `rm -rf $results_list`;
}

sub remove_system_ER{
	my $work_dir = shift;
	if (-e $work_dir."QSTAT_NO")
	{
		open JOB_NUM ,$work_dir."QSTAT_NO";
		my $job_id = <JOB_NUM>;
		close JOB_NUM;
		if (defined $job_id)
		{
			$job_id =~ s/\s*//;	
			my $system_error_file = $work_dir.$job_id.".bioc.ER";
			if ($job_id =~ /^\d+$/ and -e $system_error_file){
				unlink $system_error_file;
			}
		}
	}
}
