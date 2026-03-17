#!/usr/local/bin/perl

# read the daemon log. extract jobs by number of job, number of run and server
# open server directory - search if the job error file (from the queue) is of size zero
# if so - rerun the job
# in the end:
# report all the job numbers which failed and say on which node they fail

## FOR TESTS:
# unmark line 53 and mark line 52

use HandleQueue;
use strict;
my $what_to_do = $ARGV[0];
my $daemon_log = "/bioseq/bioSequence_scripts_and_constants/daemon.log";
my ($output, $dir, $flag, @output_lines, $line, $log_file);
my $output = "failioures.out";

my %nodes = ();
open D_LOG, $daemon_log;
open OUT, ">$output";
LINE: while (<D_LOG>){
    #$i++; print $i."\n";
    if (/The job (\d+) of the run (.+) (\d+)/){
        my $job_no = $1;
        my $server_name = $2;
        my $run_no = $3;
        my $server_res = "/bioseq/data/results/$server_name/$run_no/";
        my $server_log = "/bioseq/data/logs/$server_name/$run_no".".log";
        my $err_file = $server_res.$job_no.".bioc.ER";
        my $out_file = $server_res.$job_no.".bioc.OU";
        next LINE if (-e $server_res."END_OK");
        if ((!-e $err_file and !-e $out_file) or (-e $err_file and -z $err_file and -e $out_file and -z $out_file)){
            my $ans = HandleQueue::find_host($job_no);
            if ($ans ne ""){
                $nodes{$job_no} = $ans." $run_no";
            }
            open LOG, $server_log or die "cannot open $server_log $!";
            while (<LOG>){
                chomp;
                if (/^going to run qsub command: ssh .+ (qsub.+)/){
                    `$1` if ($what_to_do eq "run");
                    print OUT $1."\n" if ($what_to_do eq "print");
                    close LOG;
                    closedir RES;
                    next LINE;
                }
            }
            close LOG;
        }
    }
}
close D_LOG;

foreach my $key (keys %nodes){
    print "job $key died on $nodes{$key}\n";
    print OUT "job $key died on $nodes{$key}\n";
}
close OUT;



# in order to run the script, you should give the server's name in line 7.
# If you wish to first test the script, add a # on line 62 and remove the # from line 73. This way you can see if the error was removed from the html page and if the command to be run is correct (should be printed to the screen).

#use strict;
#my $daemon_log = "/bioseq/bioSequence_scripts_and_constants/daemon.log";
#my $server_name = "";
#my $server_res = "/bioseq/data/results/$server_name/";
#my $server_logs = "/bioseq/data/logs/$server_name/";
#my ($output, $dir, $flag, @output_lines, $line, $log_file);

#1. read dir name and server name.
#2. check if there are results ready in the ouput.html
#2.i.  if there is a line:
#ConSurf calculation is finished:
#than look for error and remove it:
#2.ii. if there is no "finished" line, only remove error:
#
#remove these lines from output.html:
#<p><font size=+3 color='red'>ERROR! ConSurf session has been terminated: </font>
#<br><b>A system error occured during the calculation. Please try to run ConSurf again in a few minutes.</b>
#</p>
#<H3><center>For assistance please <a href="mailto:TAU BioSequence <bioSequence@tauex.tau.ac.il>?subject=ConSurf%20Run%20No:%201205495223">contact us</a> and menti
#
#3.
#open the logs file look for the line:
#going to run qsub command: ssh bioseq@biocluster qsub -q bioseq -e /bioseq/data/results/ConSurf/1205495223/ -o /bioseq/data/results/ConSurf/1205495223/ -N SURF_1205495223 /bioseq/data/results/ConSurf/1205495223/qsub.sh -l walltime=96:00:00
#
#reran it.
#
#my$i=0;
#open D_LOG, $daemon_log;
#while (<D_LOG>){
#    #$i++; print $i."\n";
#    if (/^Terminating (\d{10})\. output error/){
#        $dir = $1;
#        $output = $server_res.$dir."/output.html";
#        open OUTPUT, $output or die "cannot open $output $!";
#        @output_lines = <OUTPUT>;
#        close OUTPUT;
#        open OUTPUT, ">".$output or die "cannot open $output for writing $!";
#        foreach (@output_lines){
#            $line = $_;
#            if (/$server_name calculation is finished:/){
#                $flag = "yes";                
#            }
#            elsif(/ERROR! $server_name session has been terminated:/ or /A system error occured during the calculation/ or /For assistance please.+contact us/ or /^<\/p>/){
#                $line = "";
#            }
#            print OUTPUT $line;
#        }
#        close OUTPUT;
#        
#        # if the calc was not finished, read the log and re-run
#        if ($flag ne "yes"){
#            $log_file = $server_logs.$dir.".log";
#            open LOG, $log_file or die "cannot open $log_file $!";
#            while (<LOG>){
#                chomp;
#                if (/^going to run qsub command: ssh .+ (qsub.+)/){
#                    `$1`;
#                    print $1."\n";
#                    $flag = "found";
#                    last;
#                }
#            }
#            close LOG;
#            if ($flag ne "found"){
#                print "Did not re-run $dir. Command was not found in $log_file\n";
#            }
#        }
#        #last;
#    }
#    $flag = "";
#    @output_lines = ();
#    $log_file = "";
#    
#}
#close D_LOG;
#
