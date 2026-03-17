#!/usr/bin/perl
use POSIX;
# REMARK: $server_name must be spelled:
# Selecton, ConSurf, ConSeq - as it reads info from these directories

# first: reads the bioseq Q. build a hash. key: the job number. value: stats. R or Q_<no>
use lib "/bioseq/bioSequence_scripts_and_constants";
use GENERAL_CONSTANTS;
use BIOSEQUENCE_FUNCTIONS;
use HandleQueueLecs;
use strict;
my $List_of_Jobs=shift;#GENERAL_CONSTANTS::SUBMITTED_JOBS;
while (1) # ALWAYS RUNNING...
{
# READ THE LIST TO ARRAY @all_lines_in_list AND RESET THE LIST
#my $List_of_Jobs=shift;#GENERAL_CONSTANTS::SUBMITTED_JOBS;
my $List_of_Jobs_FAILED=$List_of_Jobs.".FAILED";
open (LIST_OF_FAILLED_JOBS,">>$List_of_Jobs_FAILED");
#####print "AFTER OPEN\n";
my @new_lines_in_list=();
system ("cp -f $List_of_Jobs $List_of_Jobs".".IN_PROCESS"); # keep a backup before trunc the original file
open (JOBS,"+>>$List_of_Jobs") || die "Can't open '$List_of_Jobs' $!";
#####print "AFTER OPEN2\n";
flock JOBS, 2;
seek JOBS, 0, 0; #rewind the pointer to the beginning
my @all_lines_in_list = <JOBS>; # read the contents into the array
truncate JOBS, 0; # remove all the information, The 0 represents the size of the file that we want
flock JOBS, 8;
close JOBS;
#####print "FINISHED READING\n";
# START PROCESS 
# A. JOBS STILL RUNNING/QUEUED WILL BE ADDED TO @new_lines_in_list
# B. SYSTEM ERRORS REPORTED TO MAIL (and removed from list)
# C. JOBS NOT ON QUEUE AND NOT FAILED WILL BE REPORTED TO MAIL
# D. STATUS OF JOB AND PLACE IN QUEUE IS WRITTEN TO: QUEUE_STATUS FILE IN THE JOB WORKING DIR
# E. RUNNING TIME IS WRITTEN TO: TIME_PASSED FILE IN THE JOB WORKING DIR (if SUBMISSION_TIME exist) 
foreach my $Job_Details (@all_lines_in_list){
	chomp ($Job_Details);
	#------------------------------------
	# getting the info for the jobs
	#------------------------------------
	# ConSurf 1276621160 19:59:29 15-06-2010 qw 1121699
	my ($server_name,$null_dir,$run_number,$time,$date,$status,$dir_path,$qsub_job_no,$run_name);
	my %que_status=();
	get_queue_status(\%que_status);
	######print "$Job_Details\n";#<STDIN>;
	# ConSurf ConSurf_1282651699 15:09:04 24-08-2010 qw 437790
	if($Job_Details=~/^(\w+) ([A-Za-z0-9_]+) (null_)?(\d+) (.+:\d+) (.+\-\d+) (\w+) (\d+)?/){
		$server_name = $1;
		$run_name=$2;
		if ($3) {$null_dir = "null_";}
		else {$null_dir = "";}
		$run_number = $4;
		$time = $5;
		$date = $6;
		$status = $7;
		if ($8) {$qsub_job_no = $8;}
		else {$qsub_job_no ="NONE";}
		##### print "server_name:$server_name\trun_name:$run_name\tnull_dir:$null_dir\trun_number:$run_number\ttime:$time\tdate:$date\tstatus:$status\tqsub_job_no:$qsub_job_no\n";#<STDIN>; # QA
		$dir_path = GENERAL_CONSTANTS::SERVERS_RESULTS_DIR.$server_name."/$run_number"."/";
		$dir_path = $dir_path ."nullModel/" if ($null_dir ne "");
		
		#		get_queue_status(\%que_status);
		
		if (exists $que_status{$qsub_job_no}){ # job is in the queue either running or waiting
			###### print "[OK] FOUND $qsub_job_no on the QUEUE\n";           ## QA PRINT
			if ($que_status{$qsub_job_no}{'STATUS'} ne $status) # Job has ne status, update the status
			{
				$Job_Details="$server_name $run_name $null_dir$run_number $time $date $que_status{$qsub_job_no}{'STATUS'} $qsub_job_no\n"; # update status
				push (@new_lines_in_list,$Job_Details);
			}
			
			#----------------------------------------------------------------------
			# jobs is in the Q, in Q status
			# count the number of the daemon visits to it (not active at the moment)
			#----------------------------------------------------------------------
			else{ # Should be done....
                #                    # if the job was not accepted yet, we output the Q status to the user
                #                    #print LOG "going to substruct time from $time $date\n";
                #                    $ans = &BIOSEQUENCE_FUNCTIONS::subtract_time_from_now($time, $date);
                #                    #print LOG $ans if ($ans ne "OK");
                #                    #print LOG "reply from BIOSEQUENCE_FUNCTIONS::subtract_time_from_now  :  $ans\n";
                #                    $ans = &GENERAL_CONSTANTS::print_Q_status_in_html($dir_path."output.html", $que_number_status{$qsub_job_no}, $ans, "none"); 
                #                    print LOG $ans if ($ans ne "OK");
                #                    #print LOG "reply from GENERAL_CONSTANTS::print_Q_status_in_html  :  $ans\n";
				push (@new_lines_in_list,$Job_Details); # no change in the status
			}
			open (JOB_STATUS,">$dir_path"."QUEUE_STATUS");
			if ($que_status{$qsub_job_no}{'STATUS'} ne "r")
			{
				print JOB_STATUS "Queued (Position in queue: $que_status{$qsub_job_no}{'PLACE'})";
			}
			else
			{
				print JOB_STATUS "Running";
			}
			close (JOB_STATUS);
			if (-e $dir_path."SUBMISSION_TIME")
			{
				open (SUBMISSION_TIME,$dir_path."SUBMISSION_TIME");
				my $submmision_time=<SUBMISSION_TIME>;
				chomp ($submmision_time);
				close (SUBMISSION_TIME);
				#			<!--job_pass-->The time that passed since submitting the query is: 00:00<br> 
				open (TIME_PASSED,">".$dir_path."TIME_PASSED") || die "Can't open $dir_path"."TIME_PASSED' $!";
				my $Time=time;
				######print "CURRENT TIME: $Time\n";
				my $Time_Passed_Sec=$Time-$submmision_time;
#                    				print "$Time_Passed_Sec\n";
				my $Time_In_Min=sprintf ("%.0f", ($Time_Passed_Sec/60));
				my $hr_Passed=floor ($Time_In_Min/60);
				my $Min_Passed=$Time_In_Min-($hr_Passed*60);
				$hr_Passed="0".$hr_Passed if ($hr_Passed<10);
				$Min_Passed="0".$Min_Passed if ($Min_Passed<10);
                    				######## print "$hr_Passed:$Min_Passed written to: $dir_path"."TIME_PASSED\n";
				print TIME_PASSED "$hr_Passed:$Min_Passed\n";
				close (TIME_PASSED);
			}
			
		}
		#---------------------
		# jobs is not in the Q
		#---------------------            
		elsif(!(exists $que_status{$qsub_job_no}))
		{
			### print "[WARNNING] DID NOT FIND $qsub_job_no of $run_name on the QUEUE\n";  ## QA PRINT
			sleep 120; # maybe the run was just finished and the out files were not created yet. # HAIM TO DO - WAS 40
			my $Q_new_ans=""; # Maybe just entered the queue so leave it for next iteration
			$Q_new_ans=`qstat | grep $qsub_job_no`;
			if ($Q_new_ans ne "") # Maybe just entered the queue so leave it for next iteration
			{
				push (@new_lines_in_list,$Job_Details); # leave it for next iteration
			}
			#-------------------------------------------------------------
			# if the run was deleted by the user - remove it from the list
			#-------------------------------------------------------------
			elsif (-e $dir_path."deleted_by_user"){
                #				$_ = "";
			}
			#-----------------------------------             
			# check if it was not ended properly
			#-----------------------------------
			elsif (-e $dir_path."$run_name.END_OK"){
				### print "[STATUS] $run_name FINISHED OK\n";  ## QA PRINT
				# this means that the run was finished through a normal procedure of the calculation methods
				#				$_ = "";  # removing this line from the lines array
			}
			#---------------------------------------------------------------------------------------------
			#if the job is not running, there will be an error when trying to check for it using "checkjob"
			#---------------------------------------------------------------------------------------------
			else{
				if (-e $dir_path."SYS_ERROR")
				{
					open (ERROR,$dir_path."SYS_ERROR");
					my $error=<ERROR>;
					chomp ($error);
					### print "[SYSTEM ERROR] $server_name $run_number $error\n";   ## QA PRINT
					close (ERROR);
					#					$_ = "";  # removing this line from the lines array
					print LIST_OF_FAILLED_JOBS "$Job_Details\tSYSTEM_ERROR\n";
					&report_administrator ($qsub_job_no,$server_name,$run_number,"SYSTEM ERROR",$error);
				}
				elsif (-e $dir_path."USER_ERROR")
				{
					open (ERROR,$dir_path."USER_ERROR");
					my $error=<ERROR>;
					chomp ($error);
					# print "[USER ERROR] $server_name $run_number $error\n";       ## QA PRINT 
					close (ERROR);
					#					$_ = "";  # removing this line from the lines array
				}
				else {  #Unknown reasson
					#					$_ = "";  # removing this line from the lines array
					print LIST_OF_FAILLED_JOBS "$Job_Details\tUNKNOWN_ERROR\n";
					&report_administrator ($qsub_job_no,$server_name,$run_number,"UNKNOWN ERROR","Not found in queue and was not ended, probably not submitted");
					# print "[ATTENTION] $server_name $run_number $run_name was not submitted\n";   ## QA PRINT
				}
			}
		}            
	}
}

# after reading the file, reprint the content to the list, only for lines which were not removed by the daemon
######print "OUT TO: $List_of_Jobs\n";
######open (TEST_HAIM,">/bioseq/bioSequence_scripts_and_constants/TEST_HAIM") || die "Can't open TEST_HAIM";
######print TEST_HAIM "HELLO HAIM\n";
open (JOBS,">>$List_of_Jobs") || die "Can't open '$List_of_Jobs' $!";
#flock JOBS, 2;
#	 print "NEW LIST:\n"; # QA
foreach my $JobLeft (@new_lines_in_list){
#	if ($JobLeft=~/.+/){
		print JOBS "$JobLeft\n";
		######print "JOB LEFT: $JobLeft\n"; # QA
		######print TEST_HAIM "$JobLeft\n";
#	}
	}    
#flock JOBS, 8;
close JOBS;
######close (TEST_HAIM);

#system ("mv $List_of_Jobs.NEW $List_of_Jobs");
#close LOG;
	sleep 120; # wait 2 min between iterations - was 1 min
#$add_null = "";
#%que_status = ();
#@er_ans = ();
close (LIST_OF_FAILLED_JOBS);
}


sub report_administrator
{
	 my $qsub_job_no = shift;
	 my $server_name = shift;
	 my $run_number = shift;
	 my $error_type = shift;
	 my $error = shift;
	 my $email_subject = "'$error_type has occurred on $server_name'";
	 my $email_message = "'$error_type has occurred on $server_name: $run_number.\\nERROR: $error.'";
	 my $Admin_Email=GENERAL_CONSTANTS::ADMIN_EMAIL;
	 my $Send_Email_Dir=GENERAL_CONSTANTS::SEND_EMAIL_DIR_IBIS;
	 my $userName=GENERAL_CONSTANTS::ADMIN_USER_NAME;
	 my $userPass=GENERAL_CONSTANTS::ADMIN_PASSWORD;
	 my $smtp_server=GENERAL_CONSTANTS::SMTP_SERVER;
	 my $sender="Monitor jobs LECS \<bioSequence\@tauex.tau.ac.il\>";
	 my $msg = $Send_Email_Dir.'/sendEmail.pl -f \''.$sender.'\' -t \''."bioSequence\@tauex.tau.ac.il".'\' -u '.$email_subject.' -xu '.$userName.' -xp '.$userPass.' -s '.$smtp_server.' -m '.$email_message;
	 chdir $Send_Email_Dir;
	 # print $msg;    ## QA PRINT
	 my $email_system_return = `$msg`;
	 # print $email_system_return; ## QA PRINT
}
#sub report_error{
#    my $qsub_job_no = shift;
#    print LOG "Terminating $run_number. ";
#    $user_email = &HandleQueue::report_error_to_user($dir_path, $server_name, $run_number.$add_null, $run_number.$null_dir.".log", $run_number, "daemon.pl", $dir_path_null."output.html", $qsub_job_no);
#    print LOG "output error message to: ".$dir_path_null."output.html to email: $user_email\n";    
#}

sub get_queue_status {
	my $Q_stat_ref=shift;
	my $qstat_cmd="qstat -xml | grep -P 'JB_job_number|JB_name|<state' | perl -pe 's\@\\s*</?JB_job_number>\\n?\@\@g; s\@</?JB_name>\\n?\@\@g; s\@\\s</?state>\@\@g' |sort -k1 |"; # sorted by submission time
#	print "$qstat_cmd\n";<STDIN>; # QA
	open (QSTAT,$qstat_cmd);
	# 429279      ConSurf_1282208746     r</state>
	my $place_on_line=1;
	while (my $job_in_q=<QSTAT>)
	{
		chomp ($job_in_q);
		my @details=split(/\s+/,$job_in_q);
		my $PID=$details[0];
		my $RUN_NAME=$details[1];
		my $STATUS=$details[2];
		if ($STATUS=~/(.*)<\/state>/){$STATUS=$1;}
#		if ($STATUS=~/(.*)<\/state>/){$STATUS=$1;}
#		print "Q_stat_ref->{$PID}{'RUN_NAME'}=$RUN_NAME\n"; # QA
#		print "Q_stat_ref->{$PID}{'STATUS'}=$STATUS;\n";    # QA
		$Q_stat_ref->{$PID}{'RUN_NAME'}=$RUN_NAME;
		$Q_stat_ref->{$PID}{'STATUS'}=$STATUS;
		if ($STATUS ne "r")
		{
			$Q_stat_ref->{$PID}{'PLACE'}=$place_on_line;
			$place_on_line++;
		}
	}
	close (QSTAT);
}
