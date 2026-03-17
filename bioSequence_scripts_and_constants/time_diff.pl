use POSIX;
my $submmision_time=shift;
chomp ($submmision_time);
#			<!--job_pass-->The time that passed since submitting the query is: 00:00<br> 
my $Time=$^T;
my $Time_Passed_Sec=$Time-$submmision_time;
print "$Time_Passed_Sec\n";
my $Time_In_Min=sprintf ("%.0f", ($Time_Passed_Sec/60));
print "MIN:$Time_In_Min\n";
my $hr_Passed=floor($Time_In_Min/60);
#my $hr_Passed=sprintf ("%.0f", ($Time_In_Min/60)) if ($Time_In_Min>60);
#$hr_Passed=$hr_Passed-1 if ($Time_In_Min<60 and $Time_In_Min>30)
print "HR:$hr_Passed\n";
my $Min_Passed=$Time_In_Min-($hr_Passed*60);
$hr_Passed="0".$hr_Passed if ($hr_Passed<10);
$Min_Passed="0".$Min_Passed if ($Min_Passed<10);
print "$hr_Passed:$Min_Passed\n";
