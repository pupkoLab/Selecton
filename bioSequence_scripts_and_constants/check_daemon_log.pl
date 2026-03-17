my $log=shift;
open (LOG,$log) || die "Can't open the daemon log file: '$log': $!\n";
while (my $line=<LOG>)
{
	chomp ($line);
	if ($line=~/(.*)output error message to: (\/bioseq\/data\/results\/.*\/.*\/)output.html(.*)/)
	{
		my $path=$2;
		if (!-e "$path"."END_OK")
		{
			if (!-e "$path"."deleted_by_user")
			{
				print "[ERROR] $line\n";
			}
		}
	}
	else
	{
		print "[UNRECOGNIZE] $line\n";
	}

}
