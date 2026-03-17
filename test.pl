#!/powerapps/share/centos7/perl/perl-5.28.1/bin/perl

my ($dir) = @ARGV;
my $FILE = $dir."/"."test.txt";
#print $FILE;
open(FH, ">$FILE")||die("Cannot open file:".$!);
close(FH);