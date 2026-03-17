#!/usr/bin/perl

use lib "/bioseq/bioSequence_scripts_and_constants/";
#/bioseq/bioSGilad_Server/newServer/exe";
use GENERAL_CONSTANTS;

my $PQS_DIR=GENERAL_CONSTANTS::PQS;
my $PISA_WGET=GENERAL_CONSTANTS::PISA_WGET;
#my $Templates_List_File=GENERAL_CONSTANTS::TEMPLATES_LIST_FILE;
my $PISA_Errors=GENERAL_CONSTANTS::PISA_ERRORS_FILE;

my $WorkingDir=shift;
my $Templates_List_File=shift;
my $Targets_List_File = shift;
#my $Target_PDBID=shift;
#my $Target_pdbChain=shift;

open (TARGET_LIST,$Targets_List_File) || die "Can't open the list of targets '$Targets_List_File' $!";
open (PDB_LIST,"$Templates_List_File") || die "Can't open the List of templates: '$Templates_List_File' $!";
open (ERRORS_PISA,">$WorkingDir/$PISA_Errors") || die "Can't open the PISA Errors file: '$WorkingDir/PISA_Errors' $!";
my $Struct_Counter=0;
# fetch the Target Protein from PISA
while (my $line=<TARGET_LIST>)
{
	chomp ($line);
	$Target_PDBID=substr($line,0,4);
#	print "$Target_PDBID\n";
	if (!-e $WorkingDir."/".lc($Target_PDBID).".mmol")
	{
#		print "fetch_PISA($Target_PDBID);\n";#<STDIN>;
		fetch_PISA($Target_PDBID);
	}
}
close (TARGET_LIST);
#print ERRORS_PISA "START\n";
while ((my $line=<PDB_LIST>) and ($Struct_Counter<50))
{
	#	print "PDB:$PDB\n";<STDIN>;
	chomp ($line);
	$PDB=substr($line,0,4);
#	print "fetch_PDB_file ($PDB);\n";
	if (!-e $WorkingDir."/".lc($PDB).".mmol")
	{
		fetch_PDB_file ($PDB);
		
	}
	if (-e $WorkingDir."/".lc($PDB).".mmol")
	{
		$Struct_Counter++;
	}
}
close (PDB_LIST);
#Validate PISAs
open (TARGET_LIST,$Targets_List_File) || die "Can'[t open the list of targets '$Targets_List_File' $!";
while (my $line=<TARGET_LIST>)
{
    chomp ($line);
    $Target_PDBID=substr($line,0,4);
	$Target_pdbChain=substr($line,4,1);
	system ("cd $WorkingDir; cp -f /bioseq/Gilad_Server/newServer/run1/muscle $WorkingDir; perl /bioseq/Gilad_Server/newServer/exe/CheckPISAFiles.pl $Target_PDBID $Target_pdbChain");
}

sub fetch_PDB_file 
{
	my $PDB=shift;
	# try to copy from local PQS
	my $PQS_File="$PQS_DIR".lc($PDB).".mmol.gz";
	my $Local_Copy_File=$WorkingDir."/".lc($PDB).".mmol";
	if (-e $PQS_File)
	{
		print ERRORS_PISA "Get the PQS $PDB from local DB\n";
		print "zcat $PQS_File > $Local_Copy_File\n";
		system ("zcat $PQS_File > $Local_Copy_File");
		if (!-e $Local_Copy_File){print "[ERROR: CAN'T FIND: $Local_Copy_File\n";}
	}
	# Try to get from PISA
	if ((!-e $Local_Copy_File) or (-z $Local_Copy_File))
	{
		fetch_PISA($PDB);
	}
	# Try to get from PDB
	if ((!-e $Local_Copy_File) or (-z $Local_Copy_File))
	{
		fetch_PDB($PDB);
	}
}
sub fetch_PISA
{
	my $PDB=shift;
	sleep (5);
	my $PISA_Command=$PISA_WGET.$PDB.":1,1"." -a ".$WorkingDir."/".$PISA_Errors." -O ".$WorkingDir."/".lc($PDB).".mmol";
        print ERRORS_PISA "Get the PISA of $PDB: $PISA_Command\n";
	system ($PISA_Command);
	open (PISA_FILE,$WorkingDir."/".lc($PDB).".mmol") || die "Can't open '$WorkingDir/$PDB.mmol' $!";
	my $line=<PISA_FILE>;
	close (PISA_FILE);
	if (($line=~/unavailable/) or ($line=~/not found/) or ($line!~/^ATOM/))
	{
		print ERRORS_PISA "[ERROR]\t$PDB is un availble on PISA\n";
		my $cmd="rm -f $WorkingDir/".lc($PDB).".mmol";
		system ($cmd);
	}
}
sub fetch_PDB
{
	$PDB=shift;
	my $pdb_location=GENERAL_CONSTANTS::PDB_DIVIDED;
	my $pdb_file=$pdb_location.substr(lc($PDB),1,2)."/pdb".lc($PDB).".ent.gz";
	#		print $pdb_file;<STDIN>;
	if (-e $pdb_file)
	{
		my $cmd="zcat $pdb_file > $WorkingDir/".lc($PDB).".mmol";
		print ERRORS_PISA "Copy the PDB of $PDB: $cmd\n"; 
		system ($cmd);
	}
	else
	{
		my $PDB_WGET=GENERAL_CONSTANTS::RCSB_WGET;
		my $cmd=$PDB_WGET."pdb".$PDB.".ent.gz -a ".$WorkingDir."/".$PISA_Errors." -O ".$WorkingDir."/".lc($PDB).".mmol.gz";
		print ERRORS_PISA "Getting the PDB of $PDB from WEB: $cmd\n";
		system($cmd);
		if (-s "$WorkingDir"."/".lc($PDB).".mmol.gz" > 0){system("gunzip $WorkingDir"."/".lc($PDB).".mmol.gz");}
		else {system ("rm -f $WorkingDir"."/".lc($PDB).".mmol.gz");}
	}
}
