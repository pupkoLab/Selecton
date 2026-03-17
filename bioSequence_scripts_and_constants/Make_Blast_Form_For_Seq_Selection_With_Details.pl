#!/usr/bin/perl

use Bio::SeqIO;
use Bio::AlignIO;
use Bio::Align::AlignI;
use lib "/bioseq/Gilad_Server";
use GeneralFunctions;
use lib "/bioseq/bioSequence_scripts_and_constants";
use lib "/bioseq/ConSurf";
use parseFiles;
use lib "/bioseq/pupkoSVN/trunk/www/bioSequence_scripts_and_constants";
use MSA_parser;
use TREE_parser;
use GENERAL_CONSTANTS;
use BIOSEQUENCE_FUNCTIONS;
use CONSURF_CONSTANTS;
use HandleQueue;
use pdbParser;
use BlastResultsForm;
use Storable;
use strict;
use BLAST_DEFAULTS;
use ConSeq_gradesPE_and_Outputs;

my $query_file=shift;		
my $working_dir=shift;
my $BLAST_out_file=shift;
my $db_name= shift;
my $Multi_Select=shift; #yes (default) - select many sequences / no - select one seq only
my $Compact=shift; # no - (default) - all the blast form is shown / yes - collapsible menue, each protein is a one line  
my $self_php=shift; # yes (default) the php submit to itself and create file that contains the selected seq id / no - create the form without action
my $Min_Overlap_Percent=shift;
my $Min_ID=shift;
my $Sending_Server=shift;
my $last_round_number=0;
my $found_converged=0;
my $Templates_File="List_of_Templates";
print $Sending_Server;
if ($Multi_Select eq "") {$Multi_Select="yes";}
if ($Compact eq "") {$Compact="no";}
if ($self_php eq "") {$self_php="yes";}
my $db_file="";
if ($db_name eq "SWISS-PROT")
{
	$db_file=GENERAL_CONSTANTS::SWISSPROT_DB;
}
elsif ($db_name eq "UniProt")
{
	$db_file=GENERAL_CONSTANTS::UNIPROT_DB;
}
elsif ($db_name eq "CLEAN_UNIPROT")
{
	$db_file=GENERAL_CONSTANTS::CLEAN_UNIPROT_DB;
}
elsif ($db_name eq "UNIREF90")
{
	$db_file=GENERAL_CONSTANTS::UNIREF90_DB;
}
elsif ($db_name eq "NR_PROT_DB")
{
	$db_file=GENERAL_CONSTANTS::NR_PROT_DB;
}
elsif ($db_name eq "CULLED_PDB")
{
	$db_file=GENERAL_CONSTANTS::CULLED_PDB;
}
elsif ($db_name eq "PDB")
{
	$db_file=GENERAL_CONSTANTS::PDB_DUNBRACK;
}
else
{
	exit ("Suppurted DataBase are: SWISS-PROT / UniProt/ CLEAN_UNIPROT / UNIREF90 / NR_PROT_DB / CULLED_PDB / PDB\n");
} 
# create the seqres fasta file, run blast and create form so user can select sequences
my $BLAST_out_file_html=$BLAST_out_file.".htm";
my $Form_Selected_Seq_ID_File=$BLAST_out_file.".User_Selection";
my $BLAST_last_round=$BLAST_out_file.".Last_Round";
my @Templates_PDB=(); # PDB IDs
my %Templates_PDB_Descriptions=(); # {$s_name}->{"DESCR"} DESCRIPTION, {$s_name}->{"E_VAL"} = E-Value, {$s_name}->{"IDENTITY"} = IDENTITY;{$s_name}->{"SIMILARITY"} = SIMILARITY; {$s_name}->{"SEQ"}=AAseq; {$s_name}->{"Q_AlignmentLength"}=$Q_AlignmentLength; {$s_name}->{"S_AlignmentLength"}=$S_AlignmentLength;
my %Templates_Alignments=(); # Hold alignments


my $BLAST_Form=$BLAST_out_file."_form.php";
if ($Compact eq "yes")
{
	&run_blast($query_file,"$working_dir/$BLAST_out_file","PlainText");
	if (($db_name eq "CULLED_PDB") or ($db_name eq "PDB"))
	{
		Find_Good_Templates($query_file,"$working_dir/$BLAST_out_file",$Min_Overlap_Percent,$Min_ID);
		parse_blast_alignment();
		&print_start_php_form("$working_dir/$BLAST_Form");
		&print_templates_menue_links("$working_dir/$BLAST_Form");
		&collect_all_relevant_templates("$working_dir/$Templates_File");
		if ($self_php eq "yes") {&print_end_php_form("$working_dir/$BLAST_Form","$working_dir/$Form_Selected_Seq_ID_File");}
	}
}
else
{
	&run_blast($query_file,"$working_dir/$BLAST_out_file_html","HTML");
	$last_round_number=get_blast_round("$working_dir/$BLAST_out_file_html");
	&create_blast_form($last_round_number);
}


####
# &add_form_to_output ();
#         while (!-e "$VARS{working_dir}/$VARS{Form_Selected_Seq_ID_File}") # User did not choose his sequences
#         {
#            sleep (1);
#         }
#         open FORM,">$VARS{working_dir}/$VARS{BLAST_Form}"; # Reset The Form after selection was made
#         close (FORM);
#         close OUTPUT;
#         &remove_form();
#         open OUTPUT, ">>$VARS{working_dir}/$VARS{output_page}" or &exit_on_error('sys_error',"create_output_php : could not open the file $VARS{working_d
# ir}/$VARS{output_page} for writing $!");
# #       $VARS{FINAL_sequences} = "query_final_homolougs.fas";
#         &remove_html_tags("$VARS{working_dir}/$VARS{BLAST_out_file_html}","$VARS{working_dir}/$VARS{BLAST_out_file}");
#         $VARS{unique_seqs}=choose_final_homologoues_according_user(\%blast_hash);
#         print_message_to_output("$VARS{unique_seqs} sequences were selected for the analysis. You can observed the selected sequences <A HREF=\"$VARS{FINAL_sequences_html}\" TARGET=Seq_for_Analysis>here</A>.");



# SUBROUTINES #
################
sub run_blast{
    my $protein_seq=shift; # The Seq file
    my $Blast_Out_File=shift; # The output File
    my $Output_Type=shift; #The output can be in HTML format or plain text
    
    my $ESCORE=BLAST_DEFAULTS::ESCORE;
    my $ITERATIONS=BLAST_DEFAULTS::ITERATIONS;
    my $MAX_HOMOLOGUES_TO_DISPLAY=BLAST_DEFAULTS::MAX_HOMOLOGUES_TO_DISPLAY;
    my $MAX_ALIGNMENT_TO_DISPLAY=BLAST_DEFAULTS::MAX_ALIGNMENT_TO_DISPLAY;
    my $FILTER=BLAST_DEFAULTS::FILTER;
    
    if (!defined $Output_Type) {$Output_Type="PlainText";}
    if (!-e "$protein_seq" or -z "$protein_seq"){
            exit_on_error('sys_error',"run_blast : the file $protein_seq was not created");
        }
    my $cmd = 'ssh bioseq@lecs '."'cd $working_dir; /opt/Bio/ncbi/bin/blastpgp -i $protein_seq -e $ESCORE -d $db_file -j $ITERATIONS -v $MAX_HOMOLOGUES_TO_DISPLAY -b $MAX_ALIGNMENT_TO_DISPLAY -o $Blast_Out_File -F $FILTER";
    if ($Output_Type eq "HTML") {$cmd.=" -T T'";} # Blast Result will be formated to HTML
    else {$cmd.=" -T F'";} # Plain Text Format
#    print "$cmd";<STDIN>;
    my $ans = `$cmd`;
    if (!-e "$Blast_Out_File" or (-e "$Blast_Out_File" and -z "$Blast_Out_File")){
        retutn ("run_blast : run of blast fail. $Blast_Out_File is zero or not exists");
    }
    else
    {
    	return "OK";
    }
}


sub get_blast_round{
   my $blast_file=shift;
   my $last_round_number=0;
   my $found_converged=0;

   my @ans = parseFiles::get_blast_round($blast_file);
   if ($ans[0] eq "err"){
        return("sys_error: extract_round_from_blast : $ans[1]");
   }
   elsif($ans[0] eq "no_hits"){
        my $err = "No Blast hits were found.  You may try to";
        if ($db_name eq "SWISSPROT"){
                $err.=":<br>1. run your query using UniProt database.<br>2. ";
        }
        $err.= " increase the Evalue.<br>";
        return ("user_error: $err");
   }
   else{
        $last_round_number = $ans[0];
        $found_converged = $ans[1];
   }
   return $last_round_number;
}

sub parse_blast_alignment{
	my $blast_vs_PDB=shift;
	open (BLAST_OUTPUT,$blast_vs_PDB);
	my $line;
	my $PDB;
	while ($line=<BLAST_OUTPUT>)
	{
		if ($line=~/>/)
		{
			last;
		}
		else
		{
			print $line;
		}
	}
	my $Alignment=$line;
	while ($line=<BLAST_OUTPUT>)
	{
		if ($line=~/>([A-Za-z0-9]{5})/)
		{
			$Templates_Alignments{$PDB}=$Alignment;
			$PDB=$1;
			$line =~ s/ /&nbsp;/g;
			$line =~ s/Sbjct:/$PDB:/;
			$Alignment=$line;
			$Alignment.="<BR>";
			$line=<BLAST_OUTPUT>;
		}
		else
		{
			$line =~ s/ /&nbsp;/g;
			$line =~ s/Sbjct:/$PDB:/;
			if ($line=~/Database/)
			{
				last;
			}
			$Alignment.=$line;
			$Alignment.="<BR>";
		}
	}
	close (BLAST_OUTPUT);
	$Templates_Alignments{$PDB}=$Alignment;
}
#---------------------------------------------
sub Find_Good_Templates 
{
	my $Query_Seq_File=shift;
	my $Blast=shift;
	my $Min_Overlap_Percent=shift;
	my $Min_ID=shift;
	print "Min_Overlap_Percent:$Min_Overlap_Percent\tMin_ID:$Min_ID\n";
	if ($Min_Overlap_Percent eq "") {$Min_Overlap_Percent=CONSURF_CONSTANTS::PDB_FRAGMENT_MINIMUM_LENGTH;}
	if ($Min_ID eq "") {$Min_ID=CONSURF_CONSTANTS::PDB_FRAGMENT_MINIMUM_IDENTITY;}
	
	my @ans=();
    if ($Sending_Server eq "Gilad")
	{
		my $Min_Overlap_Length="60";
		@ans=ConSeq_gradesPE_and_Outputs::Find_Good_Templates_Min_Length($Query_Seq_File,$Blast,$Min_Overlap_Percent,$Min_Overlap_Length,$Min_ID,\@Templates_PDB,\%Templates_PDB_Descriptions);
	}
    else
	{
		@ans=ConSeq_gradesPE_and_Outputs::Find_Good_Templates($Query_Seq_File,$Blast,$Min_Overlap_Percent,$Min_ID,\@Templates_PDB,\%Templates_PDB_Descriptions);
	}
    my $Num_Of_Templates;
	if ($ans[0] eq "OK")
	{
		$Num_Of_Templates=keys(%Templates_PDB_Descriptions)+1;
		#if ($Num_Of_Templates>0)
		#{
			#foreach my $PDB (@Templates_PDB)
			#{
			#	print OUTPUT "$PDB - $Templates_PDB_Descriptions{$PDB}<br>";
			#}
		#}
		#else
		#{
		#	print LOG "No Templates Were Found\n";
		#}
	}
	else 
	{
		&exit_on_error('sys_error',"ConSeq_gradesPE_and_Outputs::Find_Good_Templates FAILED: @ans");
	}
	return ($Num_Of_Templates);	
}

sub create_blast_form{
   my $blast_iteration=shift;
   my @ans=BlastResultsForm::MakeForm("$working_dir/$BLAST_out_file_html",$blast_iteration,"$working_dir/$BLAST_Form","$working_dir/$Form_Selected_Seq_ID_File",$db_name,$Multi_Select);
   if 	($ans[0] eq "OK") {return "OK";}
   else {return ("sys_error: @ans");}
}

# 
# #---------------------------------------------
# # read the blast result and extract last roun number (if exists)
# # create a "shorter" blast file - to include only the information from blast's last round
# sub extract_round_from_blast{
#     my $last_round_number = 0;
#     my $found_converged = 0;
#     my $ret = "";
# 
#     my @ans = parseFiles::get_blast_round("$working_dir/$BLAST_out_file");
#     if ($ans[0] eq "err"){
#         return ("sys_error: extract_round_from_blast : $ans[1]");
#     }
#     elsif($ans[0] eq "no_hits"){
#         my $err = "No Blast hits were found.  You may try to";
#         if ($db eq "SWISS-PROT"){
#             $err.=":<br>1. run your query using UniProt database.<br>2. ";
#         }
#         $err.= " increase the Evalue.<br>";
#         retunt ("user_error: $err");
#     }
#     else{
#         $last_round_number = $ans[0];
#         $found_converged = $ans[1];
#     }
#     # if there is more than 1 round, extract blast hits only from the last round
#     if ($last_round_number>1){
#         @ans = parseFiles::print_blast_according_to_round("$working_dir/$BLAST_out_file", $last_round_number, "$working_dir/$BLAST_last_round");
#         if ($ans[0] eq "err"){
#             return ("sys_error: extract_round_from_blast : $ans[1]");
#         }
#         if (-e "$working_dir/$BLAST_last_round" and !-z "$working_dir/$BLAST_last_round"){
#             my $cmd = "mv $BLAST_last_round $BLAST_out_file";
#             chdir $working_dir;
#             `$cmd`;
# 	    return "OK";
#         }
#         else{
#             retutn "extract_round_from_blast : the file $working_dir/$BLAST_last_round was not created. The hits will be collected from the original blast file";
#         }
# 	
#     }
# }

sub print_start_php_form {
	my $Output=shift;
	open OUTPUT,">>$Output" or return ("Failed to open '$Output' $!");
	print OUTPUT <<EndOfHeader;
<!DOCTYPE HTML PUBLIC "-//W3C//DTD HTML 4.01//EN"
"http://www.w3.org/TR/html4/strict.dtd">
	
<!DOCTYPE HTML PUBLIC "-//W3C//DTD HTML 4.01 Transitional//EN"
"http://www.w3.org/TR/html4/loose.dtd">
		
<!DOCTYPE HTML PUBLIC "-//W3C//DTD HTML 4.01 Frameset//EN"
"http://www.w3.org/TR/html4/frameset.dtd">

<html>

<head>
<title>Please Select the structure for analysis</title>
<script type="text/javascript" src="http://consurftest.tau.ac.il/javascript_functions.js"></script>
<script src="http://consurftest.tau.ac.il/clmenu.js" type="text/javascript"></script>
<link href="http://consurftest.tau.ac.il/clmenu.css" type="text/css" rel="stylesheet">
<link rel="stylesheet" type="text/css" href="http://consurftest.tau.ac.il/text_8_7.css">
<HEADER_END>
</head>
EndOfHeader
	if ($self_php eq "yes")
	{
		print OUTPUT "<\?php\n";
		print OUTPUT "\$selected_seq = \$_POST[\"MarkedSeq\"];\n";
		print OUTPUT "if (!isset(\$_POST['submit'])) { // if page is not submitted to itself echo the form\n";
		print OUTPUT "\?>\n";

		print OUTPUT "<div id=\"Select_MSA_Seq\">\n";
		print OUTPUT "<form name=\"Select_Blast_Hit\" id=\"Select_Blast_Hit\" method=\"post\" action=\"<\?php echo \$PHP_SELF;?>\">\n";
		print OUTPUT "<H1 align=center><font color='red'> Please choose sequences for analysis</font></h1>\n";
		print OUTPUT "<FONT FACE= \"Courier New\">\n";
	}
	close (OUTPUT);
}

sub print_end_php_form {
	my $Output=shift;
	my $Selected_Seq_File=shift;
	open OUTPUT,">>$Output" or return ("Failed to open '$Output' $!");
	print OUTPUT <<EndOfOuput2;
<input type=\"submit\" value=\"submit\" name=\"submit\">
<\?
} 
else 
	{
		\$fh = fopen("$Selected_Seq_File", 'w') or die("Can't open file");
		fwrite (\$fh,"\$selected_seq");
		fclose(\$fh);
	}
\?>
EndOfOuput2
	close OUTPUT;
}		
	
sub collect_all_relevant_templates{
	my $List_Of_Templates=shift;
	open (LIST_OF_TEMPLATES,">$List_Of_Templates") || return "Make_Blast_Form_For_Seq_Selection_With_Details: collect_all_relevant_templates Can't open '$List_Of_Templates' File: $!";
	foreach my $PDB (@Templates_PDB)
	{
		my $PDB_ID=substr($PDB,0,4);
		my $CHAIN_ID=substr($PDB,4,1);
		print LIST_OF_TEMPLATES "$PDB_ID\t$CHAIN_ID\n";
	}
	close (LIST_OF_TEMPLATES);
}

# #---------------------------------------------
sub print_templates_menue_links{
	my $Output=shift;
	my $Num_Of_Templates=keys(%Templates_PDB_Descriptions)+1;
	open OUTPUT,">>$Output" or return ("Failed to open '$Output' $!");
	if ($Sending_Server ne "Gilad")
	{
		if ($Num_Of_Templates>0) {print OUTPUT "Please select the sequence for analysis<BR>\n";}
		else {print OUTPUT "Sorry, No homologues were found for analysis<BR>\n";}
	}	
	
	print OUTPUT "<div class=\"mC\">\n";
	
	if ($Num_Of_Templates>0)
	{
		my $PDB_Counter=1;
		foreach my $PDB (@Templates_PDB)
		{
			my $PDB_ID=substr($PDB,0,4);
			my $PDB_CHAIN=substr($PDB,4,1);
			my $Overlapping_Mutations;
		##	if ($Sending_Server eq "Gilad")
		##	{
		##		$Overlapping_Mutations=print_OverlapMutations_Data($PDB);
		##	}
			print OUTPUT "<div class=\"mH\"></div>\n";
			if ($PDB_Counter==1)
			{
				print OUTPUT "<span class=\"mH1\"\"><input type=\"radio\"  value=\"$PDB_ID$PDB_CHAIN"."_".$Templates_PDB_Descriptions{$PDB}{'UNIPROT_ID'}."\" name=\"MarkedSeq\" id=\"$PDB_ID$PDB_CHAIN\" checked>";
				
			}
			else
			{
				print OUTPUT "<span class=\"mH1\"\"><input type=\"radio\"  value=\"$PDB_ID$PDB_CHAIN"."_".$Templates_PDB_Descriptions{$PDB}{'UNIPROT_ID'}."\" name=\"MarkedSeq\" id=\"$PDB_ID$PDB_CHAIN\">";
			}	
		#	<span class=\"mSpacer\"></span> # AFTER THE PDB SPAN
			print OUTPUT "<FONT FACE= \"Courier New\"> PDB:".$PDB_ID." CHAIN: $PDB_CHAIN "."</span> | </FONT>\n";
			print OUTPUT "\t<span class=\"mH2\" onclick=\"toggleMenu(\'Prot_".$PDB."_Align\')\"><FONT FACE= \"Courier New\">Show Alignment</span> | </FONT>\n";
			print OUTPUT "\t<span class=\"mH2\" onclick=\"toggleMenu(\'Prot_".$PDB."_Details\')\"><FONT FACE= \"Courier New\">Show PDB Details</span>($Overlapping_Mutations)</FONT>\n";
			print OUTPUT "\t\t<div id=\'Prot_".$PDB."\' class=\"mL\"><span id=\'Prot_".$PDB."_Results\'></span></p></a></div>\n";
			print OUTPUT "\t\t<div id=\'Prot_".$PDB."_Align\' class=\"mL\"><FONT FACE= \"Courier New\">".$Templates_Alignments{$PDB}."</FONT></div>\n";
			
			if ($Sending_Server eq "Gilad")
			{
				print OUTPUT "\t\t<div id=\'Prot_".$PDB."_Details\' class=\"mL\">".print_PDB_details($PDB)."<br>\n".	"&nbsp;&nbsp;&nbsp;".$Overlapping_Mutations." on the structure of $PDB_ID chain: $PDB_CHAIN See Details <A href=\"Mutations_List.Overlaps_on_".$PDB.".log\" TARGET=Mutations_Log_window> here<\A>"."</div>\n";
			}
			else
			{
				print OUTPUT "\t\t<div id=\'Prot_".$PDB."_Details\' class=\"mL\">".print_PDB_details($PDB)."</div>\n";
			}			
			$PDB_Counter++;
		}
	}
	print OUTPUT "</div>\n";
	
}
sub print_Alignment{
	my $PDB=shift;
	my $Alignment="";
	open (BLAST_OUTPUT,"$working_dir/$BLAST_out_file");
	while (my $line=<BLAST_OUTPUT>)
	{
		if ($line=~/>$PDB/)
		{
			$Alignment.=$line;
			$line=<BLAST_OUTPUT>;
			while ($line !~ />/)
			{
				$Alignment.=$line;
				$line=<BLAST_OUTPUT>;
			}	
		}
	}
	close (BLAST_OUTPUT);
	return ($Alignment);
}
sub parse_blast_alignment{
	open (BLAST_OUTPUT,"$working_dir/$BLAST_out_file");
	my $line;
	my $PDB;
	while ($line=<BLAST_OUTPUT>)
	{
		if ($line=~/>/)
		{
			last;
		}
		else
		{
			print $line;
		}
	}
	my $Alignment=$line;
	while ($line=<BLAST_OUTPUT>)
	{
		if ($line=~/>([A-Za-z0-9]{5})/)
		{
			$Templates_Alignments{$PDB}=$Alignment;
			$PDB=$1;
			$line =~ s/ /&nbsp;/g;
			$line =~ s/Sbjct:/$PDB:/;
			$Alignment=$line;
			$Alignment.="<BR>";
			$line=<BLAST_OUTPUT>;
		}
		else
		{
			$line =~ s/ /&nbsp;/g;
			$line =~ s/Sbjct:/$PDB:/;
			if ($line=~/Database/)
			{
				last;
			}
			$Alignment.=$line;
			$Alignment.="<BR>";
		}
	}
	close (BLAST_OUTPUT);
	$Templates_Alignments{$PDB}=$Alignment;
}
sub print_PDB_details{
	my $PDB=shift;
	my $PDB_ID=substr($PDB,0,4);
	my $PDB_CHAIN=substr($PDB,4,1);
	my $PDB_URL=GENERAL_CONSTANTS::PDB_DB;
	my $PROTEOPEDIA_URL=GENERAL_CONSTANTS::PROTEOPEDIA;
	my $Details="";
	$Details.="&nbsp;&nbsp;&nbsp;<b>PDB ID:</b> $PDB_ID Chain: $PDB_CHAIN<br>";
	$Details.="&nbsp;&nbsp;&nbsp;<b>\%Identity between query and PDB:</b> ".$Templates_PDB_Descriptions{$PDB}{'IDENTITY'}."<BR>";
	$Details.="&nbsp;&nbsp;&nbsp;<b>\%Similarity between query and PDB:</b> ".$Templates_PDB_Descriptions{$PDB}{'SIMILARITY'}."<BR>";
	$Details.="&nbsp;&nbsp;&nbsp;<b>PSI-blast E-Value:</b> ".$Templates_PDB_Descriptions{$PDB}{'E_VAL'}."<BR>";
	$Details.="&nbsp;&nbsp;&nbsp;<b>Length of alignment overlap with query:</b> ". $Templates_PDB_Descriptions{$PDB}{'Q_AlignmentLength'}."<BR>";
	$Details.="&nbsp;&nbsp;&nbsp;<b>Length of alignment overlap with PDB:</b> " .$Templates_PDB_Descriptions{$PDB}{'S_AlignmentLength'}."<BR>";
	$Details.="&nbsp;&nbsp;&nbsp;<b>Descriptions:</b> ".$Templates_PDB_Descriptions{$PDB}{'DESCR'}."<BR>";
	$Details.="&nbsp;&nbsp;&nbsp;<b>Accession ID:</b> ".$Templates_PDB_Descriptions{$PDB}{'UNIPROT_ID'}."<BR>";
	$Details.="&nbsp;&nbsp;&nbsp;Learn more about the protein on <A HREF= \'".$PROTEOPEDIA_URL.lc($PDB_ID)."\' TARGET=Proteopedia_window>Proteopedia</A> | <A HREF= \'".$PDB_URL.lc($PDB_ID)."\' TARGET=PDB_window>PDB</A>";
	return ($Details);
}
sub print_OverlapMutations_Data{
	my $PDB_ID_and_Chain=shift;
	my $Blast;
	my $pdb_ID=substr($PDB_ID_and_Chain,0,4);
	my $Protein_Chain_ID=substr($PDB_ID_and_Chain,-1);
	if ($Compact eq "yes")
	{
		$Blast="$working_dir/$BLAST_out_file";
	}
	else
	{
		$Blast="$working_dir/$BLAST_out_file_html";
	}
	my @ans=GeneralFunctions::Overlap_Mutations_Data_Seq_PDB($PDB_ID_and_Chain,$working_dir,$Blast);
	#my @ans=GeneralFunctions::Overlap_Mutations_Data_PDB($PDB_ID_and_Chain,$working_dir);
# 	print @ans;<STDIN>;
	if ($ans[0] eq "OK") 
	{
		return $ans[1];
		#return "&nbsp;&nbsp;&nbsp;".$ans[1]."on the structure of $pdb_ID chain: $Protein_Chain_ID See Details <A href=\"Mutations_List.Overlaps_on_".$PDB_ID_and_Chain.".log\" TARGET=Mutations_Log_window> here<\A>";
	}
	else
	{
		print $ans[1];
	}
}
