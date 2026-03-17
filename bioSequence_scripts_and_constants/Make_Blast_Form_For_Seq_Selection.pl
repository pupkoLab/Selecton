#!/usr/bin/perl

use Bio::SeqIO;
use Bio::AlignIO;
use Bio::Align::AlignI;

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

my $query_file=shift;		
my $working_dir=shift;
my $BLAST_out_file=shift;
my $db_name= shift;
my $Multi_Select=shift; #yes - select many sequences/ no - select one seq only

my $last_round_number=0;
my $found_converged=0;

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
&run_blast($query_file,"$working_dir/$BLAST_out_file_html","HTML");
$last_round_number=get_blast_round("$working_dir/$BLAST_out_file_html");
my $BLAST_Form=$BLAST_out_file."_form.tpl";
&create_blast_form($last_round_number);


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
    my $cmd = 'ssh bioseq@biocluster '."'cd $working_dir; /usr/local/bin/blastpgp -i $protein_seq -e $ESCORE -d $db_file -j $ITERATIONS -v $MAX_HOMOLOGUES_TO_DISPLAY -b $MAX_ALIGNMENT_TO_DISPLAY -o $Blast_Out_File -F $FILTER";
    if ($Output_Type eq "HTML") {$cmd.=" -T T'";} # Blast Result will be formated to HTML
    else {$cmd.=" -T F'";} # Plain Text Format
    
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
# #---------------------------------------------
