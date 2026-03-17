use strict;
use Storable;
use Bio::SeqIO;
use Bio::Tree::NodeI;
use Bio::Root::Root;
use Bio::Tree::TreeI;
use lib "/selecton/bioSequence_scripts_and_constants";
use GENERAL_CONSTANTS;
use SELECTON_CONSTANTS;
use BIOSEQUENCE_FUNCTIONS;
use TREE_parser;
#use lib "/bioseq/Selecton/external_scripts";
use lib "/selecton/site/perl";
#use lib "/bioseq/Selecton";
use codonAlign_msa;

my $DNAinput = shift;	    # the DNA unaligned file
my $msa_output = shift;	    # a file that will hold the MSA
my $workingDir = shift;
my $DNA_aligned_file = shift;   # The final output, DNA aligned file
my $outputHtml = shift;         # the html file, used to report of errors to the user
my $MSA_type = shift; #new-shlomtzion
my $WWWdir = shift;
my $codonTableIndex = shift;    # Number that denotes codon table    
my $sequences_names_file = shift;
    
my @ans;
my @sequences_names = (); # This array will hold the names of the sequences, as it appears in the input file.

@ans = codonAlign_msa::DNA_align($DNAinput, $msa_output, $workingDir, $DNA_aligned_file, $outputHtml, $MSA_type, $WWWdir, $codonTableIndex, \@sequences_names);

if ($ans[0] ne 'ok') {
    print "user, $ans[1]";
    exit(1);
}

unless (open SEQ_NAMES, ">".$workingDir.$sequences_names_file){
  print ("system, cannot open the file ".$workingDir.$sequences_names_file." for writing \n");
  exit(1);
}

my $index=0;
foreach(@sequences_names){
  print SEQ_NAMES $index." $_\n";
  $index++;
}
close SEQ_NAMES;
chmod 0755, $workingDir.$sequences_names_file;

print 'OK, ';


