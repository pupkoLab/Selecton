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
#use lib "/bioseq/Selecton";
use lib "/selecton/site/perl";
use codonAlign_msa;

my $DNAinput = shift;
my $DNAFinal = shift;
my $workingDir = shift;
my $codonTableIndex = shift;
my $sequences_names_file = shift;
my $AA_file = shift;
my $outputHtml = shift;
my $WWWdir = shift;

my @ans;
my @sequences_names = (); # This array will hold the names of the sequences, as it appears in the input file.
@ans = codonAlign_msa::DNA_checkLegal_and_create_AAFile($DNAinput, $DNAFinal, $workingDir, $codonTableIndex, \@sequences_names, $AA_file, $outputHtml, $WWWdir);

if ($ans[0] ne 'ok') {
    print "user, $ans[1]";
    exit(1);
}

unless (open SEQ_NAMES, ">".$workingDir.$sequences_names_file){
    print "system, cannot open the file ".$workingDir.$sequences_names_file." for writing";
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

