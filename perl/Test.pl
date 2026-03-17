use strict;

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

print 'OK, ';
exit(0);
