use strict;
#use lib "/bioseq/Programs/BioPerl-1.6.0/*";
use lib "/opt/rocks/lib/perl5/site_perl/5.8.8";
use Bio::SeqIO;
#use Bio::TreeIO;
use Bio::Tree::NodeI;
use Bio::Root::Root;
use Bio::Tree::TreeI;
use Bio::Index::Fasta;
use Bio::Index::Swissprot;
use Bio::Seq;
use lib "/bioseq/bioSequence_scripts_and_constants";

use GENERAL_CONSTANTS;

#my $Proteins_ID="Q197F8";
#my $Proteins_ID="003L_IIV3";
my $Protein_ID=shift;
my $Out=shift;
#my $Proteins_ID="CALM_HUMAN";
#my $Index="/bioseq/data/results/GB_CDS/uniprot_annot/uniprot_annot.bp_index";
#my $Index="/groups/bioseq.home/test_uniprot.dat.bp_index";
my $Index=GENERAL_CONSTANTS::UNIPROT_DAT_INDEX;


my $SEQ=fetch_seq ($Protein_ID,$Index);
if ($Out ne "")
{
	#print "printing to $Out\n";
	open (OUT, ">$Out") || die "Can not open '$Out' $!";
	print OUT $SEQ;
 	close OUT;
}
sub fetch_seq{
        my $Proteins_ID=shift;
        my $Index=shift;
	my $dbobj = Bio::Index::Abstract->new("$Index");
	chomp $Proteins_ID;
	my $seq_obj = $dbobj->fetch($Proteins_ID); #this will return a Bio::Seq object
	my $Seq_FASTA="";
	if ($seq_obj)
	{
		$Seq_FASTA=">".$seq_obj->accession()."|".$seq_obj->id()."\n";
		$Seq_FASTA.=$seq_obj->seq()."\n";
	#	print ">",$seq_obj->accession(),"|",$seq_obj->id(),"\n";
	#	print $seq_obj->seq(),"\n";
	}	
	return $Seq_FASTA;
}