use strict;
use lib "/bioseq/pupkoSVN/tags/guidance.v1.1/www/Selecton";
use lib "/bioseq/bioSequence_scripts_and_constants";
use GENERAL_CONSTANTS;
use codonAlign;

my $Align_param="";
my $CodonTable="";


my $Codons_Seq_File=shift;# Input UNALIGNED codons
my $MSA_Program=shift;    # MAFFT|PRANK|MUSCLE|CLUSTALW
my $CodonAlignment=shift; # Output Codon Alignment
$Align_param=shift;
$CodonTable=shift; # by BioPerl table
# <option value=1>Nuclear Standard
# <option value=15>Nuclear Blepharisma
# <option value=6>Nuclear Ciliate
# <option value=10>Nuclear Euplotid
# <option value=2>Mitochondria Vertebrate
# <option value=5>Mitochondria Invertebrate
# <option value=3>Mitochondria Yeast
# <option value=13>Mitochondria Ascidian
# <option value=9>Mitochondria Echinoderm
# <option value=14>Mitochondria Flatworm
# <option value=4>Mitochondria Protozoan

$CodonTable=1 if ($CodonTable eq "");

my $mafft_prog = GENERAL_CONSTANTS::MAFFT_GUIDANCE;
my $prank_prog = GENERAL_CONSTANTS::PRANK_LECS;
my $clustalw_prog = GENERAL_CONSTANTS::CLUSTALW_LECS;
my $muscle_prog = GENERAL_CONSTANTS::MUSCLE_LECS;


my $AA_Seq_File= $Codons_Seq_File.".AA_TRANSLATE";
my $AA_Align= $AA_Seq_File.".aln";
my $TranslateErrors = $Codons_Seq_File.".TranslateErrors";
my %DNA_AA=();
my @ans=codonAlign::translate_DNA_to_AA($Codons_Seq_File,$AA_Seq_File,$CodonTable,$TranslateErrors,$TranslateErrors,\%DNA_AA);
if ($ans[0] ne "ok")
{
	if ($ans[0] eq "user")
	{
		die "codonAlign::translate_DNA_to_AA ERROR: ".join(" ",$ans[1]);
	}
	elsif ($ans[0] eq "sys")
	{
		die "codonAlign::translate_DNA_to_AA ERROR: ".join(" ",@ans);
	}
}
# Align AA
if (uc($MSA_Program) eq "MAFFT")
{
	my $cmd=$mafft_prog." $Align_param --amino  --quiet ".$AA_Seq_File." > ".$AA_Align;
	print $cmd."\n";
	system ($cmd);
}
elsif (uc($MSA_Program) eq "PRANK")
{
	my $cmd=$prank_prog." $Align_param -noxml -quiet -d=".$AA_Seq_File." -o=".$AA_Align." > ".$AA_Align.".std";# 2>\&1";
	print $cmd."\n";
	system ($cmd);
	system ("cp $AA_Align".".2.fas $AA_Align");
}
elsif (uc($MSA_Program) eq "CLUSTALW")
{
	my $cmd=$clustalw_prog." $Align_param -quiet -infile=".$AA_Seq_File." -outfile=".$AA_Align." -TYPE=PROTEIN > ".$AA_Align.".std";# 2>\&1";
	print $cmd."\n";
	system ($cmd);
}
elsif (uc($MSA_Program) eq "MUSCLE")
{
	my $cmd=$muscle_prog." $Align_param -quiet -in ".$AA_Seq_File." -out ".$AA_Align." -seqtype protein > ".$AA_Align.".std";# 2>\&1";
	print ($cmd);
	system ($cmd);
}

@ans=codonAlign::AA_to_DNA_aligned($AA_Align,$CodonAlignment,\%DNA_AA);
if ($ans[0] ne "ok")
{
	if ($ans[1] eq "user")
	{
		die "AA_to_DNA_aligned ERROR: ".join(" ",@ans)."\n";
	}
	elsif ($ans[1] eq "sys")
	{
		die "AA_to_DNA_aligned ERROR: ".join(" ",@ans)."\n";
	}
}

