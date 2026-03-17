use Getopt::Long;

my ($BLAST_PROG,$DATABASE,$IN,$OUT,$M);
GetOptions(
		   # Mandatory Argumants
		   "p=s"=>\$BLAST_PROG,    # PDB File
		   "d=s"=>\$DATABASE,      # Chain ID
		   "i=s"=>\$IN,            # Output Path
		   "o=s"=>\$OUT,           # Output Path
		   "m=s"=>\$M,             
		   );

if ($BLAST_PROG eq "blastp")
{
	print "/opt/Bio/ncbi/bin/blastall -p blastp -i $IN -d $DATABASE -v 500 -b 500 -o $OUT -m $M -F F\n";
	system ("/opt/Bio/ncbi/bin/blastall -p blastp -i $IN -d $DATABASE -v 500 -b 500 -o $OUT -m $M -F F");
}
elsif ($BLAST_PROG eq "blastpgp")
{
	print "/opt/Bio/ncbi/bin/blastpgp -i $IN -e 0.001 -d $DATABASE -j 2 -v 500 -b 500 -o $OUT -F F -m $M\n";
	system ("/opt/Bio/ncbi/bin/blastpgp -i $IN -e 0.001 -d $DATABASE -j 2 -v 500 -b 500 -o $OUT -F F -m $M");
}
