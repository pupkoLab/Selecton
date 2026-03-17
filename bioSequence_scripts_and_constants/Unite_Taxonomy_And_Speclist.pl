# Take the speclist file downloaded from http://www.uniprot.org/docs/speclist and unite it with nodes.dmp species downloaded from NCBI: ftp://ftp.ncbi.nih.gov/pub/taxonomy/taxdump.tar.gz

my $speclist=shift;
my $Taxonomy_Nodes=shift;
my $log=shift;
open (LOG,">$log");
my %Species_Tax_ID=();
my %Data;
open (NODES,$Taxonomy_Nodes);
while (my $line=<NODES>) # First round collect all species
{
    #	tax_id                                  -- node id in GenBank taxonomy database
    #    parent tax_id                           -- parent node id in GenBank taxonomy database
    #    rank                                    -- rank of this node (superkingdom, kingdom, ...)
    #    embl code                               -- locus-name prefix; not unique
    #    division id                             -- see division.dmp file
    #    inherited div flag  (1 or 0)            -- 1 if node inherits division from parent
    #    genetic code id                         -- see gencode.dmp file
    #    inherited GC  flag  (1 or 0)            -- 1 if node inherits genetic code from parent
    #    mitochondrial genetic code id           -- see gencode.dmp file
    #    inherited MGC flag  (1 or 0)            -- 1 if node inherits mitochondrial gencode from parent
    #    GenBank hidden flag (1 or 0)            -- 1 if name is suppressed in GenBank entry lineage
    #    hidden subtree root flag (1 or 0)       -- 1 if this subtree has no sequence data yet
    #    comments                                -- free-text comments and citations

	my @line=split ("\t|\t",$line);
	my $tax_id=$line[0];
	my $rank=$line[4];
	my $parent_tax_id=$line[2];
#	print "*$tax_id*\t*$rank*\t*$parent_tax_id*\n";<STDIN>; # QA
	if ($rank eq "species")
	{
		$Species_Tax_ID{$tax_id}=$tax_id;
#		print "$tax_id: SPECIES\n";
	}
	$Data{$tax_id}=$line;
}
close (NODES);
#print "START LOOP 2\n";
open (NODES,$Taxonomy_Nodes);
while (my $line=<NODES>) # Second round collect all species up the tree
{
    #	tax_id                                  -- node id in GenBank taxonomy database
    #    parent tax_id                           -- parent node id in GenBank taxonomy database
    #    rank                                    -- rank of this node (superkingdom, kingdom, ...)
    #    embl code                               -- locus-name prefix; not unique
    #    division id                             -- see division.dmp file
    #    inherited div flag  (1 or 0)            -- 1 if node inherits division from parent
    #    genetic code id                         -- see gencode.dmp file
    #    inherited GC  flag  (1 or 0)            -- 1 if node inherits genetic code from parent
    #    mitochondrial genetic code id           -- see gencode.dmp file
    #    inherited MGC flag  (1 or 0)            -- 1 if node inherits mitochondrial gencode from parent
    #    GenBank hidden flag (1 or 0)            -- 1 if name is suppressed in GenBank entry lineage
    #    hidden subtree root flag (1 or 0)       -- 1 if this subtree has no sequence data yet
    #    comments                                -- free-text comments and citations

	my @line=split ("\t|\t",$line);
	my $tax_id=$line[0];
	my $rank=$line[4];
	my $parent_tax_id=$line[2];
#	print "*$tax_id*\t*$rank*\t*$parent_tax_id*\n";<STDIN>; # QA
	if ($rank ne "species")
	{
		while ((!defined $Species_Tax_ID{$parent_tax_id}) and ($parent_tax_id !=1))
		{
#			print "IN LOOP FOR $tax_id Parent: $parent_tax_id\n"; # QA
			my $father_data=$Data{$parent_tax_id};
			my @father_data=split ("\t|\t",$father_data);
			$rank=$father_data[4];
			$parent_tax_id=$father_data[2];
		}
		if ($parent_tax_id !=1)
		{
			print LOG "Found the specieis of $tax_id:$parent_tax_id\n";
			$Species_Tax_ID{$tax_id}=$parent_tax_id;
		}
# QA
		else
		{
			print LOG "GIVE UP: DID NOT FIND species for $tax_id\n";
		}
	}

}

open (SPECLIST,$speclist);
while (my $line=<SPECLIST>)
{
	chomp $line;
	if ($line=~/^[A-Za-z0-9]+/)
	{
		my @line=split (/\s+/,$line);
		my $Suffix=$line[0];
		my $Tax_ID=$line[2];
		$Tax_ID=~s/://;
		if (defined $Species_Tax_ID{$Tax_ID})
		{
			print "$line\t$Species_Tax_ID{$Tax_ID}\n"
			}
		else
		{
			print "$line\tDONT_KNOW\n";
		}
	}
}

