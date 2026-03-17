use strict;
use Storable;
use Bio::SeqIO;
#use Bio::TreeIO;
use Bio::Tree::NodeI;
use Bio::Root::Root;
use Bio::Tree::TreeI;
use Bio::Index::Fasta;
use Bio::Index::Swissprot;
use Bio::Seq;
#my $Proteins_ID="Q197F8";
#my $Proteins_ID="003L_IIV3";
my $Proteins_ID=shift;
#my $Proteins_ID="CALM_HUMAN";
#my $Index="/bioseq/data/results/GB_CDS/uniprot_annot/uniprot_annot.bp_index";
#my $Index="/groups/bioseq.home/test_uniprot.dat.bp_index";
my $Index="/bioseq/data/results/GB_CDS/uniprot.dat.bp_index";
fetch_seq_Annotation ($Proteins_ID,$Index);
sub fetch_seq_Annotation{
        my $Proteins_ID=shift;
     #   my $Out_File=shift;
        my $Index=shift;
	my $dbobj = Bio::Index::Abstract->new("$Index");
	#my $index_obj = Bio::Index::Fasta->new($Index_File);
#ACT_SITE,BINDING,CARBOHYD,CA_BIND,COMPBIAS,CROSSLNK,DISULFID,DNA_BIND,LIPID,METAL,MOTIF,NP_BIND,DOMAIN,MET,REGION,SIGPEP,SITE,TRANPEP,TRANS,ZFIN,MOD_RES
	chomp $Proteins_ID;
     #   open (PROTEIN_ANNOTATION,">$Out_File");
        my $seq_obj = $dbobj->fetch($Proteins_ID); #this will return a Bio::Seq object
        #my $seq = $dbobj->get_Seq_by_id($id);
	if ($seq_obj)
	{
		print $seq_obj->seq(),"\n";
		for my $feat_object ($seq_obj->get_SeqFeatures) {          
   			my $primary_tag=join ("",$feat_object->primary_tag);
			if (($primary_tag eq "ACT_SITE") or ($primary_tag eq "BINDING") or ($primary_tag eq "CARBOHYD") or ($primary_tag eq "CA_BIND")  or ($primary_tag eq "COMPBIAS") or ($primary_tag eq "CROSSLNK")  or ($primary_tag eq "DISULFID")  or ($primary_tag eq "DNA_BIND")  or ($primary_tag eq "LIPID")  or ($primary_tag eq "METAL") or ($primary_tag eq " MOTIF") or ($primary_tag eq "NP_BIND")  or ($primary_tag eq "DOMAIN")  or ($primary_tag eq "MET")  or ($primary_tag eq "REGION")  or ($primary_tag eq "SIGPEP")  or ($primary_tag eq "SITE")  or ($primary_tag eq "TRANPEP")  or ($primary_tag eq "TRANS")  or ($primary_tag eq "ZFIN")  or ($primary_tag eq "MOD_RES"))
			{
				print "$primary_tag:\tstart: ",$feat_object->location->start,"\tend: ",$feat_object->location->end,"\t";
				for my $tag ($feat_object->get_all_tags) {
					 for my $value ($feat_object->get_tag_values($tag))
					 {            
	      					print $value," ";
					 }
				}
				print "\n";             
			}
#			print "primary tag: ", $feat_object->primary_tag, "\tstart: ",$feat_object->location->start,"\tend: ",$feat_object->location->end,"\n";
			          
#   			for my $tag ($feat_object->get_all_tags) {             
#      				print "  tag: ", $tag, "\n";             
#      				for my $value ($feat_object->get_tag_values($tag)) {                
#         				print "    value: ", $value, "\n";             
#					print "       start:",$feat_object->location->start," end:",$feat_object->location->end,"\n";
#				}
#			}
		}
		my $anno_collection = $seq_obj->annotation;
		my @annotations = $anno_collection->get_Annotations('dblink');
   			for my $value ( @annotations )
			      {
				# $value is an Bio::Annotation, and has an "as_text" method
      			      	
				my $hash_tree = $value->hash_tree();
				if ($hash_tree->{'database'} eq "PDB")
				{
#					print "  annotation value: ", $value->as_text, "\t";
					print "$hash_tree->{'primary_id'}\t"; #PDB ID
					print "$hash_tree->{'optional_id'}\t"; #Type of Model
					print "$hash_tree->{'comment'}\n"; # Location
#					foreach my $key (keys %{$hash_tree})
#					{
#						print $key,": ",$hash_tree->{$key}," ";
#				        }
#					print "\n";
				}
   			}
		
# 		for my $feat_object ($seq_obj->get_all_SeqFeatures){
#  			my $primary_tag=join ("",$feat_object->primary_tag);
# 			print "$primary_tag:\tstart: ",$feat_object->location->start,"\tend: ",$feat_object->location->end,"\n";
# 			if ($primary_tag eq "PDB")
#  			{
#  				print "$primary_tag:\tstart: ",$feat_object->location->start,"\tend: ",$feat_object->location->end,"\t";
#  				for my $tag ($feat_object->get_all_tags) {
#  					 for my $value ($feat_object->get_tag_values($tag))
#  					 {            
#  	      					print $value," ";
#  					 }
#  				}
#  				print "\n";             
#  			}
# 		}
		
	}
	else
	{
		print "NOT FOUND\n"
	}
}