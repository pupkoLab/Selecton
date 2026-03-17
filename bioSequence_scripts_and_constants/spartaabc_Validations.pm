package spartaabc_Validations; #don't forget: a package must end with a return value (1; in the end)!!!!!

use strict;
use warnings;
use Bio::TreeIO;
use Bio::SeqIO;
use Bio::Tree::TreeFunctionsI;
use List::MoreUtils qw(uniq);
use Try::Tiny;



################################# taxa check ##################################
sub check_taxa_match
{
	my ($seq_taxa_ref,$tree_taxa_ref) = @_;
	my @intersection_errors = ();
	if((! defined $seq_taxa_ref) or (! defined $tree_taxa_ref))
	{
		push(@intersection_errors,"Some of the taxa arrays were not defined");
		return(\@intersection_errors);
	}
	my %taxa_hash;
	foreach my $seq_taxon (@$seq_taxa_ref)
	{
		$taxa_hash{$seq_taxon} = 1;
	}
	foreach my $tree_taxon (@$tree_taxa_ref)
	{
		if(exists $taxa_hash{$tree_taxon})
		{
			$taxa_hash{$tree_taxon} = $taxa_hash{$tree_taxon} + 1;
		}
		else
		{
			$taxa_hash{$tree_taxon} = 1;
		}
	}
	
	foreach my $taxon (keys %taxa_hash)
	{
		if($taxa_hash{$taxon} != 2)
		{
			push(@intersection_errors,"Sequence data and tree do not share the same taxa. For example '$taxon'");
		}
	}
	my $num_taxa = scalar(keys %taxa_hash);
	
	return(\@intersection_errors,$num_taxa);
}


################################## Sequence related ##################################
sub validate_seq
{
	my ($seq_file,$seq_type,$is_MSA) = @_;
	my %taxon_to_seq;
	my @seq_errors = ();
	my $max_seq_length = 0;
	my $min_seq_length = 'NA';
	open (my $in, "<", $seq_file) or do
	{
		push(@seq_errors, "System error, cannot open seq file, please try again later");
		return (0,\@seq_errors);
	};

	my $fasta_line = <$in>;
	while ($fasta_line=~/^\s*$/) # to deal with empty lines at the beginning of file
	{
		$fasta_line = <$in>;
	}
	
	my @seq_headers_original_order = ();
	my %hash_of_unique_diff_seqs; # will help count how many sequences are different from each other
	
	while (defined $fasta_line) 
	{
		chomp $fasta_line;
		$fasta_line =~ s/^\s+|\s+$//g; # trim line
		if (substr($fasta_line,0,1) ne ">") 
		{
			push (@seq_errors , "Sequence data seem not to be in FASTA format");
			last;
		}
		my $header = substr($fasta_line,1);
		# read seq until next header
		$fasta_line = <$in>;
		my $seq = "";
		while ((defined $fasta_line) and (substr($fasta_line,0,1) ne ">" )) 
		{
			chomp $fasta_line;
			$fasta_line =~ s/^\s+|\s+$//g; # trim line
			$seq .= $fasta_line;
			$fasta_line = <$in>;
		}
		
		# obtain the maximal sequence length
		my $seq_length = length($seq);
		my $seq_length_no_gaps = $seq_length;
		$seq_length_no_gaps =~ s/[\-\_]//g;
		if ($seq_length_no_gaps > $max_seq_length)
		{
			$max_seq_length = $seq_length_no_gaps;
		}
		if ($min_seq_length eq 'NA') # first time we update the min seq
		{
			$min_seq_length = $seq_length_no_gaps;
		}
		elsif ($seq_length_no_gaps < $min_seq_length)
		{
			$min_seq_length = $seq_length_no_gaps;
		}
		
		# validate sequence type
		my $seq_is_ok = validate_seq_type($seq,$seq_type,$is_MSA);
		if ($seq_is_ok ne "OK")
		{
			push (@seq_errors,"The sequence '$header' contains non $seq_type characters '$seq_is_ok'");
		}
		
		$taxon_to_seq{$header} = $seq;
		if (exists $hash_of_unique_diff_seqs{$seq})
		{
			$hash_of_unique_diff_seqs{$seq} = $hash_of_unique_diff_seqs{$seq} + 1;
		}
		else
		{
			$hash_of_unique_diff_seqs{$seq} = 1;
		}
		push(@seq_headers_original_order,$header);
	}
	# close file
	close ($in);
	
	# in case this is an MSA - let's check all lengths are the same:
	if($is_MSA eq "Yes")
	{
		my $length_of_first = length($taxon_to_seq{$seq_headers_original_order[0]});
		foreach my $taxon (@seq_headers_original_order)
		{
			my $curr_length = length($taxon_to_seq{$taxon});
			if ($curr_length != $length_of_first)
			{
				push (@seq_errors,"Sequences are aligned but not all sequences have the same length");
			}
		}
	}
	
	my @uniq_seq_errors = uniq(@seq_errors);
	
	my $number_of_unique_sequences = keys (%hash_of_unique_diff_seqs);
	
	return ($min_seq_length,$max_seq_length,\@uniq_seq_errors,\@seq_headers_original_order,\%taxon_to_seq,$number_of_unique_sequences); 
}


sub validate_seq_type
{
	my ($seq,$type,$is_MSA)=@_;
	
	if (($is_MSA eq 'No') and ($seq =~ m/([\-\_])/)) # unaligned seqs are not allowed to have '-'
	{
		return "'$1'";
	}
	
	if (uc ($type) eq "DNA")
	{
		if ($seq =~ m/([^ACTGN\-URYKMSWBDHV\?\*\_X]+)/i) # this crazy alphabet is based on the lib's nucleotide.cpp
		{
			return "'$1'";
		}
	}
	
	if (uc ($type) eq "AA")
	{
		if ($seq =~ m/([^ACDEFGHIKLMNPQRSTVWYX\-]+)/i)
		{
			return "'$1'";
		}
	}
	
	return "OK";
}



################################## tree related ##################################

sub validate_input_tree
{
	my ($in_tree_file) = @_;
	
	my @tree_errors = ();
	my @tree_taxa = ();
	
	### check if there is a tree in the file ###
	my $input;
	try 
	{
		$input = new Bio::TreeIO(-file => $in_tree_file, -format => "newick");
	} catch 
	{
		push(@tree_errors,"No legal tree file provided");
	};
	
	if(@tree_errors > 0)
	{
		return (\@tree_errors);
	}
	
	my $tree;
	try
	{
		$tree = $input->next_tree;
	} catch 
	{
		push(@tree_errors,"Tree is not in Newick format");
	};
	
	if(@tree_errors > 0)
	{
		return (\@tree_errors);
	}
	
	### check that there are branch lengths ###
	my $root = $tree->get_root_node;
	my $root_internal_id = $root->internal_id();
	my @all_tree_nodes = $tree->get_nodes();
	foreach my $node ( @all_tree_nodes ) 
	{
		my $node_internal_id = $node->internal_id();
		if ($node_internal_id == $root_internal_id)
		{
			next; # no need to test the branch length of the root - if exists we remove it anyhow
		}
		my $b_length = $node->branch_length();
		if ((! defined $b_length) or ($b_length eq ""))
		{
			push(@tree_errors,"Tree doesn't have all branch lengths");
			return (\@tree_errors);
		}
		if ($b_length !~ m/^(\d+(\.\d+)?)$|^(\d+(\.\d+)?)[Ee](\^)?([+-]?\d+(\.\d+)?)$/)
		{
			push(@tree_errors,"Tree seems to contain illegal lengths, for example '$b_length'");
			return (\@tree_errors);
		}
	}
	
	### check that the tree is rooted ###
	#my @root_immediate_children = $root->each_Descendent;
	#if(@root_immediate_children != 2)
	#{
	#	push(@tree_errors,"Tree is unrooted");
	#	return (\@tree_errors);
	#}
	
	### make sure branches are not scientific ###
	foreach my $node ($tree->get_nodes()) 
	{
		my $len = $node->branch_length();
	  	if(defined $len)
	  	{
			$node->branch_length(sprintf("%f",$len)); # convert branch lengths to decimal (deals with scientific)
		}
	}
	
	### get extant taxa names ###
	my @taxa = $tree->get_leaf_nodes;
	foreach my $taxon (@taxa)
	{
		my $curr_taxon_desc = $taxon->id();
		push(@tree_taxa,$curr_taxon_desc);
	}
	
	my $clean_tree_string = $tree->as_text('newick');
	my ($clean_tree_string_no_bp,$is_changed_bp) = remove_bootstrap_values($clean_tree_string);
	my ($clean_tree_string_no_bp_no_internal, $is_changed_internal_nodes) = remove_internal_node_names($clean_tree_string_no_bp);
	
	return (\@tree_errors, $clean_tree_string_no_bp_no_internal, $is_changed_bp, $is_changed_internal_nodes, \@tree_taxa);

}


sub remove_bootstrap_values 
{
   	my ($tree_string) = @_;
   	
   	my $changed = "no";
   	if ($tree_string =~ m/\)\d*\.?\d+\:/) 
   	{
      	$tree_string =~ s/\)\d*\.?\d+\:/\)\:/g; #replace bootstrap values  which look like this: ((A:0.02,B:0.03)40:0.3);
		$changed = "yes";
   	}
   	if ($tree_string =~ m/\d*\.?\d+\[\d*\.?\d+\]/) 
	{
		$tree_string =~ s/(\d*\.?\d+)\[\d*\.?\d+\]/$1/g; #replace bootstrap values  which look like this:(A:0.4,(B:0.1,C:0.1):0.3[40]);
		$changed = "yes";
	}
	return ($tree_string, $changed);
}


sub remove_internal_node_names 
{
	my ($tree_string) = @_;
   	
   	my $changed = "no";
   	if ($tree_string =~ m/\)(.*?)\:/) 
   	{
		if ((defined $1) and (length $1>0)) {$changed = "yes: '$1'";}
		if ($tree_string =~ m/\)[\w\.]+;/) {$changed = "yes";}
      	$tree_string =~ s/\)(.*?)\:/\)\:/g;  # replace internal node names ((A:0.02,B:0.03)Internal:0.3);
       	$tree_string =~ s/\):?[\w\.]+;/\);/g;      # if there is a root name/length-after-the-root - remove it
   	}
   	# TODO: still need to take care for the case of internal node without branch length
	return ($tree_string, $changed);
}

1;
