sub change_tree_file_names{
   
   my $ref_sequences_names = shift;
   my $new_tree_mode = shift;    # change_to_numbers OR change_to_sequences
   my $input_tree = shift;
   my $output_tree = shift;
   my ($tree, $err);
   
   unless (open TREE, $input_tree){
      if ($new_tree_mode eq "change_to_numbers") {
         return "change_tree_file_names : can not open file $input_tree for reading.";}
      else{
         print LOG "could not open the file $input_tree for reading. the tree file will be presented with numbers\n";
         return;}
   }
   #check validity of input tree file
   if ($new_tree_mode eq "change_to_numbers"){
      print LOG "\nchange_tree_file_names : reading tree file\n";
      while (<TREE>){
         if ((/.+\r.+;/)||(/.+\n.+;/)){
            $err = "Return or newLine charachters were found inside the tree file.";
            return "An Error was found in your input tree file: $err<br>Please note: The input tree file should be written in one line. See <a href=\"$tree_faq\">Selecton accepted format</a> for more info.<br>\nPlease correct your input tree file and re-submit your query.<br>\n", "change_tree_file_names :: $err";
         }
         
         # chooping last ^M or \n
         elsif((/^\(.+:.+\).*;\r$/)||(/^\(.+:.+\).*;\n$/)){
            chop;
         }
         # if there is more than one tree - extracting the first tree
         if(/(.+:.+;)(.+)/){
            print OUTPUT "\n<p><ul><li><font color='red'><b>Warning:</b></font> There is more than one tree in your <a href=$userTree_copy>input tree file</a>. The first tree will be used for calculations.</li></ul></p>\n";
            $tree = $1;
            while ($tree =~ m/(.+\;)(.+)/){
               $tree = $1;
            }        
         }
        
         elsif(/^\(.+\).*;$/){
            $tree=$_;
         }
         else{
            $err = "The input tree file is not in a legal format.\n";
            return "An Error was found in your input tree file:<br>$err See <a href=\"$tree_faq\">Selecton accepted format</a> for more info.<br>\nPlease correct your input tree file and re-submit your query.<br>", "change_tree_file_names :: $err";
         }         
      }
      print LOG "change_tree_file_names : tree input is legal\n";
   }
   else{
      $tree = <TREE>;
   }
   close TREE;
   
   
   my @tree_arr = split(/\(/, $tree);
   my @sub_tree = ();
   my @temp_arr;
   my $sub_counter = 0;
   
   # building the array @sub_tree, so that each cell will hold maximum one sequence name
   for(my $i=0; $i<@tree_arr; $i++){
      if ($tree_arr[$i] ne ""){
         $tree_arr[$i] = "(".$tree_arr[$i];
      }
      if ($tree_arr[$i] =~ m/.*,.+/){
         @temp_arr = split(/,/, $tree_arr[$i]);
         foreach (@temp_arr){
            $sub_tree[$sub_counter] = $_.",";
            $sub_counter++;
         }
      }
      else{
         $sub_tree[$sub_counter] = $tree_arr[$i];
         $sub_counter++;        
      }
   }

   # rebuilding the tree, this time replacing the sequences names with the names found in the DNA input file
   my $final_tree = "";
   my ($exp, $rest_of_exp, $new_rest_exp);
   my $seq_found = "no";
   for (my $k=1; $k<@sub_tree; $k++){
      #in this part we wish to split the expression to 2 parts; left part : (?seq_name ; right part: all the rest       
      if ($sub_tree[$k] ne ""){
         if ($sub_tree[$k] =~ m/(.+)(:.+)/){
            $exp = $sub_tree[$k];
            $rest_of_exp = "";
            while ($exp =~ m/(.+)(:.+)/){
               $exp = $1;
               $rest_of_exp = $2.$rest_of_exp;
            }
         }
           # in case the expression is of format:  seq_name:distance,
         elsif($sub_tree[$k] =~ m/(.+)(\);.+)/){
            $exp = $1;
            $rest_of_exp = $2;
            while ($exp =~ m/(.+)(\))/){
               $exp = $1;
               $rest_of_exp = $2.$rest_of_exp;
            }
         }
         #  in case the expression is of format:  seq_name)*,
         elsif($sub_tree[$k] =~ m/(.+)(\)?.+)/){
            $exp = $1;
            $rest_of_exp = $2;
            while ($exp =~ m/(.+)(\))/){
               $exp = $1;
               $rest_of_exp = $2.$rest_of_exp;
            }            
         }
         # if the length (value after the ":") is equal to zero, we replace it with a very small value,
         # because the selecton.exe cannot calculate trees with zeros
         $new_rest_exp = "";
         while($rest_of_exp =~ m/(.?:)(\d\.?\d*)(.+)/){
            if(!($2>0) && !($2<0)){
               $rest_of_exp = $3;
               $new_rest_exp .= $1."0.000000001";
            }
            else{
               $rest_of_exp = $3;
               $new_rest_exp .= $1.$2;
            }
         }
         $new_rest_exp .=$rest_of_exp;
         $rest_of_exp = $new_rest_exp;
         
         $exp =~ m/(\(?)(.+)/;
         if ($new_tree_mode eq "change_to_numbers"){
            for (my $in=1; $in<=($#$ref_sequences_names+1); $in++){               
               $seq_found = "no";
               if ($ref_sequences_names->[$in] eq $2){
                  $seq_found = "yes";
                  $final_tree.= $1.$in.$rest_of_exp;
                  last;
               }               
            }                        
            if ($seq_found eq "no") {
            # in case a sequence was found in the tree and not in the DNA file            
               return "The sequence name: \"$2\" was found in your tree file, but was not found in your DNA input file.<br>When submitting an input tree file, sequence names of both inputs must be identical. See <a href=\"$tree_faq\">Selecton accepted format</a> for more info.<br>\nPlease correct your input files and re-submit your query.<br>\n","change_tree_file_names : the sequence name $2 appears in tree file, does not appear in DNA input file";
            }
         }
         else{
            $final_tree.= $1.$ref_sequences_names->[$2].$rest_of_exp;
         }
      }       
       #an empty cell stands for a "(" sign
      else{
         $final_tree.= "(";
      }
   }
   if ($final_tree =~ m/,$/){
      chop $final_tree;
   }
   
   unless (open NEW_TREE, ">".$output_tree){
      return "change_tree_file_names:: cannot open file $output_tree for writing.";
   }
   print LOG "change_tree_file_names : printing edited tree to file $output_tree and chmod it.\n";
   print NEW_TREE $final_tree;
   close NEW_TREE;
   chmod 0755, $output_tree;   
}