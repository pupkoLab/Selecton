
######################################################################
sub print_data_files{
   # creating a file to hold the sequences names, as we can't send a pointer to the run_calc script
# ------ storable on -------
   # the key is the same string as the variable name in the script Selecton_run_calc, so that the
   # retriving process will be easy.
   print LOG "\nEntered print_data_files. going to create hash\n";
   my %run_data = ();   
   $run_data{run_name} = $run_name; 
   $run_data{WorkingDir} = $WorkingDir; 
   $run_data{WWWdir} = $WWWdir;
   
   
   $run_data{epsilonPrecision} = $epsilonPrecision; 
   $run_data{query_seq_name_to_run} = $query; 
   $run_data{optimizeBL} = $optimizeBL; 
   $run_data{querySeqFoundinMSA} = $querySeqFoundinMSA; 
   $run_data{tree_faq} = $tree_faq; 
   $run_data{method} = $method; 
   $run_data{SysErrorDef} = $SysErrorDef; 
   $run_data{ErrorDef} = $ErrorDef; 
   $run_data{ContactDef} = $ContactDef; 
   $run_data{fileDna_aligned} = $fileDna_aligned; 
   $run_data{treeUpload} = $treeUpload; 
   $run_data{OutHtmlFile} = $OutHtmlFile; 
   $run_data{cgi_log_file} = $OutLogFile; 
   $run_data{OutLogFile} = $QsubLogFile; 
   $run_data{fileName_amino_aligned} = $fileName_amino_aligned; 
   $run_data{OutputURL} = $OutputURL; 
   $run_data{estimated_run_time} = $estimated_run_time; 
   $run_data{sequences_names_file} = $sequences_names_file; 
   $run_data{selecton_log_dir} =$Logs_dir;
   if ($upload_MSA_file_dna eq "") {$run_data{upload_MSA_file_dna} = "no";}
      else {$run_data{upload_MSA_file_dna} = "USER_DNA_ALIGNED_FILE";} 
   if ($upload_unaligned_file_dna eq "") {$run_data{upload_unaligned_file_dna} = "no";}
      else {$run_data{upload_unaligned_file_dna} = "USER_DNA_UNALIGNED_FILE";}
   if ($upload_TREE_file ne "") {$run_data{upload_TREE_file} = "GIVEN";}
      else {$run_data{upload_TREE_file} = "NOT_GIVEN";}
   if ($upload_PDB_file ne "" or $FORM{pdb_ID} ne "") {$run_data{was_Pdb_uploaded} = "yes";}
    else {$run_data{was_Pdb_uploaded} = "no";}
   if ($FORM{pdb_ID} ne "") {
      $run_data{PdbFileNameUnc} = $PdbFileNameUnc;
      $run_data{PdbPrefix} = $PdbPrefix;
      $run_data{pdb_data} = $pdb_data;
      $run_data{clustal_aligned_file} = $clustal_aligned_file
   }
   else{
      $run_data{PdbFileNameUnc}= "NOT_GIVEN";
      $run_data{PdbPrefix} = "NOT_GIVEN";
      $run_data{pdb_data} = "NOT_GIVEN";
      $run_data{clustal_aligned_file} = "NOT_GIVEN";
   }
   print LOG "print_data_files : hash contains ".(keys %run_data)." keys. Going to Store in ".$WorkingDir.$runCalcInput."\n";
   
   unless (open INPUT, ">".$WorkingDir.$runCalcInput){
      print LOG "cannot open ".$WorkingDir.$runCalcInput." $!\n";
      exit;
   }
   print INPUT "\n";
   close INPUT;
   chmod 0755, $WorkingDir.$runCalcInput;
   $! = "";
   unless(store \%run_data, $WorkingDir.$runCalcInput)
   { print LOG "\ncannot store $!\n";
    exit;
   }
   else{
      print LOG "print_data_files : managed to store! $! \n";
   }
   store \%FORM, $WorkingDir.$FormInput; # when storable off, no need for this file

# ------ storable on -------  
   unless (open SEQ_NAMES, ">".$WorkingDir.$sequences_names_file){
      &sys_error_exit("cannot open the file ".$WorkingDir.$sequences_names_file." for writing $!\n");
   }
   my $index=0;
   foreach(@sequences_names){
      print SEQ_NAMES $index." $_\n";
      $index++;
   }
   close SEQ_NAMES;
   chmod 0755, $WorkingDir.$sequences_names_file;
   chmod 0600, $WorkingDir.$runCalcInput;
}