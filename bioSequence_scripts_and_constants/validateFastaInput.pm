#!/usr/bin/perl 
##############################################################################################
package validateFastaInput;
##############################################################################################
# Ofer Chay 04/2016 oferchay@yahoo.com
##############################################################################################
use strict;
use warnings;
use Bio::SeqIO;


##############################################################################################
# input - string - the file name to validate
# input - integer - limit of file size in bytes , or zero if no limit
# input - integer - limit of num of seqences allowed in the file, or zero if no limit
# input - integer - limit of sequence length , or zero if no limit
# output - string - "OK" or error message
##############################################################################################
sub validateFastaFile
{
	my $fname 			= shift; 	# input - string - the file name to validate
	my $limit_FileSize	= shift;	# input - integer - limit of file size in bytes , or zero if no limit
	my $limit_numOfSeqs	= shift;	# input - integer - limit of num of seqences allowed in the file, or zero if no limit
	my $limit_SeqLen	= shift;	# input - integer - limit of sequence length , or zero if no limit

	my $msgRunLocally	= "<br>To run Selecton on this dataset, please download Selecton and run locally";
	if ($limit_FileSize > 0)
	{
		my $size = getFileSize($fname);
		if ($limit_FileSize < $size)
			#{return "file size exceeds limit: $fname , size: $size , limit: $limit_FileSize"}
			{return "file size ($size bytes) exceeds the upper limit of $limit_FileSize bytes".$msgRunLocally}
	}

	if ($limit_numOfSeqs > 0)
	{
		my $numOfSeqs = getNumOfSeqsInFastaFile($fname);
		if ($limit_numOfSeqs < $numOfSeqs)
			#{return "num of sequences exceeds limits: $fname , numOfSeqs: $numOfSeqs, limit: $limit_numOfSeqs"}
			{return "num of sequences ($numOfSeqs sequences) exceeds the upper limit of $limit_numOfSeqs sequences".$msgRunLocally}
	}

	if ($limit_SeqLen > 0)
	{
		my $maxSeqLen = getMaxSeqLenInFastaFile($fname);
		if ($limit_SeqLen < $maxSeqLen)
			#{return "length of longest sequence exceeds limits: $fname , maxSeqLen: $maxSeqLen, limit: $limit_SeqLen"}
			{return "length of longest sequence ($maxSeqLen) exceeds the upper limit of $limit_SeqLen nucleotides".$msgRunLocally}
	}

	return "OK";
}
##############################################################################################
sub getFileSize
{
	my $fname 	= shift;
	return -s $fname;
}
##############################################################################################	
sub getNumOfSeqsInFastaFile
{
	my $fname 	= shift;
	my $seqCount	= 0;
	my $inFile  = Bio::SeqIO->new('-file' => $fname , '-format' => 'Fasta');
	
	while ( my $seqObj = $inFile->next_seq() ) 
	{
		$seqCount++;
	} 
	
	return $seqCount
}
##############################################################################################
sub getMaxSeqLenInFastaFile
{
	my $fname 	= shift;
	my $maxLen	= 0;
	my $inFile  = Bio::SeqIO->new('-file' => $fname , '-format' => 'Fasta');
	
	while ( my $seqObj = $inFile->next_seq() ) 
	{
		 my $mySequence = $seqObj->seq();
		 my $myLength = length($mySequence);
		if ($maxLen < $myLength)
		{
			$maxLen = $myLength
		}
	} 
	
	return $maxLen
}
##############################################################################################
1;

