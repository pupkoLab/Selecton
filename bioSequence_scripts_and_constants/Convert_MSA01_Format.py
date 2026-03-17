#!/usr/bin/python

import sys, getopt,dendropy

def main(argv):
   inputfile = ''
   outputfile = ''
   in_format = ''
   out_format =''
   interleaved_val =False
   try:
      opts, args = getopt.getopt(argv,"hi:o:in_f:out_f:intrl",["in_file=","out_file=","in_format=","out_format=","interleaved="])
   except getopt.GetoptError:
      print 'Convert_MSA01_Format.py -i <inputfile> -o <outputfile> -in_f <in_format> -out_f <out_format>'
      sys.exit(2)
   for opt, arg in opts:
      if opt == '-h':
         print 'Convert_MSA01_Format.py -i <inputfile> -o <outputfile> -in_f <nexus|phylip|fasta> -out_f <nexus|phylip|fasta> -intrl <interleaved TRUE|FALSE>'
         sys.exit()
      elif opt in ("-i", "--in_file"):
         inputfile = arg
      elif opt in ("-o", "--out_file"):
         outputfile = arg
      elif opt in ("-in_f", "--in_format"):
         in_format = arg
      elif opt in ("-out_f", "--out_format"):
         out_format = arg	 
      elif opt in ("-intrl","--interleaved"):
         interleaved_val = arg=="TRUE"	 
   print 'Input file is ', inputfile
   print 'Output file is ', outputfile
   print 'In format is ', in_format
   print 'Out format is ', out_format
   print 'interleaved_val is ', interleaved_val
   if interleaved_val:
         print 'interleaved is ', interleaved_val

   msa = dendropy.StandardCharacterMatrix.get_from_path(inputfile, in_format, interleaved=interleaved_val)
   msa.write_to_path(outputfile, out_format)
if __name__ == "__main__":
   main(sys.argv[1:])