#!/usr/bin/perl -w

print "oferTest start\n";

use strict;
use lib "/bioseq/ConSurf";
use lib "/bioseq/bioSequence_scripts_and_constants";
use lib "/bioseq/pupkoSVN/trunk/www/bioSequence_scripts_and_constants";
use lib "/groups/bioseq.home/";
use GENERAL_CONSTANTS;
use BIOSEQUENCE_FUNCTIONS;
use CONSURF_CONSTANTS;

use ConSeq_gradesPE_and_Outputs_ofer;


#ConSeq_gradesPE_and_Outputs::ConSeq_PDF_Output("$VARS{working_dir}/$VARS{gradesPE}","$VARS{working_dir}/$VARS{Colored_Seq_PDF}",$Protein_Length,"HHPred 3D model");
#ConSeq_gradesPE_and_Outputs_ofer::ConSeq_PDF_Output("/bioseq/data/results/ConSurf/1475241550/consurf.grades","/bioseq/data/results/ConSurf/1475241550/Multicolored_Seq.php.ofer.php",462,"HHPred 3D model");
ConSeq_gradesPE_and_Outputs_ofer::ConSeq_PDF_Output("/bioseq/data/results/ConSurf/1477485673/consurf.grades","/bioseq/data/results/ConSurf/1477485673/Multicolored_Seq.php.ofer.php",816,"HHPred 3D model");

print "oferTest end\n";
