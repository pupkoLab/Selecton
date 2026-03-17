#!/usr/bin/perl

package CoPAP_CONSTANTS; #don't forget: a package must end with a return value (1; in the end)!!!!!
use lib "/bioseq/bioSequence_scripts_and_constants/";
use GENERAL_CONSTANTS;

# constants to use when sending e-mails using the server admin's email address.
use constant PARAM_FILE =>              "run_param";
use constant USER_MSA_FILE_NAME =>      "msa_file.msa";
use constant USER_TREE_FILE_NAME =>     "user_tree.txt";
use constant MAX_UPLOAD_FILE_SIZE =>    20;

use constant CO_PAP_RESULTS_DIR => GENERAL_CONSTANTS::SERVERS_RESULTS_DIR."CoPAP/";
#use constant CO_PAP_RESULTS_DIR => "/groups/pupko/haim/bioseq/CoPAP/results/";
use constant CO_PAP_LOGS_DIR => GENERAL_CONSTANTS::SERVERS_LOGS_DIR."CoPAP/";
use constant CO_PAP_RESULTS_URL => GENERAL_CONSTANTS::COPAP_URL."results/";
#use constant CO_PAP_RESULTS_URL => GENERAL_CONSTANTS::COPAP_URL."results2/";

use constant CONSURF_PDF_LIB => "/var/www/html/ConSurf/php/ConSurf_PDF/ConSurf_PDF_Class.php";

#use constant CO_PAP_EXEC => "/bioseq/CoPAP/gainLoss.VR01.25";
#use constant CO_PAP_EXEC => "/bioseq/CoPAP/gainLoss.VR01.26";
use constant CO_PAP_EXEC => "/bioseq/CoPAP/gainLoss.VR01.261";
#use constant CO_PAP_EXEC_DBL_REP => "/bioseq/CoPAP/gainLoss.VR01.25.dRep";
#use constant CO_PAP_EXEC_DBL_REP => "/bioseq/CoPAP/gainLoss.VR01.26.dRep";
use constant CO_PAP_EXEC_DBL_REP => "/bioseq/CoPAP/gainLoss.VR01.261.dRep";

use constant FORESTER => "/bioseq/Archaeopteryx/forester_1027.jar";

1;
