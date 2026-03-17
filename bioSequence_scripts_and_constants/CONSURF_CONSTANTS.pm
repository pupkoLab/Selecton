#!/usr/bin/perl

package CONSURF_CONSTANTS; #don't forget: a package must end with a return value (1; in the end)!!!!!

use GENERAL_CONSTANTS;

# constants to use when sending e-mails using the server admin's email address.
use constant PDB_FILE_NAME =>           "pdb_file.ent";
use constant USER_MSA_FILE_NAME =>      "msa_file.msa";
use constant USER_TREE_FILE_NAME =>     "user_tree.txt";
#use constant MAX_UPLOAD_FILE_SIZE =>    20;
#Dvory 8-Sep-2022 per ticket 223458
use constant MAX_UPLOAD_FILE_SIZE =>    200;

use constant CONSURF_RESULTS_DIR => GENERAL_CONSTANTS::SERVERS_RESULTS_DIR."ConSurf";
use constant CONSURF_LOGS_DIR => GENERAL_CONSTANTS::SERVERS_LOGS_DIR."ConSurf";

use constant CONSURF_RESULTS_URL => GENERAL_CONSTANTS::CONSURF_URL . "results";
use constant PDB_FILE_FORMAT_CONTENTS_GUIDE => "http://www.wwpdb.org/docs.html";
use constant PDB_FILE_MODRES_GUIDE => "http://www.wwpdb.org/documentation/file-format-content/format33/sect3.html#MODRES";

use constant OVERVIEW_PAGE => GENERAL_CONSTANTS::CONSURF_URL . "overview.php";

use constant MAXIMUM_MODIFIED_PERCENT => 0.15;
use constant FRAGMENT_REDUNDANCY_RATE => 95;
use constant FRAGMENT_OVERLAP => 0.10;
use constant FRAGMENT_MINIMUM_LENGTH => 0.60;
use constant MINIMUM_FRAGMENTS_FOR_MSA => 5;
use constant LOW_NUM_FRAGMENTS_FOR_MSA => 10;

use constant PDB_FRAGMENT_MINIMUM_LENGTH => 0.50;
use constant PDB_FRAGMENT_MINIMUM_IDENTITY => 0.35;

use constant BAYES_INTERVAL => 3;

use constant CONSURF_PDF_LIB => GENERAL_CONSTANTS::CONSURF_HTML_DIR."ConSurf_PDF/ConSurf_PDF_Class.php";

1;
