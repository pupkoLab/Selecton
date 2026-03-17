#!/usr/bin/perl

package spartaabc_CONSTANTS; #don't forget: a package must end with a return value (1; in the end)!!!!!
use lib "/bioseq/bioSequence_scripts_and_constants/";
use GENERAL_CONSTANTS;

use constant MAX_UPLOAD_FILE_SIZE => 20;

use constant spartaabc_RESULTS_DIR => GENERAL_CONSTANTS::SERVERS_RESULTS_DIR."spartaabc/";
use constant spartaabc_LOGS_DIR => GENERAL_CONSTANTS::SERVERS_LOGS_DIR."spartaabc/";
use constant spartaabc_RESULTS_URL => GENERAL_CONSTANTS::spartaabc_URL."results/";
use constant wasabi_URL => GENERAL_CONSTANTS::spartaabc_URL."wasabi/index_general.html?url=";
use constant spartaabc_html_dir => "/data/www/html/spartaabc/";
use constant spartaabc_TEMPLATES => "/bioseq/spartaabc/exec/simulator_and_spartaabc_templates/";
#use constant spartaabc_EXEC => "/bioseq/spartaabc/exec/SpartaABC_with_Dawg2_20161225/build/programs/SpartaABC/SpartaABC";
use constant spartaabc_EXEC => "/bioseq/spartaabc/exec/SpartaABC_with_Dawg2_20170320/build/programs/SpartaABC/SpartaABC";
use constant Dawg2_EXEC => "/bioseq/spartaabc/exec/sequence_simulators/Dawg2.0/dawg-develop/build/src/dawg";
use constant INDELible_EXEC => "/bioseq/spartaabc/exec/sequence_simulators/INDELibleV1.03/src/indelible";
#use constant write_sim_control_script => "/bioseq/spartaabc/server/write_sim_control_for_user.pl";
use constant write_sim_control_script => "/bioseq/spartaabc/server/write_sim_control_for_user_diff_models.pl";
use constant spartaabc_PREPARE_TEMPLATES_SCRIPT => "/bioseq/spartaabc/server/prepare_for_SpartaABC_run.pl";
use constant BuildRAxML_script => "/bioseq/spartaabc/server/BuildRaxMLTree.pl";
use constant get_posterior_script => "/bioseq/spartaabc/server/get_posterior_distribution_from_spartaABC_raw.pl";
use constant draw_posterior_dists_script => "/bioseq/spartaabc/server/draw_posterior_dists.R";
use constant prepare_wasabi_msa_tree_xml_script => "/bioseq/wasabi/scripts/createWasabiXml.pl";
use constant model_selection_script => "/bioseq/spartaabc/server/model_selection.pl";

use constant MAX_SEQ_LENGTH => 10000;
use constant MAX_SPEC_NUM => 400;
use constant MIN_SPEC_NUM => 10;
use constant MIN_NUM_UNIQE_SEQS => 5;

1;
