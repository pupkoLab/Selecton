#!/usr/bin/perl -w

package EpitopiaParam;
use GENERAL_CONSTANTS;

$Epitopia_results = GENERAL_CONSTANTS::SERVERS_RESULTS_DIR.'epitopia/';
$Epitopia_logs = GENERAL_CONSTANTS::SERVERS_LOGS_DIR.'epitopia/';
$Epitopia_url = GENERAL_CONSTANTS::EPITOPIA_URL;
$Epitopia_executables = GENERAL_CONSTANTS::EPITOPIA_EXECUTABLES;
$Epitopia_data = GENERAL_CONSTANTS::EPITOPIA_DATA;
$url_home = $Epitopia_url."index.html";
$url_overview = $Epitopia_url."overview_index.html";
$url_quick_h = $Epitopia_url."quick_help_index.html";
$url_citing = $Epitopia_url."citing_index.html";
$url_gallery = $Epitopia_url."gallery_index.html";
$url_links_css = $Epitopia_url."output_links.css";

use constant BLASTPGP =>            "/powerapps/share/centos7/blastall/bin/blastpgp"; 

1;
