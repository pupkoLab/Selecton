#!/usr/bin/perl

package BLAST_DEFAULTS; #don't forget: a package must end with a return value (1; in the end)!!!!!


use constant ESCORE =>                 		0.001;  # -e
use constant MAX_HOMOLOGUES_TO_DISPLAY =>	500;    # -v
use constant MAX_ALIGNMENT_TO_DISPLAY =>	500;    # -b
use constant FILTER =>				"F";    # -F
use constant HTML =>				"F";    # -T
use constant ITERATIONS =>			1;
1;
