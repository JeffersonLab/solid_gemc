#!/usr/bin/perl -w

# STAR FCS ECal modules as the SoLID large-angle EC (PLAN.md Phase 3).
# Numbers come from solid_star_fecal__parameters_<variation>.txt, written by gemc_tables.py (host python).
#
# Usage (in the solid_gemc container, from this directory):
#   ./solid_star_fecal.pl <variation>
#   variations: module (1 module), block3x3 (9 modules), L2 (the 326-module rows layout, baseline), L1 (the 308-module grid)

use lib ("$ENV{GEMC}/io");
use lib ("$ENV{GEMC}/api/perl");
use parameters;
use utils;
use geometry;
use materials;
use hit;
use bank;

sub help()
{
	print "\n Usage: \n";
	print "   solid_star_fecal.pl <variation>\n\n";
	exit;
}

if( scalar @ARGV != 1) { help(); }

my $config_file   = "config.dat";
our %configuration = load_configuration($config_file);
$configuration{"variation"} = "$ARGV[0]";
our %parameters = get_parameters(%configuration);
our $DetectorName = $configuration{"detector_name"};
print "DetectorName $DetectorName variation $configuration{'variation'}\n";

require "./solid_star_fecal_materials.pl";
require "./solid_star_fecal_geometry.pl";
require "./solid_star_fecal_hit.pl";
require "./solid_star_fecal_bank.pl";

solid_star_fecal_materials();
solid_star_fecal_geometry();
solid_star_fecal_hit();
solid_star_fecal_bank();
