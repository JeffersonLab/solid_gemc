#!/usr/bin/perl -w

# The 48 spare STAR FCS ECal modules in the hole corners of the PVDIS layouts P2 and P3 (layout_pvdis.md section 6),
# a separate detector next to solid_sphenix_emcal (simulation.md section 10). Numbers from
# solid_sphenix_emcal_star__parameters_<variation>.txt, written by gemc_tables.py. Towers, hit process and bank as
# ../ec_LA_STAR_FECal (solid_star_fecal; its hit, bank and paper definitions are repeated here unchanged, as the
# SoLID FA and LA EC both carry solid_ec).
#
# Usage (in the solid_gemc container, from this directory):
#   ./solid_sphenix_emcal_star.pl <variation>       variations: P2back, P3back

use lib ("$ENV{GEMC}/io");
use lib ("$ENV{GEMC}/api/perl");
use parameters;
use utils;
use geometry;
use materials;
use hit;
use bank;

if (scalar @ARGV != 1) { print "\n Usage:\n   solid_sphenix_emcal_star.pl <variation>\n\n"; exit; }

our %configuration = load_configuration("config_star.dat");
$configuration{"variation"} = "$ARGV[0]";
our %parameters = get_parameters(%configuration);
our $DetectorName = $configuration{"detector_name"};
print "DetectorName $DetectorName variation $configuration{'variation'}\n";

require "./solid_sphenix_emcal_star_geometry.pl";
require "./solid_sphenix_emcal_star_defs.pl";

solid_sphenix_emcal_star_materials();
solid_sphenix_emcal_star_geometry();
solid_sphenix_emcal_star_hit();
solid_sphenix_emcal_star_bank();
