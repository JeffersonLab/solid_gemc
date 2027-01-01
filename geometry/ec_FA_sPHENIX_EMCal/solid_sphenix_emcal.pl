#!/usr/bin/perl -w

# sPHENIX EMCal sectors as the SoLID forward-angle EC (PLAN.md Phase 3).
# Numbers come from solid_sphenix_emcal__parameters_<variation>.txt, written by gemc_tables.py (host python).
#
# Usage (in the solid_gemc container, from this directory):
#   ./solid_sphenix_emcal.pl <variation> [nofiber]
#   variations: sector (one z > 0 sector in the sPHENIX frame), P1back, P2back (PVDIS layouts at the SIDIS EC position,
#   in an air mother; readout front and the PVDIS position are gcard options, see simulation.md)
#   nofiber: everything except the fibers, written as variation <variation>_nofiber (overlap checks)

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
	print "   solid_sphenix_emcal.pl <variation> [nofiber]\n\n";
	exit;
}

if( scalar @ARGV < 1 || scalar @ARGV > 2 || (scalar @ARGV == 2 && $ARGV[1] ne "nofiber")) { help(); }

my $config_file   = "config.dat";
our %configuration = load_configuration($config_file);
$configuration{"variation"} = "$ARGV[0]";
our %parameters = get_parameters(%configuration);
our $NoFiber = (scalar @ARGV == 2) ? 1 : 0;
$configuration{"variation"} = "$ARGV[0]_nofiber" if $NoFiber;
our $DetectorName = $configuration{"detector_name"};
print "DetectorName $DetectorName variation $configuration{'variation'}\n";

require "./solid_sphenix_emcal_materials.pl";
require "./solid_sphenix_emcal_geometry.pl";
require "./solid_sphenix_emcal_hit.pl";
require "./solid_sphenix_emcal_bank.pl";

solid_sphenix_emcal_materials();
solid_sphenix_emcal_geometry();
solid_sphenix_emcal_hit();
solid_sphenix_emcal_bank();
