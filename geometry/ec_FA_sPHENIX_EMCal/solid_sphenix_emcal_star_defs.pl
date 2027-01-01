use strict;
use warnings;
our %configuration;

# Material, hit and bank definitions of ../ec_LA_STAR_FECal (solid_star_fecal_materials.pl, _hit.pl, _bank.pl,
# 2026-12-21), repeated unchanged so that this detector loads alone and also next to the LAEC (GEMC accepts identical
# definitions from two detectors: the SoLID FA and LA EC both define solid_ec and the SL_EC_* materials).
# If ec_LA_STAR_FECal changes them, change them here too.

sub solid_sphenix_emcal_star_materials
{
	my %mat = init_mat();
	$mat{"name"}          = "SL_starfecal_paper";
	$mat{"description"}   = "paper sheet around the tiles: cellulose C6H10O5 at 0.6 g/cm3, mass fractions";
	$mat{"density"}       = "0.6";     # g/cm3
	$mat{"ncomponents"}   = "3";
	$mat{"components"}    = "G4_C 0.4445 G4_H 0.0622 G4_O 0.4933";
	print_mat(\%configuration, \%mat);
}

sub solid_sphenix_emcal_star_hit
{
	my %hit = init_hit();
	$hit{"name"}            = "solid_star_fecal";
	$hit{"description"}     = "STAR FCS ECal tower scintillator, one hit per tower";
	$hit{"identifiers"}     = "id";
	$hit{"signalThreshold"} = "0*MeV";
	$hit{"timeWindow"}      = "1000000000*ns";
	$hit{"prodThreshold"}   = "0.7*mm";
	$hit{"maxStep"}         = "1*mm";
	$hit{"delay"}           = "0*ns";
	$hit{"riseTime"}        = "1*ns";
	$hit{"fallTime"}        = "1*ns";
	$hit{"mvToMeV"}         = 1;
	$hit{"pedestal"}        = 0;
	print_hit(\%configuration, \%hit);
}

sub solid_sphenix_emcal_star_bank
{
	my $bankId   = 350;
	my $bankname = "solid_star_fecal";
	insert_bank_variable(\%configuration, $bankname, "bankid", $bankId, "Di", "$bankname bank ID");
	insert_bank_variable(\%configuration, $bankname, "edep",   1, "Dd", "energy deposited in the scintillator of the tower, MeV");
	insert_bank_variable(\%configuration, $bankname, "edepB",  2, "Dd", "Birks-quenched edep (kB = star_fecal_birks_kB), MeV");
	insert_bank_variable(\%configuration, $bankname, "t",      3, "Dd", "edep-weighted time, ns");
	insert_bank_variable(\%configuration, $bankname, "x",      4, "Dd", "edep-weighted x (global), mm");
	insert_bank_variable(\%configuration, $bankname, "y",      5, "Dd", "edep-weighted y (global), mm");
	insert_bank_variable(\%configuration, $bankname, "z",      6, "Dd", "edep-weighted z (global), mm");
	insert_bank_variable(\%configuration, $bankname, "nsteps", 7, "Di", "number of steps in the hit");
	insert_bank_variable(\%configuration, $bankname, "id",    98, "Di", "1000*module + 10*tower");
	insert_bank_variable(\%configuration, $bankname, "hitn",  99, "Di", "hit number");
}

1;
