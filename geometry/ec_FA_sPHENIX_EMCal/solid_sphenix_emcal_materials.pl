use strict;
use warnings;
our %configuration;

# Materials from sPHENIX PHG4Reco.cc (coresoftware). Fibers: G4_POLYSTYRENE core, G4_PLEXIGLASS cladding
# (as in prototype/spacal_proto3: sPHENIX's PMMA passes atom ratios as mass fractions).

sub solid_sphenix_emcal_materials
{
	my %mat = init_mat();
	$mat{"name"}          = "SL_sphemc_W_Epoxy";
	$mat{"description"}   = "sPHENIX Spacal_W_Epoxy absorber, mass fractions";
	$mat{"density"}       = "12.18";   # g/cm3
	$mat{"ncomponents"}   = "3";
	$mat{"components"}    = "G4_W 0.969 G4_C 0.029 G4_H 0.002";
	print_mat(\%configuration, \%mat);

	%mat = init_mat();
	$mat{"name"}          = "SL_sphemc_SS310";
	$mat{"description"}   = "sPHENIX SS310 (sector box walls), mass fractions";
	$mat{"density"}       = "8.0";     # g/cm3
	$mat{"ncomponents"}   = "8";
	$mat{"components"}    = "G4_Fe 0.50455 G4_Cr 0.25 G4_Ni 0.20 G4_Mn 0.02 G4_C 0.0025 G4_S 0.015 G4_Si 0.0075 G4_P 0.00045";
	print_mat(\%configuration, \%mat);
}

1;
