use strict;
use warnings;
our %configuration;

# Materials. Lead G4_Pb, scintillator G4_POLYSTYRENE (PHENIX: polystyrene, 1.5 % PT + 0.01 % POPOP),
# steel G4_Fe (STAR "Iron"), plastic plates G4_PLEXIGLASS (STAR WCAL_Plastic is C5H8O2 at 1.18) are NIST.
# STAR's own scintillator is an effective material of density 1.18 (WcalGeo1 WCal_Scinti); not used here.
# Paper: STAR WCAL_Paper has density 0.6 with C:H:O = 1:5:5 by atoms; cellulose (C6H10O5) at 0.6 is used instead.

sub solid_star_fecal_materials
{
	my %mat = init_mat();
	$mat{"name"}          = "SL_starfecal_paper";
	$mat{"description"}   = "paper sheet around the tiles: cellulose C6H10O5 at 0.6 g/cm3, mass fractions";
	$mat{"density"}       = "0.6";     # g/cm3
	$mat{"ncomponents"}   = "3";
	$mat{"components"}    = "G4_C 0.4445 G4_H 0.0622 G4_O 0.4933";
	print_mat(\%configuration, \%mat);
}

1;
