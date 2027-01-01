use strict;
use warnings;
our %configuration;

# Digitized bank of the solid_star_fecal hit process: one entry per tower with energy in the time window.
sub solid_star_fecal_bank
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
