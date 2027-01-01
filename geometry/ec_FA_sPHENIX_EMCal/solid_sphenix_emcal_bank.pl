use strict;
use warnings;
our %configuration;

# Digitized bank of the solid_sphenix_emcal hit process: one entry per tower with energy in the time window.
sub solid_sphenix_emcal_bank
{
	my $bankId   = 340;
	my $bankname = "solid_sphenix_emcal";
	insert_bank_variable(\%configuration, $bankname, "bankid", $bankId, "Di", "$bankname bank ID");
	insert_bank_variable(\%configuration, $bankname, "edep",   1, "Dd", "energy deposited in the fiber cores of the tower, MeV");
	insert_bank_variable(\%configuration, $bankname, "edepB",  2, "Dd", "Birks-quenched edep (kB = sphenix_emcal_birks_kB), MeV");
	insert_bank_variable(\%configuration, $bankname, "t",      3, "Dd", "edep-weighted time, ns");
	insert_bank_variable(\%configuration, $bankname, "x",      4, "Dd", "edep-weighted x (global), mm");
	insert_bank_variable(\%configuration, $bankname, "y",      5, "Dd", "edep-weighted y (global), mm");
	insert_bank_variable(\%configuration, $bankname, "z",      6, "Dd", "edep-weighted z (global), mm");
	insert_bank_variable(\%configuration, $bankname, "nsteps", 7, "Di", "number of steps in the hit");
	insert_bank_variable(\%configuration, $bankname, "id",    98, "Di", "10000*sector + 10*block + tower");
	insert_bank_variable(\%configuration, $bankname, "hitn",  99, "Di", "hit number");
}

1;
