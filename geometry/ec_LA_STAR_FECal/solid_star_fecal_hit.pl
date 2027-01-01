use strict;
use warnings;
our %configuration;

# Hit definition for the solid_star_fecal hit process (source/2.9/hitprocess).
# The sensitive volume is the scintillator stack of one tower (lead and paper are non-sensitive daughters),
# so all steps of one tower carry one id and form one hit.
#   timeWindow 1 s:     one hit per tower per event. With 1000 ns, late steps (neutron activity > 1 us) formed extra
#                       hits of the same tower with zero in-window energy (found 2026-12-19). The physics time
#                       window is applied per step in the hit process (parameters star_fecal_time_min/max).
#   maxStep 1 mm:       below the 4 mm tile.
sub solid_star_fecal_hit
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

1;
