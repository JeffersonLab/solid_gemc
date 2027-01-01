use strict;
use warnings;
our %configuration;

# Hit definition for the solid_sphenix_emcal hit process (fiber cores; source/2.9/hitprocess).
#   timeWindow 1000 ns: all steps of one tower in an event form one hit; the sPHENIX 0-60 ns window is applied
#                       per step in the hit process (parameters sphenix_emcal_time_min/max).
#   maxStep 0.044 mm:   sPHENIX fiber_core_step_limits = fiber_core_diameter/10.
#   prodThreshold 0.7 mm: Geant4 default production cut, which sPHENIX does not change.
sub solid_sphenix_emcal_hit
{
	my %hit = init_hit();
	$hit{"name"}            = "solid_sphenix_emcal";
	$hit{"description"}     = "sPHENIX EMCal fiber cores, one hit per tower";
	$hit{"identifiers"}     = "sector block tower";
	$hit{"signalThreshold"} = "0*MeV";
	$hit{"timeWindow"}      = "1000*ns";
	$hit{"prodThreshold"}   = "0.7*mm";
	$hit{"maxStep"}         = "0.044*mm";
	$hit{"delay"}           = "0*ns";
	$hit{"riseTime"}        = "1*ns";
	$hit{"fallTime"}        = "1*ns";
	$hit{"mvToMeV"}         = 1;
	$hit{"pedestal"}        = 0;
	print_hit(\%configuration, \%hit);
}

1;
