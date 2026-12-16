#!/usr/bin/perl -w
# Hall C 2026 rare-earth permanent magnet, simplified from the CAD
# (../field/toaster magnet assembly.step, see ../field/readme.md):
# a pure aluminum box 332.7 x 332.7 x 353.8 mm (outer size of the side-plate box)
# with a 130.0 mm diameter bore along z. Replaces magnet_cad_11rings_15deg.
#
# Placement in the local frame of cc_pro_tcd (its variation sets the angle and distance; this
# file does not depend on them): the box ends 1 mm upstream of PbTunnel (local z -180.0 .. -141.38 cm
# in the solid_magnet_virtualplane 15deg layout), so its centre is at
# z = -180.1 - 17.69 = -197.79 cm (old 11-ring magnet centre: -198 cm).
# The Pb collimator is disabled (solid_magnet_virtualplane variation Original). The front
# virtual plane solid_magnet_virtualplane_3 (z -215 cm) is 0.48 cm inside the box's upstream end (overlap).
#
# run: ./magnet_rareearth2026.pl config.dat   -> magnet_rareearth2026__geometry_Original.txt
use warnings;
our %detector;
our %configuration;

my $DetectorName   = 'magnet_rareearth2026';
my $DetectorMother = "cc_pro_tcd";

my $hx   = 33.27/2;   # cm, half size in x and y
my $hz   = 35.38/2;   # cm, half length along the bore
my $rbore = 13.0/2;   # cm, bore radius
my $z    = -180.1 - $hz;  # cm, centre in cc_pro_tcd

sub magnet_rareearth2026
{
 my %detector=init_det();
 $detector{"name"}        = "${DetectorName}_box";
 $detector{"mother"}      = "$DetectorMother";
 $detector{"description"} = "outer box";
 $detector{"pos"}         = "0*cm 0*cm $z*cm";
 $detector{"rotation"}    = "0*deg 0*deg 0*deg";
 $detector{"color"}       = "8899dd";
 $detector{"type"}        = "Box";
 $detector{"dimensions"}  = "$hx*cm $hx*cm $hz*cm";
 $detector{"material"}    = "Component";
 print_det(\%configuration, \%detector);

 %detector=init_det();
 $detector{"name"}        = "${DetectorName}_bore";
 $detector{"mother"}      = "$DetectorMother";
 $detector{"description"} = "bore";
 $detector{"pos"}         = "0*cm 0*cm 0*cm";  # relative to the box: gemc "Operation:" without "@"
 $detector{"rotation"}    = "0*deg 0*deg 0*deg";
 $detector{"color"}       = "8899dd";
 $detector{"type"}        = "Tube";
 $detector{"dimensions"}  = "0*cm $rbore*cm ".($hz+0.1)."*cm 0*deg 360*deg";
 $detector{"material"}    = "Component";
 print_det(\%configuration, \%detector);

 %detector=init_det();
 $detector{"name"}        = "$DetectorName";
 $detector{"mother"}      = "$DetectorMother";
 $detector{"description"} = "aluminum box with bore, simplified rare-earth magnet";
 $detector{"pos"}         = "0*cm 0*cm $z*cm";
 $detector{"rotation"}    = "0*deg 0*deg 0*deg";
 $detector{"color"}       = "8899dd";
 $detector{"type"}        = "Operation: ${DetectorName}_box - ${DetectorName}_bore";
 $detector{"dimensions"}  = "0";
 $detector{"material"}    = "G4_Al";
 $detector{"mfield"}      = "no";
 $detector{"ncopy"}       = 1;
 $detector{"pMany"}       = 1;
 $detector{"exist"}       = 1;
 $detector{"visible"}     = 1;
 $detector{"style"}       = 1;
 $detector{"sensitivity"} = "no";
 $detector{"hit_type"}    = "no";
 $detector{"identifiers"} = "no";
 print_det(\%configuration, \%detector);
}

magnet_rareearth2026();
1;
