#!/usr/bin/perl -w
use strict;
use warnings;
our %detector;
our %configuration;
our %parameters;

use Getopt::Long;
use Math::Trig;

my $DetectorName = 'solid_solenoid';

my $DetectorMother="root";

sub solid_solenoid
{
make_yoke();
make_coil_collars();
}

sub make_yoke
{
# modeled after CLEO-II, no modification: the inner two layers of iron (return yoke steel, inner muon steel), no outer muon steel
# dimensions from CLEO-II drawing 6052-303 sheet 3 "slab position sub-assembly", Section K-K (inches, normal to the octagon flats),
# https://hallaweb.jlab.org/12GeV/SoLID/download/cleo_manual/20120314%20Accelerator%20SCANS/Roll%202%20-%20Laboratory%20of%20Nuclear%20Studies/6052-303%20-Sh%2003.pdf
#   return yoke steel 69.50-83.71 (176.53-212.62 cm), 71.00 (180.34 cm) over the coil collars; spacer 83.71-87.21 (212.62-221.51 cm);
#   inner muon steel 87.21-101.42 (221.51-257.61 cm); coil collar 30.50 long (77.47 cm), outer radius 71.00 (180.34 cm), counterbore at the outer end 5.00 long
# Pgon radii are G4Polyhedra tangent distances (to the flats), the same as the drawing

 my $NUM  = 4;
 my @name =
 ("InnerOctagon","OuterOctagon","SpacerBarUpstream","SpacerBarDownstream");
 my @exist = (1,1,1,1);
 my $material_yoke = "G4_Fe";
#  my $color_yoke = "F63BFF";
 my @color_yoke = ("F63BFF","F63BFF","F63BFF","F63BFF");
 
 for(my $n=1; $n<=$NUM; $n++)
 {
    my %detector=init_det();
    $detector{"name"}        = "$DetectorName\_$name[$n-1]";
    $detector{"mother"}      = $DetectorMother;
    $detector{"description"} = $detector{"name"};
    $detector{"pos"}        = "0*cm 0*cm 0*cm";
    $detector{"rotation"}   = "0*deg 0*deg 0*deg";
    
    if ($n<=6) {$detector{"rotation"}   = "0*deg 0*deg 22.5*deg";}
    else  {$detector{"rotation"}   = "0*deg 0*deg 0*deg";}
    
#     $detector{"color"} = $color_yoke;
    $detector{"color"} = $color_yoke[$n-1];
    
    if ($n<=6) {$detector{"type"}       = "Pgon";}
    else  {$detector{"type"}       = "Polycone";}
    
    if ($n==1) {$detector{"dimensions"} = "0*deg 360*deg 8*counts 6*counts 180.34*cm 180.34*cm 176.53*cm 176.53*cm 180.34*cm 180.34*cm 212.62*cm 212.62*cm 212.62*cm 212.62*cm 212.62*cm 212.62*cm -266.7*cm -189.23*cm -189.23*cm 189.23*cm 189.23*cm 266.7*cm";} # Inner Octagon (return yoke steel), stepped to 180.34 over the coil collars
    if ($n==2) {$detector{"dimensions"} = "0*deg 360*deg 8*counts 2*counts 221.51*cm 221.51*cm 257.61*cm 257.61*cm -266.7*cm 266.7*cm";} # Outer Octagon (inner muon steel)
    if ($n==3) {$detector{"dimensions"} = "0*deg 360*deg 8*counts 2*counts 212.62*cm 212.62*cm 221.51*cm 221.51*cm -266.7*cm -241.2*cm";} # spacer bar upstream
    if ($n==4) {$detector{"dimensions"} = "0*deg 360*deg 8*counts 2*counts 212.62*cm 212.62*cm 221.51*cm 221.51*cm 241.2*cm 266.7*cm";} # spacer bar downstream, mirror of upstream
    
    $detector{"material"} = $material_yoke;
    $detector{"mfield"}     = "no";
    $detector{"ncopy"}	     = 1;
    $detector{"pMany"}       = 1;
    $detector{"exist"}       = $exist[$n-1];
    $detector{"visible"}     = 1;
    $detector{"style"}       = 1;
    $detector{"sensitivity"} = "no";
    $detector{"hit_type"}    = "no";
    $detector{"identifiers"} = "no";
    print_det(\%configuration, \%detector);
 }
}

sub make_coil_collars
{
# Upstream and downstream coil collars: octagon outside (180.34 cm to the flats, drawing 6052-303 sh. 3), round bore at r=144cm inside,
# with a counterbore at the outer end: 5.00" (12.7 cm) long (30.50" collar - 25.50"), r 147.5 cm (depth not dimensioned,
# scaled from the drawing as about 1.4", where the bore scales to 56.7" = 144 cm)
# each built as boolean (solid octagon) - (bore polycone), components are not placed

 my @collar = (
   ["UpstreamCoilCollar",   "-266.7*cm -189.23*cm", "-270*cm -254.0*cm -254.0*cm -185*cm"],
   ["DownstreamCoilCollar", "189.23*cm 266.7*cm",   "185*cm 254.0*cm 254.0*cm 270*cm"],
 );
 my %bore = ("UpstreamCoilCollar" => "147.5*cm 147.5*cm 144*cm 144*cm", "DownstreamCoilCollar" => "144*cm 144*cm 147.5*cm 147.5*cm");
 for my $col (@collar)
 {
  my ($cname, $zplanes, $zhole) = @$col;
  my @comp = (
    ["$cname\_pgon", "Pgon", "0*deg 360*deg 8*counts 2*counts 0*cm 0*cm 180.34*cm 180.34*cm $zplanes"],
    ["$cname\_hole", "Polycone", "0*deg 360*deg 4*counts 0*cm 0*cm 0*cm 0*cm $bore{$cname} $zhole"],
  );
  for my $c (@comp)
  {
    my %detector=init_det();
    $detector{"name"}        = "$DetectorName\_$c->[0]";
    $detector{"mother"}      = $DetectorMother;
    $detector{"description"} = $detector{"name"};
    $detector{"pos"}         = "0*cm 0*cm 0*cm";
    $detector{"rotation"}    = "0*deg 0*deg 0*deg";
    $detector{"color"}       = "F63BFF";
    $detector{"type"}        = $c->[1];
    $detector{"dimensions"}  = $c->[2];
    $detector{"material"}    = "Component";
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

  my %detector=init_det();
  $detector{"name"}        = "$DetectorName\_$cname";
  $detector{"mother"}      = $DetectorMother;
  $detector{"description"} = $detector{"name"};
  $detector{"pos"}         = "0*cm 0*cm 0*cm";
  $detector{"rotation"}    = "0*deg 0*deg 22.5*deg";
  $detector{"color"}       = "F63BFF";
  $detector{"type"}        = "Operation:@ $DetectorName\_$cname\_pgon - $DetectorName\_$cname\_hole";
  $detector{"dimensions"}  = "0";
  $detector{"material"}    = "G4_Fe";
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
}

