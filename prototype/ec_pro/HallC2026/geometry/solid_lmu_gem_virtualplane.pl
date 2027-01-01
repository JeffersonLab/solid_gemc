use strict;
use warnings;
our %configuration;

sub solid_lmu_gem_virtualplane
{
    # Match solid_lmu_gem_geometry.pl (local coordinates in cc_pro_tcd).
    my @module_z = (-71.12-69.49, -71.12-5.28, 71.12+5.84, 71.12+38.85);
    my $offset = 1.0; # cm upstream of each module center

    # Reuse regular GEM flux IDs. Do not load both sets simultaneously.
    for my $i (0 .. $#module_z) {
        my $n = $i + 1;
        my $id = $i + 21;
        my $z = sprintf('%.2f', $module_z[$i] - $offset);
        my %detector = init_det();
        $detector{"name"}        = "solid_lmu_gem_virt_$n";
        $detector{"mother"}      = "cc_pro_tcd";
        $detector{"description"} = "Flux plane upstream of LMU GEM $n";
        $detector{"pos"}         = "0*cm 0*cm $z*cm";
        $detector{"rotation"}    = "0*deg 0*deg 0*deg";
        $detector{"color"}       = "111111";
        $detector{"type"}        = "Box";
        $detector{"dimensions"}  = "5.12*cm 5.12*cm 0.01*mm";
        $detector{"material"}    = "G4_Galactic";
        $detector{"mfield"}      = "no";
        $detector{"ncopy"}       = 1;
        $detector{"pMany"}       = 1;
        $detector{"exist"}       = 1;
        $detector{"visible"}     = 1;
        $detector{"style"}       = 0;
        $detector{"sensitivity"} = "flux";
        $detector{"hit_type"}    = "flux";
        $detector{"identifiers"} = "id manual $id";
        print_det(\%configuration, \%detector);
    }
}

1;
