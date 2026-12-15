use strict;
use warnings;

use lib ("$ENV{GEMC}/io");
use lib ("$ENV{GEMC}/api/perl");

use geometry;

our %configuration;

my $DetectorBaseName = "solid_urgroove";
my $DetectorMother   = "cc_pro_tcd";

# Keep manual SoLID-style geometry now.
# Later, if a uRGroove/uRWell volume table is available, set this to 1
# and fill get_volume_info() near the bottom.
my $USE_VOLUME_TABLE = 0;

# If you have a dedicated C++ hit process named "urgroove", keep this as urgroove.
# If you want to temporarily reuse the already-compiled uRWell hit process,
# you may set it to "urwell" for testing.
my $HIT_TYPE = "urgroove";

my $NMODULES = 2;

my $x0 = 0;
my $y0 = 0;

# Positions of the two uRGroove modules.
# These use the first two positions from the current uRWell geometry style.
# Adjust as needed.
my @module_z = (
    -71.12 -38.66,
    -71.12 -22.15,
);

# No flip by default.
my @module_flipped = (
    0,
    0,
);

# Select each installed module explicitly. Original square modules retained
# as XY by default; change either entry to UV for the hexagonal prototype.
my @module_readout = ("XY", "UV");
my $xy_hx = 5.0; # cm, confirmed active width
my $xy_hy = 5.0;
# UV outline extracted from vector PDF 3444ITEM2_activearea.pdf,
# assuming native PDF scale (72 points/inch). Bounding box 10.000 x 10.4995 cm.
# The earlier nominal 9.2 x 10 cm does not match the bounding box.
# Centered intersection of vertical slab and two oblique bands.
my $uv_hx = 5.000015;
my $uv_hy = 5.249743;
my $uv_edge_angle = 13.249574; # drawing edge angle, not nominal stereo angle
my $uv_band_halfwidth = 5.120002; # cm, perpendicular to oblique edge
# Strip directions in PDF view are approximately +/-13.2 deg;
# U/V assignment and viewing convention must be confirmed in hit process.


# uRGroove detail configuration.
# Layer stack and thicknesses follow the information from Jaydeep:
#   Kapton, uRGrooveGas, Copper, EM528, Carbon, Kapton,
#   Copper, uRGrooveGas, Copper, Kapton
# with thicknesses in cm:
#   0.0035, 0.3, 0.001, 0.0028, 0.00001,
#   0.005, 0.001, 0.3, 0.0005, 0.0035
#
# Note: the geometry uses valid GEMC material names:
#   uRGrooveGas -> urgroove_gas
#   Copper      -> Cu
#   EM528       -> EM528
#   Carbon      -> dlc
my $readout_pitch_cm    = 0.040;  # 400 um
my $readout_width_cm    = 0.020;  # 200 um
my $nstrips = 256; # per X/Y/U/V readout layer
my $stereo_angle_deg = 26; # nominal angle between U and V
my $groove_top_width_cm = 0.007;  # 70 um

# Nominal channel span = 256 * 0.040 = 10.24 cm; not active width.

my %color = (
    "kapton"       => "bf0000",
    "Al"           => "2a3158",
    "urgroove_gas" => "afb0ba",
    "gas"          => "afb0ba",
    "Cu"           => "fd7f00",
    "dlc"          => "14b6ce",
    "EM528"        => "14ce3d",
    "glue"         => "14ce3d",
    "g10"          => "aa44d8"
);

sub set_common
{
    my ($d) = @_;

    $d->{"rotation"} = "0*deg 0*deg 0*deg" unless defined $d->{"rotation"};
    $d->{"mfield"}   = "no";
    $d->{"ncopy"}    = 1;
    $d->{"pMany"}    = 0;
    $d->{"exist"}    = 1;
    $d->{"visible"}  = 1 unless defined $d->{"visible"};
    $d->{"style"}    = 1 unless defined $d->{"style"};

    $d->{"sensitivity"} = "no" unless defined $d->{"sensitivity"};
    $d->{"hit_type"}    = "no" unless defined $d->{"hit_type"};
    $d->{"identifiers"} = "no" unless defined $d->{"identifiers"};
}

sub print_checked_det
{
    my ($d) = @_;

    foreach my $k (qw(name mother description pos rotation color type dimensions material mfield ncopy pMany exist visible style sensitivity hit_type identifiers)) {
        if (!defined $d->{$k}) {
            print "MISSING: $k in $d->{name}\n";
        }
        elsif ($d->{$k} eq "") {
            print "EMPTY: $k in $d->{name}\n";
        }
    }

    print_det(\%configuration, $d);
}

# Build one continuous hexagonal solid using centered Boolean operands.
# All operands are Component volumes, not physical detector layers.
# Centered operands preserve the local origin for the hit process.
sub uv_shape
{
    my ($name, $mother, $hz) = @_;
    my @parts = (
        ["slab", $uv_hx, 12.0, $hz, 0],
        ["band_a", 12.0, $uv_band_halfwidth, $hz + 0.01, $uv_edge_angle],
        ["band_b", 12.0, $uv_band_halfwidth, $hz + 0.01, -$uv_edge_angle],
    );
    foreach my $p (@parts) {
        my ($suffix, $hx, $hy, $z, $angle) = @$p;
        my %d = init_det();
        $d{"name"} = "${name}_${suffix}";
        $d{"mother"} = $mother;
        $d{"description"} = "UV hexagon Boolean operand";
        $d{"pos"} = "0*cm 0*cm 0*cm";
        $d{"rotation"} = "0*deg 0*deg $angle*deg";
        $d{"type"} = "Box";
        $d{"dimensions"} = "$hx*cm $hy*cm $z*cm";
        $d{"material"} = "Component";
        $d{"color"} = "aaaaaa";
        $d{"visible"} = 0;
        set_common(\%d);
        print_checked_det(\%d);
    }
    my %d = init_det();
    $d{"name"} = "${name}_partial";
    $d{"mother"} = $mother;
    $d{"description"} = "UV intermediate Boolean intersection";
    $d{"pos"} = "0*cm 0*cm 0*cm";
    $d{"type"} = "Operation: ${name}_slab * ${name}_band_a";
    $d{"dimensions"} = "0";
    $d{"material"} = "Component";
    $d{"color"} = "aaaaaa";
    $d{"visible"} = 0;
    set_common(\%d);
    print_checked_det(\%d);
    return ("Operation: ${name}_partial * ${name}_band_b", "0");
}

sub make_urgroove
{
    my %detector;

    # uRGroove layer stack from Jaydeep.
    # Format: [group, GEMC material name, thickness in cm, display label].
    # The display label is kept in the volume description so the generated geometry
    # file is easy to compare with the requested layer list.
    my @layers = (
        ["window",     "kapton",       0.0035,  "Kapton"],
        ["gas1",       "urgroove_gas", 0.3000,  "uRGrooveGas"],
        ["copper1",    "Cu",           0.0010,  "Copper"],
        ["adhesive",   "EM528",         0.0028,  "EM528"],
        ["carbon",     "dlc",          0.00001, "Carbon"],
        ["kapton_mid", "kapton",       0.0050,  "Kapton"],
        ["copper2",    "Cu",           0.0010,  "Copper"],
        ["gas2",       "urgroove_gas", 0.3000,  "uRGrooveGas"],
        ["copper3",    "Cu",           0.0005,  "Copper"],
        ["kapton_out", "kapton",       0.0035,  "Kapton"],
    );

    my $total_thickness = 0.0;
    foreach my $L (@layers) {
        $total_thickness += $L->[2];
    }

    my $mother_z_half = $total_thickness/2.0 + 0.20;

    for (my $imod = 0; $imod < $NMODULES; $imod++)
    {
        my $DetectorName = "${DetectorBaseName}_${imod}";
        my $z0 = $module_z[$imod];
        my $readout = $module_readout[$imod];
        die "Invalid readout for module $imod" unless defined $readout && ($readout eq "XY" || $readout eq "UV");
        my ($manual_hx, $manual_hy) = $readout eq "UV" ? ($uv_hx, $uv_hy) : ($xy_hx, $xy_hy);

        %detector = init_det();

        $detector{"name"}        = $DetectorName;
        $detector{"mother"}      = $DetectorMother;
        $detector{"description"} =
            "SoLID uRGroove module $imod mother; groove top ${groove_top_width_cm} cm; pitch ${readout_pitch_cm} cm; readout $readout; strips $nstrips; strip width ${readout_width_cm} cm; nominal UV stereo ${stereo_angle_deg} deg";
        $detector{"pos"}         = "$x0*cm $y0*cm $z0*cm";
        $detector{"rotation"}    = "0*deg 0*deg 0*deg";
        $detector{"color"}       = "aaaaaa";
        $detector{"type"}        = "Box";
        $detector{"dimensions"}  = sprintf("%.8f*cm %.8f*cm %s*cm", $manual_hx + 0.01, $manual_hy + 0.01, $mother_z_half);

        if ($USE_VOLUME_TABLE) {
            my ($type_from_table, $dim_from_table) =
                get_volume_info("mother", $imod, "mother", "air", 0, $module_flipped[$imod]);

            if (defined $type_from_table && defined $dim_from_table) {
                $detector{"type"}       = $type_from_table;
                $detector{"dimensions"} = $dim_from_table;
            }
        }

        $detector{"material"}    = "G4_AIR";
        $detector{"visible"}     = 1;
        $detector{"style"}       = 0;

        set_common(\%detector);
        print_checked_det(\%detector);

        my $is_flipped = $module_flipped[$imod];
        my @layers_this_module = $is_flipped ? reverse(@layers) : @layers;

        my $z = -$total_thickness/2.0;
        my $i = 0;

        foreach my $L (@layers_this_module)
        {
            my ($group, $mat, $thick, $label) = @$L;
            my $zhalf = $thick/2.0;
            my $zpos = $z + $thick/2.0;
            $z += $thick;

            %detector = init_det();

            $detector{"name"}        = "${DetectorName}_${group}_${mat}_${i}";
            $detector{"mother"}      = $DetectorName;
            $detector{"description"} = "uRGroove module $imod $group layer; requested material label $label; thickness $thick cm";
            $detector{"pos"}         = "0*cm 0*cm $zpos*cm";
            $detector{"rotation"}    = "0*deg 0*deg 0*deg";
            $detector{"color"}       = exists $color{$mat} ? $color{$mat} : "aaaaaa";

            $detector{"type"}        = "G4Trap";
            $detector{"dimensions"} =
                "$zhalf*cm 0*deg 0*deg " .
                "$manual_hy*cm $manual_hx*cm $manual_hx*cm 0*deg " .
                "$manual_hy*cm $manual_hx*cm $manual_hx*cm 0*deg";

            if ($readout eq "UV") {
                ($detector{"type"}, $detector{"dimensions"}) =
                    uv_shape($detector{"name"}, $DetectorName, $zhalf);
            }

            if ($USE_VOLUME_TABLE) {
                my ($type_from_table, $dim_from_table) =
                    get_volume_info("layer", $imod, $group, $mat, $i, $is_flipped);

                if (defined $type_from_table && defined $dim_from_table) {
                    $detector{"type"}       = $type_from_table;
                    $detector{"dimensions"} = $dim_from_table;
                }
            }

            $detector{"material"}    = $mat;
            $detector{"visible"}     = 1;
            $detector{"style"}       = 1;

            # Sensitive ionization volume:
            # only gas1 is sensitive, based on Jaydeep's confirmation.
            # uRgroove_HitProcess::processID() maps each sensitive gas hit to:
            #   layer 1 -> X (XY) or U (UV) strips
            #   layer 2 -> Y (XY) or V (UV) strips
            # C++ must select matching readout by sector; IDs unchanged.
            if ($group eq "gas1" && $mat eq "urgroove_gas") {
                $detector{"sensitivity"} = $HIT_TYPE;
                $detector{"hit_type"}    = $HIT_TYPE;

                $detector{"identifiers"} =
                    "region manual 1 sector manual " . ($imod + 1) .
                    " chamber manual 1 layer manual 1 component manual 1";
            }

            set_common(\%detector);
            print_checked_det(\%detector);

            $i++;
        }
    }
}

sub get_volume_info
{
    my ($kind, $imod, $group, $mat, $layer_index, $is_flipped) = @_;

    # Future hook for a volume table.
    return (undef, undef);
}

make_urgroove();

1;
