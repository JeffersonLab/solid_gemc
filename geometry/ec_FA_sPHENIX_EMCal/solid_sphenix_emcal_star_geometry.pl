use strict;
use warnings;
our %configuration;
our %parameters;
our $DetectorName;

# The STAR FCS ECal modules in the hole corners of P2/P3 (numbers from gemc_tables.py star_tables; lengths cm).
# The tower is the one of ../ec_LA_STAR_FECal (solid_star_fecal_geometry.pl, 2026-12-21), ported unchanged except
# for the placement: tower box (steel + plastic plates, 66 x (paper, scintillator, paper) with 65 lead plates between,
# plastic + steel plates) of G4_POLYSTYRENE, SENSITIVE (solid_star_fecal), layers and plates as non-sensitive
# daughters, every other tower a CopyOf it with "id manual <id>" (id = 1000*module + 10*tower; corner module numbers
# mod_number0 + k = 1001..1048, clear of the LAEC's 1..374).
# Differences from the LAEC model: no 1.5 cm fiber-loop air in front (the tower box starts at the EC front plane, as
# the layout has it; the loops would sit 1.5 cm upstream of the EC front, open question in layout_pvdis.md), and no
# 13.9 cm readout air behind (empty space; the layout keeps it free of sector boxes).
#
# Volumes (GEMC builds in alphabetical order; copies after originals):
#   _0comp_<nn>              air boxes, Components: one rectangle of whole modules each (two per corner)
#   _0uni_<nn>               their union chain (Components)
#   _0zmother                the union (G4_AIR, invisible), placed in root at component 1's centre, z centre of
#                            the tower boxes (SIDIS position); a gcard z shift moves it (PVDIS: -107 cm). It is not
#                            turned for readout front: the modules keep their z and their set is mirror-symmetric in x.
#   ├─ _1tower               original tower (module 1001, tower 1), sensitive, "id manual 1001010"
#   │  ├─ _2paper, _2pb, _2plast_u, _2steel_u       first layers and upstream plates (originals)
#   │  └─ _3paper_<k>, _3pb_<k>, _3plast_d, _3steel_d  CopyOf them
#   └─ _4tower_<id>          CopyOf _1tower, "id manual <id>"
# Tower t of a module: 1 (-x, -y), 2 (+x, -y), 3 (-x, +y), 4 (+x, +y), lab frame (SIDIS position, readout back).

my $D = $DetectorName;

sub SP
{
	my $k = shift;
	die "missing parameter $k\n" unless exists $parameters{$k};
	return $parameters{$k};
}

sub sput
{
	my %a = @_;
	my %detector = init_det();
	$detector{"name"}        = $a{name};
	$detector{"mother"}      = $a{mother};
	$detector{"description"} = $a{desc} // $a{name};
	$detector{"pos"}         = $a{pos} // "0*cm 0*cm 0*cm";
	$detector{"rotation"}    = "0*deg 0*deg 0*deg";
	$detector{"color"}       = $a{color};
	$detector{"type"}        = $a{type};
	$detector{"dimensions"}  = $a{dims} // "0";
	$detector{"material"}    = $a{mat};
	$detector{"mfield"}      = "no";
	$detector{"ncopy"}       = 1;
	$detector{"pMany"}       = 1;
	$detector{"exist"}       = 1;
	$detector{"visible"}     = $a{visible} // 1;
	$detector{"style"}       = $a{style} // 0;
	$detector{"sensitivity"} = $a{sens} // "no";
	$detector{"hit_type"}    = $a{sens} // "no";
	$detector{"identifiers"} = $a{ids} // "no";
	print_det(\%configuration, \%detector);
}

sub sf { return sprintf("%.6f", shift); }

sub solid_sphenix_emcal_star_geometry
{
	my $half   = SP("tower_dx") / 2;
	my $pitch  = SP("tower_pitch");
	my $nlay   = SP("n_layer");
	my ($dsc, $dpa, $dpb) = (SP("dz_scint"), SP("dz_paper"), SP("dz_lead"));
	my ($dst, $dpl)       = (SP("dz_steel"), SP("dz_plastic"));
	my $dstack = SP("dz_stack");
	my $dbox   = SP("dz_box");
	die "dz_box mismatch\n" if abs($dbox - ($dstack + 2 * ($dst + $dpl))) > 1e-6;
	my ($mx0, $my0) = (SP("mother_x"), SP("mother_y"));
	my $mdz = SP("mother_dz");

	# mother: union of the component boxes, frame = component 1's centre
	my $nc = SP("ncomp");
	my $prev;
	for (my $i = 1; $i <= $nc; $i++) {
		my $c = sprintf("%s_0comp_%02d", $D, $i);
		sput(name => $c, mother => "root", color => "ccccff", type => "Box", mat => "Component", visible => 0,
		     pos => sf(SP("comp$i\_x") - $mx0) . "*cm " . sf(SP("comp$i\_y") - $my0) . "*cm 0*cm",
		     dims => sf(SP("comp$i\_dx")) . "*cm " . sf(SP("comp$i\_dy")) . "*cm " . sf($mdz) . "*cm");
		if ($i == 1) { $prev = $c; next; }
		my $uni = ($i < $nc) ? sprintf("%s_0uni_%02d", $D, $i) : "$D\_0zmother";
		sput(name => $uni, mother => "root", color => "ccccff", type => "Operation:@ $prev + $c",
		     mat => ($i < $nc) ? "Component" : "G4_AIR", visible => 0,
		     pos => ($i < $nc) ? undef : sf($mx0) . "*cm " . sf($my0) . "*cm " . sf(SP("mother_z")) . "*cm",
		     desc => ($i < $nc) ? undef : "STAR FECal corner modules mother (air)");
		$prev = $uni;
	}

	# towers: (id, x, y) in the mother frame
	my @towers;
	my @dxy = ([-1, -1], [1, -1], [-1, 1], [1, 1]);
	for (my $k = 1; $k <= SP("nmodule"); $k++) {
		my $m = SP("mod_number0") + $k;
		my ($x, $y) = (SP("mod$k\_x") - $mx0, SP("mod$k\_y") - $my0);
		for (my $t = 1; $t <= 4; $t++) {
			push @towers, [1000 * $m + 10 * $t, $x + $dxy[$t-1][0] * $pitch / 2, $y + $dxy[$t-1][1] * $pitch / 2];
		}
	}
	my $boxdims = sub { my $dz = shift; return sf($half) . "*cm " . sf($half) . "*cm " . sf($dz / 2) . "*cm"; };
	# plates, relative to the tower box centre (as ec_LA_STAR_FECal)
	my $z_st_u = -$dbox / 2 + $dst / 2;
	my $z_pl_u = -$dbox / 2 + $dst + $dpl / 2;
	my $z_st_d = $dstack / 2 + $dst / 2;
	my $z_pl_d = $dstack / 2 + $dst + $dpl / 2;

	my $first = $towers[0];
	sput(name => "$D\_1tower", mother => "$D\_0zmother", desc => "tower $first->[0]: scintillator stack + plates (sensitive)",
	     pos => sf($first->[1]) . "*cm " . sf($first->[2]) . "*cm 0*cm",
	     color => "2e8b57", type => "Box", dims => $boxdims->($dbox), mat => "G4_POLYSTYRENE",
	     sens => "solid_star_fecal", ids => "id manual $first->[0]");
	foreach my $p (["steel", "G4_Fe", $dst, $z_st_u, $z_st_d, "aaaaaa"], ["plast", "G4_PLEXIGLASS", $dpl, $z_pl_u, $z_pl_d, "ccccff"]) {
		my ($nm, $mat, $dz, $zu, $zd, $col) = @$p;
		sput(name => "$D\_2$nm\_u", mother => "$D\_1tower", desc => "$nm plate, upstream end",
		     pos => "0*cm 0*cm " . sf($zu) . "*cm", color => $col, type => "Box", dims => $boxdims->($dz), mat => $mat);
		sput(name => "$D\_3$nm\_d", mother => "$D\_1tower", desc => "$nm plate, downstream end",
		     pos => "0*cm 0*cm " . sf($zd) . "*cm", color => $col, type => "CopyOf $D\_2$nm\_u", dims => $boxdims->($dz), mat => $mat);
	}
	my ($kp, $kl) = (0, 0);
	my $z = -$dstack / 2;
	for (my $i = 1; $i <= $nlay; $i++) {
		foreach my $zp ($z + $dpa / 2, $z + $dpa + $dsc + $dpa / 2) {
			$kp++;
			sput(name => ($kp == 1 ? "$D\_2paper" : "$D\_3paper_$kp"), mother => "$D\_1tower", desc => "paper sheet $kp",
			     pos => "0*cm 0*cm " . sf($zp) . "*cm", color => "ffffcc",
			     type => ($kp == 1 ? "Box" : "CopyOf $D\_2paper"), dims => $boxdims->($dpa),
			     mat => "SL_starfecal_paper", visible => 0);
		}
		$z += 2 * $dpa + $dsc;
		if ($i < $nlay) {
			$kl++;
			sput(name => ($kl == 1 ? "$D\_2pb" : "$D\_3pb_$kl"), mother => "$D\_1tower", desc => "lead plate $kl",
			     pos => "0*cm 0*cm " . sf($z + $dpb / 2) . "*cm", color => "666666",
			     type => ($kl == 1 ? "Box" : "CopyOf $D\_2pb"), dims => $boxdims->($dpb),
			     mat => "G4_Pb", visible => 0);
			$z += $dpb;
		}
	}
	die "stack length mismatch: $z vs " . ($dstack / 2) . "\n" if abs($z - $dstack / 2) > 1e-6;
	for (my $k = 1; $k < @towers; $k++) {
		my ($id, $x, $y) = @{$towers[$k]};
		sput(name => "$D\_4tower_$id", mother => "$D\_0zmother", desc => "tower $id: scintillator stack + plates (sensitive)",
		     pos => sf($x) . "*cm " . sf($y) . "*cm 0*cm",
		     color => "2e8b57", type => "CopyOf $D\_1tower", dims => $boxdims->($dbox), mat => "G4_POLYSTYRENE",
		     sens => "solid_star_fecal", ids => "id manual $id");
	}
	printf("Built %d towers (%d modules) in %d mother components; %d paper sheets and %d lead plates per tower; tower boxes z %.3f to %.3f cm\n",
	       scalar @towers, SP("nmodule"), $nc, $kp, $kl, SP("mother_z") - $dbox / 2, SP("mother_z") + $dbox / 2);
}

1;
