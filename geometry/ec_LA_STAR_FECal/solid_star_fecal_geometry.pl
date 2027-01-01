use strict;
use warnings;
our %configuration;
our %parameters;
our $DetectorName;

# STAR FCS ECal towers (WcalGeo1.xml, star_ref/star-sw) placed as the SoLID large-angle EC, loop end upstream.
#
# Volumes (names sort so that mothers and originals come before daughters and copies: GEMC builds in
# alphabetical order, and a copy built before its original crashes):
#   _0mother                 air Tube holding all towers (z_front to z_front + dz_tower)
#   ├─ _1tower               original tower = module 1 tower 1: box 5.542 x 5.542 x 38.934 cm (stack 37.734 + plates
#   │  │                     1.2) of scintillator, SENSITIVE, "id manual 1010"; as STAR's WTOW
#   │  ├─ _2paper            paper sheet 1 (non-sensitive)
#   │  ├─ _2pb               lead plate 1 (non-sensitive)
#   │  ├─ _2plast_u          plastic plate, upstream end (non-sensitive)
#   │  ├─ _2steel_u          steel plate, upstream end (non-sensitive)
#   │  ├─ _3paper_<k>        CopyOf _2paper, k = 2..132
#   │  ├─ _3pb_<k>           CopyOf _2pb,    k = 2..65
#   │  ├─ _3plast_d          CopyOf _2plast_u, downstream end
#   │  └─ _3steel_d          CopyOf _2steel_u, downstream end
#   └─ _4tower_<id>          CopyOf _1tower, every other tower, "id manual <id>", id = 1000*module + 10*tower
# Every copy shares the original's logical volume, so the layers and plates exist once in memory (as the old SoLID EC,
# ec_segmented_moved). There is no module volume: the towers of a copied module would share the original's ids.
# Along z (downstream): loop end dz_loop (air) | steel | plastic | stack | steel | plastic | readout end (air).
# Plates: STAR simulation WcalGeo1.xml (star_ref/star-sw) blocks WFST "FCS ECal tower front steel plate" (DZFrontSteel
# 0.1 cm) and WBPL "FCS ECal tower back plastic plate" (DZBackPlastic 0.5 cm), each placed at both stack ends inside
# the tower WTOW (lines 214-233); order as there (steel next to the stack on the readout side, plastic next to it on
# the loop side). Not confirmed as hardware: PHENIX papers describe no per-module plates (module_spec.md); STAR's
# photo of the refurbished ECal shows a black front plate on the readout side. Plastic: G4_PLEXIGLASS (STAR: an
# effective plastic of density 1.18). No WLS fibers (user, 2026-12-19), as STAR and the old SoLID LAEC.
# Tower k of a module: 1 (-x, -y), 2 (+x, -y), 3 (-x, +y), 4 (+x, +y).

my $D = $DetectorName;

sub P
{
	my $k = shift;
	die "missing parameter $k\n" unless exists $parameters{$k};
	return $parameters{$k};
}

sub put_det
{
	my %a = @_;
	my %detector = init_det();
	$detector{"name"}        = $a{name};
	$detector{"mother"}      = $a{mother};
	$detector{"description"} = $a{desc};
	$detector{"pos"}         = $a{pos} // "0*cm 0*cm 0*cm";
	$detector{"rotation"}    = "0*deg 0*deg 0*deg";
	$detector{"color"}       = $a{color};
	$detector{"type"}        = $a{type};
	$detector{"dimensions"}  = $a{dims};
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

sub fmt { return sprintf("%.6f", shift); }

sub solid_star_fecal_geometry
{
	my $half   = P("tower_dx") / 2;
	my $pitch  = P("tower_pitch");
	my $nlay   = P("n_layer");
	my ($dsc, $dpa, $dpb) = (P("dz_scint"), P("dz_paper"), P("dz_lead"));
	my ($dst, $dpl)       = (P("dz_steel"), P("dz_plastic"));
	my ($dloop, $dstack, $dtow) = (P("dz_loop"), P("dz_stack"), P("dz_tower"));
	my $zf     = P("z_front");
	my $zmom   = $zf + $dtow / 2;                        # mother centre (global)

	# z of each piece, relative to the mother centre
	my $z0 = -$dtow / 2;
	my $dbox   = $dstack + 2 * ($dst + $dpl);              # tower box: stack + plates at both ends
	my $z_stack = $z0 + $dloop + $dbox / 2;                # tower box centre = stack centre (plates symmetric)
	# plates, relative to the tower box centre
	my $z_st_u = -$dbox / 2 + $dst / 2;
	my $z_pl_u = -$dbox / 2 + $dst + $dpl / 2;
	my $z_st_d = $dstack / 2 + $dst / 2;
	my $z_pl_d = $dstack / 2 + $dst + $dpl / 2;

	put_det(name => "$D\_0mother", mother => "root", desc => "STAR FCS ECal LAEC mother (air)",
	        pos => "0*cm 0*cm " . fmt($zmom) . "*cm", color => "ffffff", type => "Tube",
	        dims => fmt(P("mother_rmin")) . "*cm " . fmt(P("mother_rmax")) . "*cm " . fmt($dtow / 2) . "*cm 0*deg 360*deg",
	        mat => "G4_AIR", visible => 0);

	# tower list: (id, x, y)
	my @towers;
	for (my $m = 1; $m <= P("nmodule"); $m++) {
		my ($mx, $my) = (P("mod$m\_x"), P("mod$m\_y"));
		my @dxy = ([-1, -1], [1, -1], [-1, 1], [1, 1]);
		for (my $t = 1; $t <= 4; $t++) {
			push @towers, [1000 * $m + 10 * $t, $mx + $dxy[$t-1][0] * $pitch / 2, $my + $dxy[$t-1][1] * $pitch / 2];
		}
	}

	my $boxdims = sub { my $dz = shift; return fmt($half) . "*cm " . fmt($half) . "*cm " . fmt($dz / 2) . "*cm"; };
	my $first = $towers[0];

	# original tower and its layers
	put_det(name => "$D\_1tower", mother => "$D\_0mother", desc => "tower $first->[0]: scintillator stack + plates (sensitive)",
	        pos => fmt($first->[1]) . "*cm " . fmt($first->[2]) . "*cm " . fmt($z_stack) . "*cm",
	        color => "88ff88", type => "Box", dims => $boxdims->($dbox), mat => "G4_POLYSTYRENE",
	        sens => "solid_star_fecal", ids => "id manual $first->[0]");
	# end plates inside the tower (originals upstream, copies downstream)
	foreach my $p (["steel", "G4_Fe", $dst, $z_st_u, $z_st_d, "aaaaaa"], ["plast", "G4_PLEXIGLASS", $dpl, $z_pl_u, $z_pl_d, "ccccff"]) {
		my ($nm, $mat, $dz, $zu, $zd, $col) = @$p;
		put_det(name => "$D\_2$nm\_u", mother => "$D\_1tower", desc => "$nm plate, upstream end",
		        pos => "0*cm 0*cm " . fmt($zu) . "*cm", color => $col, type => "Box", dims => $boxdims->($dz), mat => $mat);
		put_det(name => "$D\_3$nm\_d", mother => "$D\_1tower", desc => "$nm plate, downstream end",
		        pos => "0*cm 0*cm " . fmt($zd) . "*cm", color => $col, type => "CopyOf $D\_2$nm\_u", dims => $boxdims->($dz), mat => $mat);
	}
	my ($kp, $kl) = (0, 0);
	my $z = -$dstack / 2;
	for (my $i = 1; $i <= $nlay; $i++) {
		foreach my $zp ($z + $dpa / 2, $z + $dpa + $dsc + $dpa / 2) {
			$kp++;
			put_det(name => ($kp == 1 ? "$D\_2paper" : "$D\_3paper_$kp"), mother => "$D\_1tower", desc => "paper sheet $kp",
			        pos => "0*cm 0*cm " . fmt($zp) . "*cm", color => "ffffcc",
			        type => ($kp == 1 ? "Box" : "CopyOf $D\_2paper"), dims => $boxdims->($dpa),
			        mat => "SL_starfecal_paper", visible => 0);
		}
		$z += 2 * $dpa + $dsc;
		if ($i < $nlay) {
			$kl++;
			put_det(name => ($kl == 1 ? "$D\_2pb" : "$D\_3pb_$kl"), mother => "$D\_1tower", desc => "lead plate $kl",
			        pos => "0*cm 0*cm " . fmt($z + $dpb / 2) . "*cm", color => "666666",
			        type => ($kl == 1 ? "Box" : "CopyOf $D\_2pb"), dims => $boxdims->($dpb),
			        mat => "G4_Pb", visible => 0);
			$z += $dpb;
		}
	}
	die "stack length mismatch: $z vs " . ($dstack / 2) . "\n" if abs($z - $dstack / 2) > 1e-6;

	# copies of the tower
	for (my $k = 1; $k < @towers; $k++) {
		my ($id, $x, $y) = @{$towers[$k]};
		put_det(name => "$D\_4tower_$id", mother => "$D\_0mother", desc => "tower $id: scintillator stack + plates (sensitive)",
		        pos => fmt($x) . "*cm " . fmt($y) . "*cm " . fmt($z_stack) . "*cm",
		        color => "88ff88", type => "CopyOf $D\_1tower", dims => $boxdims->($dbox), mat => "G4_POLYSTYRENE",
		        sens => "solid_star_fecal", ids => "id manual $id");
	}

	printf("Built %d towers (%d modules); %d paper sheets and %d lead plates per tower; stack z %.3f to %.3f cm\n",
	       scalar @towers, P("nmodule"), $kp, $kl, $zmom + $z_stack - $dstack / 2, $zmom + $z_stack + $dstack / 2);
}

1;
