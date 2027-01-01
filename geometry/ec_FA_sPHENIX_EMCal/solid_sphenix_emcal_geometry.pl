use strict;
use warnings;
use Math::Trig;
our %configuration;
our %parameters;
our $DetectorName;
our $NoFiber;

# Volume tree (numbers from gemc_tables.py; lengths cm, angles rad):
#   root
#   └─ _0zmother              P* variations only: G4_AIR, invisible, at (0, 0, mother_z) with no rotation; its solid is
#      │                      the union _0anchor + _0env_001 + ... + _0env_<n> (Components, not placed): one envelope per
#      │                      sector (the box G4Trap with every half-length + 1 mm, at the sector's place), started from
#      │                      a tiny G4GenericTrap anchor whose frame is the mother origin (0, 0, mother_z) on the beam
#      │                      axis, so the mother follows the EC outline and a gcard rotation of _0zmother turns the whole
#      │                      EC about the vertical axis through (0, 0, mother_z), the middle of the box z range (readout front).
#      │                      The sector variation has no mother: its sector sits in root (sPHENIX frame).
#   └─ _1sphSECa_<p|m>        SS310 G4Trap: sector box original (p: z > 0 sector, m: its mirror), ncopy = sector id
#                             (coloured by half: p blue 3a6ea5, m orange d08a3a; blocks one grey 666666)
#      └─ _1sphSECa_<p|m>_in  air G4Trap: box inner volume
#         (m: all 96 blocks are _5sphBLKb_m<row>_<phi> = CopyOf the p row original, turned 180 deg about the block axis,
#         as the z < 0 sPHENIX blocks are the z > 0 ones turned around; so only p has block and fiber originals)
#         ├─ _2sphBLKa_<p|m><row>        W/epoxy G4Trap: block original (phi 0), ncopy = block 4*(row-1)+1
#         │  ├─ _3sphFIBa_<p|m><row>     PMMA clad Tube, ncopy = 10000*tower + fiber id
#         │  │  └─ _4core_<p|m><row>     polystyrene core, sensitive (solid_sphenix_emcal)
#         │  └─ _6sphFIBb_<p|m><row>_<fid>  CopyOf the clad
#         └─ _5sphBLKb_<p|m><row>_<phi>  CopyOf the block original, ncopy = block
#   _7sphSECb_<sector>        CopyOf a sector box original, ncopy = sector id
# The digits order the names so that mothers and originals sort before daughters and copies (GEMC builds the
# volumes in alphabetical order; a copy built before its original crashes: prototype/spacal_proto3).
# Core identifiers "sphSEC ncopy 0 sphBLK ncopy 0 sphFIB ncopy 0": each token appears only in the names of one
# level, so the outermost match is that level (GEMC SetId). The hit process turns the clad code into the tower.
#
# Rotations: GEMC builds M = Rz(c)*Ry(b)*Rx(a) from "a b c" and uses it as a frame (passive) rotation;
# gemc_tables.py writes the angles of M = R^T for the active rotation R. Fibers (as in spacal_proto3):
#   fiber along unit u: a = atan2(uy, uz), b = -asin(ux).

my $D = $DetectorName;

sub P
{
	my $k = shift;
	die "missing parameter $k\n" unless exists $parameters{$k};
	return $parameters{$k};
}

sub vadd { my ($u, $v) = @_; return [$u->[0]+$v->[0], $u->[1]+$v->[1], $u->[2]+$v->[2]]; }
sub vsub { my ($u, $v) = @_; return [$u->[0]-$v->[0], $u->[1]-$v->[1], $u->[2]-$v->[2]]; }
sub vscale { my ($v, $s) = @_; return [$v->[0]*$s, $v->[1]*$s, $v->[2]*$s]; }
sub vmag { my $v = shift; return sqrt($v->[0]**2 + $v->[1]**2 + $v->[2]**2); }
sub poscm { my $v = shift; return sprintf("%.8f*cm %.8f*cm %.8f*cm", @$v); }
sub rotrad { return sprintf("%.12f*rad %.12f*rad %.12f*rad", @_); }

my @TRAP = qw(pDz pTheta pPhi pDy1 pDx1 pDx2 pAlp1 pDy2 pDx3 pDx4 pAlp2);
sub trapdims
{
	my $k = shift;
	my @v = map { P("$k\_$_") } @TRAP;
	return sprintf("%.10f*cm %.12f*rad %.12f*rad %.10f*cm %.10f*cm %.10f*cm %.12f*rad %.10f*cm %.10f*cm %.10f*cm %.12f*rad", @v);
}

# Colours (user, 2026-12-21): the sector box by sPHENIX half, the blocks one grey. The z < 0 blocks are copies of the
# z > 0 originals and share their logical volume, hence their colour, so the half can only be shown on the boxes (the
# two box originals are separate volumes). The same colours are used by the 3D views (3D/layout2glb.py).
my %BOX_COLOUR = (p => "3a6ea5", m => "d08a3a");     # p: z > 0 half, blue; m: z < 0 half (mirror image), orange
my $BLOCK_COLOUR = "666666";

my $core_r = P("fiber_core_r");
my $r_out  = P("fiber_outer_r");

# Compact TEXT writer (user, 2026-12-21: smaller files, kept in git as the full geometry record). Same 18 fields and
# order as GEMC's print_det (api/perl/geometry.pm), which pads every field to a fixed width and reopens the file per
# line. GEMC's TEXT reader trims each field and needs it non-empty, so here: no padding; numbers with 9 significant
# digits (the fiber values keep their 8 decimals); description "-" for CopyOf lines (it repeated the name).
my $GEO;
sub geo_open
{
	my $file = $configuration{"detector_name"} . "__geometry_" . $configuration{"variation"} . ".txt";
	open($GEO, ">", $file) or die "cannot write $file\n";
	print "Writing $file (compact)\n";
}
sub num
{
	my $v = shift;
	return "0" if abs($v) < 5e-10;
	my $s = sprintf("%.9g", $v);
	$s = sprintf("%.12f", $v) if $s =~ /e/;
	$s =~ s/(\.\d*?)0+$/$1/;
	$s =~ s/\.$//;
	return $s;
}
sub compact { my $t = shift; $t =~ s/(-?\d+\.\d+(?:[eE][-+]?\d+)?)(?=\*)/num($1)/ge; return $t; }
sub print_compact
{
	my %d = @_;
	my @f = map { my $v = $d{$_}; $v =~ s/^\s+|\s+$//g; $v } qw(name mother description pos rotation color type dimensions
	        material mfield ncopy pMany exist visible style sensitivity hit_type identifiers);
	$_ = compact($_) for @f[3, 4, 7];
	die "empty field in $f[0]\n" if grep { $_ eq "" } @f;
	die "| in a field of $f[0]\n" if grep { /\|/ } @f;
	print $GEO join("|", @f), "\n";
}

sub put
{
	my (%a) = @_;
	my %detector = init_det();
	$detector{"name"}        = $a{name};
	$detector{"mother"}      = $a{mother};
	$detector{"description"} = $a{name};
	$detector{"pos"}         = $a{pos} // "0*cm 0*cm 0*cm";
	$detector{"rotation"}    = $a{rot} // "0*deg 0*deg 0*deg";
	$detector{"color"}       = $a{color};
	$detector{"type"}        = $a{type};
	$detector{"dimensions"}  = $a{dims} // "0";
	$detector{"material"}    = $a{mat};
	$detector{"ncopy"}       = $a{ncopy} // 1;
	$detector{"visible"}     = $a{visible} // 1;
	$detector{"style"}       = $a{style} // 0;
	$detector{"sensitivity"} = $a{sens} // "no";
	$detector{"hit_type"}    = $a{sens} // "no";
	$detector{"identifiers"} = $a{ids} // "no";
	$detector{"description"} = "-" if $a{type} =~ /^CopyOf/;
	print_compact(%detector);
}

# sPHENIX Construct_Fibers_SameLengthFiberPerTower (PHG4FullProjTiltedSpacalDetector.cc), in the block frame,
# with the sPHENIX (unplanarized) trap numbers. Port of prototype/spacal_proto3/solid_spacal_geometry.pl.
# Returns (fiber length, list of [fid, tower, center, vector]); tower = 1 + subx + 2*suby (sPHENIX sub-tower ids).
sub block_fibers
{
	my $k = shift;
	my %t = map { $_ => P("$k\_fib$_") } @TRAP;
	my ($nfx, $nfy, $skin) = (P("$k\_NFiberX"), P("$k\_NFiberY"), P("$k\_skin"));
	my ($nsx, $nsy) = (2, 2);
	my $zs = [tan($t{pTheta})*cos($t{pPhi})*$t{pDz}, tan($t{pTheta})*sin($t{pPhi})*$t{pDz}, $t{pDz}];
	my @raw;
	my $min_len = $t{pDz}*4;
	for (my $ix = 0; $ix < $nfx; $ix++) {
		my $wix  = $ix/($nfx - 1.);
		my $wdx1 = ($t{pDx1} - $skin - $r_out)*($wix*2 - 1);
		my $wdx2 = ($t{pDx2} - $skin - $r_out)*($wix*2 - 1);
		my $wdx3 = ($t{pDx3} - $skin - $r_out)*($wix*2 - 1);
		my $wdx4 = ($t{pDx4} - $skin - $r_out)*($wix*2 - 1);
		for (my $iy = 0; $iy < $nfy; $iy++) {
			next if (($ix + $iy) % 2 == 1);   # triangular pattern
			my $wiy  = $iy/($nfy - 1.);
			my $wdy1 = ($t{pDy1} - $skin - $r_out)*($wiy*2 - 1);
			my $wdy2 = ($t{pDy2} - $skin - $r_out)*($wiy*2 - 1);
			my $wdx12 = $wdx1*(1 - $wiy) + $wdx2*$wiy + $wdy1*tan($t{pAlp1});
			my $wdx34 = $wdx3*(1 - $wiy) + $wdx4*$wiy + $wdy1*tan($t{pAlp2});   # weighted_pDy1, as in sPHENIX
			my $v1  = vsub([$wdx12, $wdy1, 0], $zs);
			my $v2  = vadd([$wdx34, $wdy2, 0], $zs);
			my $vec = vsub($v2, $v1);
			my $mag = vmag($vec);
			$vec = vscale($vec, ($mag - $r_out)/$mag);   # fiber boundary protection
			my $cen = vscale(vadd($v1, $v2), 0.5);
			$min_len = vmag($vec) if vmag($vec) < $min_len;
			push(@raw, [$nfy*$ix + $iy, $ix, $iy, $cen, $vec]);
		}
	}
	my @out;
	foreach my $f (@raw) {
		my ($fid, $ix, $iy, $cen, $vec) = @$f;
		my $opt = vmag($vec);
		$cen = vadd($cen, vscale($vec, ($min_len/$opt - 1)*0.5));
		$vec = vscale($vec, $min_len/$opt);
		my $subx = ($nsx - 1) - int($ix/($nfx/$nsx));
		my $suby = ($nsy - 1) - int($iy/($nfy/$nsy));
		push(@out, [$fid, 1 + $subx + 2*$suby, $cen, $vec]);
	}
	return ($min_len, @out);
}

sub fiber_angles
{
	my $u = vscale($_[0], 1/vmag($_[0]));
	return (atan2($u->[1], $u->[2]), -asin($u->[0]));
}

sub sector_pos { my $i = shift; return poscm([P("sec$i\_x"), P("sec$i\_y"), P("sec$i\_z")]); }
sub sector_rot { my $i = shift; return rotrad(P("sec$i\_ra"), P("sec$i\_rb"), P("sec$i\_rc")); }

sub solid_sphenix_emcal_geometry
{
	my $var  = $configuration{"variation"};
	my $nsec = P("nsector");
	my $vis_fiber = ($var =~ /^sector/) ? 1 : 0;
	my $ids  = "sphSEC ncopy 0 sphBLK ncopy 0 sphFIB ncopy 0";
	geo_open();

	# first sector of each side = the original
	my %orig;
	for (my $i = 1; $i <= $nsec; $i++) {
		my $tag = (P("sec$i\_side") > 0) ? "p" : "m";
		$orig{$tag} = $i unless exists $orig{$tag};
	}

	# mother (P* variations): union of the sector envelopes, see the volume tree above
	my $smother = "root";
	if (exists $parameters{"mother_z"}) {
		$smother = "$D\_0zmother";
		my ($ax, $ay, $a) = (P("anchor_x"), P("anchor_y"), P("anchor_half"));
		put(name => "$D\_0anchor", mother => "root", color => "ccccff", type => "G4GenericTrap", mat => "Component",
		    visible => 0, dims => sprintf("%.6f*cm" . (" %.6f*cm %.6f*cm" x 8), $a,
		        ($ax-$a, $ay-$a, $ax-$a, $ay+$a, $ax+$a, $ay+$a, $ax+$a, $ay-$a) x 2));
		my $prev = "$D\_0anchor";
		for (my $i = 1; $i <= $nsec; $i++) {
			my $tag = (P("sec$i\_side") > 0) ? "p" : "m";
			my $env = sprintf("%s_0env_%03d", $D, $i);
			put(name => $env, mother => "root", pos => sector_pos($i), rot => sector_rot($i), color => "ccccff",
			    type => "G4Trap", dims => trapdims("env$tag"), mat => "Component", visible => 0);
			my $uni = ($i < $nsec) ? sprintf("%s_0uni_%03d", $D, $i) : $smother;
			put(name => $uni, mother => "root", pos => ($i < $nsec) ? undef : poscm([0, 0, P("mother_z")]),
			    color => "ccccff", type => "Operation:@ $prev + $env",
			    mat => ($i < $nsec) ? "Component" : "G4_AIR", visible => 0);
			$prev = $uni;
		}
	}

	my $nfib = 0;
	my $dump;   # fiber list (one line per fiber of each block original), written only when fibers are built
	open($dump, ">", "$D\__fiberdump_$var.txt") or die unless $NoFiber;
	foreach my $tag (sort keys %orig) {
		my $i = $orig{$tag};
		my $box = "$D\_1sphSECa_$tag";
		put(name => $box, mother => $smother, pos => sector_pos($i), rot => sector_rot($i),
		    color => $BOX_COLOUR{$tag}, type => "G4Trap", dims => trapdims("box$tag"), mat => "SL_sphemc_SS310",
		    ncopy => $i, style => 0);
		put(name => "$box\_in", mother => $box, pos => poscm([P("boxin$tag\_x"), P("boxin$tag\_y"), P("boxin$tag\_z")]),
		    color => "ccccff", type => "G4Trap", dims => trapdims("boxin$tag"), mat => "G4_AIR", visible => 0);
		for (my $row = 1; $row <= 24; $row++) {
			my $k = sprintf("blk%s%02d", $tag, $row);
			my $bname = sprintf("%s_2sphBLKa_%s%02d", $D, $tag, $row);
			for (my $phi = 0; $phi < 4; $phi++) {
				my $f = "$k\_f$phi";
				my $pos = poscm([P("$f\_x"), P("$f\_y"), P("$f\_z")]);
				my $rot = rotrad(P("$f\_ra"), P("$f\_rb"), P("$f\_rc"));
				my $blk = 4*($row - 1) + $phi + 1;
				if ($tag eq "m") {   # z < 0: copies of the z > 0 originals, turned 180 deg about the block axis (in the angles)
					put(name => sprintf("%s_5sphBLKb_m%02d_%d", $D, $row, $phi), mother => "$box\_in", pos => $pos, rot => $rot,
					    color => $BLOCK_COLOUR, type => sprintf("CopyOf %s_2sphBLKa_p%02d", $D, $row),
					    mat => "SL_sphemc_W_Epoxy", ncopy => $blk, style => 0);
				} elsif ($phi == 0) {
					put(name => $bname, mother => "$box\_in", pos => $pos, rot => $rot, color => $BLOCK_COLOUR,
					    type => "G4Trap", dims => trapdims($k), mat => "SL_sphemc_W_Epoxy", ncopy => $blk, style => 0);
				} else {
					put(name => sprintf("%s_5sphBLKb_%s%02d_%d", $D, $tag, $row, $phi), mother => "$box\_in",
					    pos => $pos, rot => $rot, color => $BLOCK_COLOUR, type => "CopyOf $bname",
					    mat => "SL_sphemc_W_Epoxy", ncopy => $blk, style => 0);
				}
			}
			next if $NoFiber || $tag eq "m";
			my ($flen, @fibers) = block_fibers($k);
			my $clad = sprintf("%s_3sphFIBa_%s%02d", $D, $tag, $row);
			my $first = 1;
			foreach my $fb (@fibers) {
				my ($fid, $tower, $cen, $vec) = @$fb;
				my $code = 10000*$tower + $fid;
				my ($fa, $fbb) = fiber_angles($vec);
				my $u = [-sin($fbb), cos($fbb)*sin($fa), cos($fbb)*cos($fa)];   # direction rebuilt from the angles
				printf $dump ("%s %d %d %d % .8f % .8f % .8f % .8f % .8f % .8f %.8f\n",
				              $tag, $row, $fid, $tower, @$cen, @{vscale($u, $flen)}, $flen);
				if ($first) {
					put(name => $clad, mother => $bname, pos => poscm($cen), rot => rotrad($fa, $fbb, 0),
					    color => "ffff00", type => "Tube", mat => "G4_PLEXIGLASS", ncopy => $code, visible => $vis_fiber,
					    dims => sprintf("0*cm %.6f*cm %.10f*cm 0*deg 360*deg", $r_out, $flen/2));
					put(name => sprintf("%s_4core_%s%02d", $D, $tag, $row), mother => $clad,
					    color => "ffff00", type => "Tube", mat => "G4_POLYSTYRENE", visible => 0,
					    dims => sprintf("0*cm %.6f*cm %.10f*cm 0*deg 360*deg", $core_r, $flen/2),
					    sens => "solid_sphenix_emcal", ids => $ids);
					$first = 0;
				} else {
					put(name => sprintf("%s_6sphFIBb_%s%02d_%d", $D, $tag, $row, $fid), mother => $bname,
					    pos => poscm($cen), rot => rotrad($fa, $fbb, 0), color => "ffff00", type => "CopyOf $clad",
					    mat => "G4_PLEXIGLASS", ncopy => $code, visible => $vis_fiber);
				}
				$nfib++;
			}
		}
	}
	close($dump) unless $NoFiber;
	for (my $i = 1; $i <= $nsec; $i++) {
		my $tag = (P("sec$i\_side") > 0) ? "p" : "m";
		next if $orig{$tag} == $i;
		put(name => "$D\_7sphSECb_$i", mother => $smother, pos => sector_pos($i), rot => sector_rot($i),
		    color => $BOX_COLOUR{$tag}, type => "CopyOf $D\_1sphSECa_$tag", mat => "SL_sphemc_SS310", ncopy => $i, style => 0);
	}
	close($GEO);
	print "Built $nsec sectors (originals: " . join(", ", map { "$_ = sector $orig{$_}" } sort keys %orig)
	    . "), $nfib fiber placements\n";
}

1;
