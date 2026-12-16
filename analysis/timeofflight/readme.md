# timeofflight

Particle identification (PID) by time of flight (TOF) for SoLID: the time difference between particles at the same momentum, and the pi/K cut that meets a kaon contamination requirement for a given timing resolution. These are analytic calculations with a toy MC; no gemc output is needed.

## files

| file | what |
|---|---|
| `tofpid.C` | Δt (p-π, p-K, K-π) vs momentum for a flight path d, with a red reference line at 0.3 ns |
| `tofpid_FA.pdf` | `tofpid.C` with d = 786 cm (SIDIS forward angle) |
| `tofpid_LA.pdf` | `tofpid.C` with d = 266 cm (J/psi-TCS large angle) |
| `tofcut.C` | π/K TOF m² at three momenta for two π:K ratios, the π/K separation line, and the pion cut for a given kaon contamination |
| `tofcut_FA_100ps_10to1_20to1_p3_3.5_4.pdf` | `tofcut.C(100,786,10,20,0.01,3,3.5,4)` |

## run

    root -l tofpid.C                                      # pick d at the top of the macro
    root -l -b -q 'tofcut.C(100,786,10,20,0.01,3,3.5,4)'  # sigma_t (ps), d (cm), pi:K ratio top row, bottom row, max K/pi, p1 p2 p3 (GeV)

`tofcut.C` saves `tofcut_sigma<sigma>ps_<ratio1>to1_<ratio2>to1_p<p1>_<p2>_<p3>.pdf`.

## flight path

d is the straight-line path from the target center to the TOF detector, Δz / cos θ, where θ is the polar angle. In a uniform solenoid field p_z is constant, so the helix length is the same Δz / cos θ; only the fringe field changes it.

| setup | Δz (cm) | θ | d (cm) |
|---|---|---|---|
| SIDIS forward angle (FA) | 350 + 430 | 7° | 786 |
| J/psi-TCS FA | 315 + 415 | 10° | 741 |
| J/psi-TCS large angle (LA) | 315 − 65 | 20° | 266 |

θ is the smallest angle of each acceptance. At the FA largest angle, 14.8°, d is about 2.6% longer.

## how to calculate the flight time difference

Units: p and m in GeV, d in cm, t in ns, c = 29.979 cm/ns.

1. Velocity of each particle at momentum p:
   1/β = √(p² + m²) / p
2. Flight time over the path d:
   t = (d / c) · (1/β) = (d / c) · √(p² + m²) / p
3. Time difference between a heavier mass m₂ and a lighter mass m₁ at the same p:
   Δt = t₂ − t₁ = (d / c) · (√(p² + m₂²) − √(p² + m₁²)) / p
4. For p ≫ m, √(p² + m²) ≈ p + m²/(2p), so
   Δt ≈ (d / 2c) · (m₂² − m₁²) / p²

Δt falls as 1/p², and the relevant mass difference is m₂² − m₁²: K-π 0.224 GeV², p-π 0.861 GeV², p-K 0.636 GeV².

Worked example, K-π at p = 3 GeV, d = 786 cm (SIDIS FA):

| quantity | π (m = 0.1396 GeV) | K (m = 0.4937 GeV) |
|---|---|---|
| 1/β | 1.00108 | 1.01345 |
| t = 26.218 ns · (1/β) | 26.247 ns | 26.571 ns |

Δt = 26.571 − 26.247 = 0.324 ns; the approximation gives (26.218 / 2) · 0.224 / 9 = 0.327 ns.

For d = 786 cm, Δt(K-π) ≈ 2.94 ns / p²; for d = 266 cm, ≈ 0.99 ns / p². In `tofpid_FA.pdf` K-π reaches 0.3 ns at p ≈ 3.1 GeV, in `tofpid_LA.pdf` at p ≈ 1.8 GeV. Δt is what a TOF measurement has to resolve: compare it with the timing resolution σ_t (see the rule of thumb below).

## how to calculate the mass resolution

TOF measures t; with p from tracking and d from the track, the mass follows from 1/β = c t / d:

m² = p² (1/β² − 1) = p² ((c t / d)² − 1)

Propagate each measurement error (partial derivatives of m²):

| source | ∂m² | contribution to σ(m²) |
|---|---|---|
| time t | ∂m²/∂t = 2 p² (1/β) c / d | 2 p² (1/β) · c σ_t / d |
| path d | ∂m²/∂d = −2 p² (1/β²) / d | 2 p² (1/β²) · σ_d / d |
| momentum p | ∂m²/∂p = 2 m² / p | 2 m² · σ_p / p |

σ(m²) = √(sum of the squares). The time and path terms act alike: a path error σ_d is a time error σ_d / (βc), so 1 cm ≈ 33 ps. For β ≈ 1 the timing term reduces to

σ(m²) ≈ 2 p² σ_t c / d

and the mass resolution is σ(m) = σ(m²) / (2m), valid while σ(m²) ≪ m².

Worked example at p = 3 GeV, d = 786 cm, σ_t = 100 ps, σ_d = 1 cm, σ_p/p = 1%:

| source | π: σ(m²) (GeV²) | K: σ(m²) (GeV²) |
|---|---|---|
| time, 100 ps | 0.0687 | 0.0696 |
| path, 1 cm | 0.0230 | 0.0235 |
| momentum, 1% | 0.0004 | 0.0049 |
| total | 0.0725 | 0.0736 |

- σ(m²) is about the same for π and K and grows as p², while the separation m_K² − m_π² = 0.224 GeV² stays fixed. Their ratio is the separation in time: 0.224 / 0.0687 = 3.27 = Δt / σ_t (the exact Δt gives 3.24).
- Timing dominates; momentum resolution matters only for heavy particles and is negligible for pions.
- For the kaon σ(m) = 0.0736 / (2 · 0.494) = 0.075 GeV. For the pion σ(m²) is larger than m_π² = 0.019 GeV², so measured m² is often negative and σ(m) is not meaningful. That is why the plots use m², not m.

## tofcut.C: pion cut for a kaon contamination requirement

Toy MC with t = d/(cβ) + Gauss(σ_t), converted to m² = p² ((c t / d)² − 1) as above. σ_t is the total timing resolution (TOF detector, start time, path length spread folded in); momentum and path length are otherwise exact, so σ(m²) ≈ 2 p² σ_t c / d.

- **π/K separation line** (dashed): where the π and K distributions cross, equal counts, at t = (t_π + t_K)/2 + σ_t² ln(N_π/N_K) / Δt. With π:K = 10:1 it sits on the kaon side of the time midpoint.
- **Pion cut** (solid, green): the loosest cut, i.e. the highest pion efficiency, that keeps the kaons passing it at or below a set fraction of the selected pions (K/π = 0.01 by default).
- **Rows**: top π:K = ratio1:1, bottom ratio2:1; columns are the three momenta. Pion efficiency and K/π are analytic for Gaussian timing; the toy MC agrees with them within 0.001.

Result for σ_t = 100 ps, d = 786 cm, π:K = 10:1, K/π ≤ 0.01 (top row of `tofcut_FA_100ps_10to1_20to1_p3_3.5_4.pdf`):

| p (GeV) | Δt K-π | σ(m²) (GeV²) | separation line: m², π eff, K/π | K/π = 0.01 cut: m², π eff |
|---|---|---|---|---|
| 3 | 0.324 ns = 3.24 σ_t | 0.069 | 0.180, 0.990, 0.018 | 0.154, 0.974 |
| 3.5 | 0.239 ns = 2.39 σ_t | 0.093 | 0.222, 0.985, 0.042 | 0.114, 0.844 |
| 4 | 0.183 ns = 1.83 σ_t | 0.122 | 0.286, 0.985, 0.064 | 0.054, 0.612 |

A cut at the separation line fails K/π ≤ 0.01 at all three momenta. The 0.01 cut can always be reached, because the kaon tail falls faster than the pion tail, but it costs pion efficiency as p rises.

Pion efficiency at the K/π = 0.01 cut for the two π:K ratios (top and bottom rows of the pdf):

| π:K | p = 3 GeV | p = 3.5 GeV | p = 4 GeV |
|---|---|---|---|
| 10:1 | 0.974 | 0.844 | 0.612 |
| 20:1 | 0.992 | 0.933 | 0.798 |

With 20:1 there are half as many kaons per pion, so twice the fraction of kaons may pass (K/π with no cut is 0.05 instead of 0.10).

Rule of thumb for Gaussian timing, π:K = 10:1:

| requirement | Δt needed |
|---|---|
| K/π ≤ 0.01 in the pion sample, cut at the time midpoint | 2.67 σ_t (pion efficiency 0.91) |
| same, 99% pion efficiency | 3.61 σ_t |
| π/K ≤ 0.01 in the kaon sample, cut at the time midpoint | 6.18 σ_t |

## caveats

- Timing is Gaussian. Real TOF detectors (e.g. MRPC) have non-Gaussian tails, which matter most for the strict cuts (6 σ_t).
- The π/K ratio depends on momentum and is often above 10 at high p.
- The 40 cm SIDIS He3 target changes d by about ±2.5% if the vertex is not used; fold it into σ_t.
