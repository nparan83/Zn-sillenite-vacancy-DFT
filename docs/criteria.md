# Thresholds and their application (dated record)

This file is the record referred to in Section 2.8 of the paper. The criteria below were written on 12 November 2026, before any calculation on the zinc compound was run, and their thresholds were not changed afterwards. Where a criterion needed an operational definition, the rule was written down and dated before the calculations it applies to were run (Section 2). Criteria that were not met are listed in the same way as those that were. Energy differences below 5 meV per cell are not interpreted.

Section, table and figure numbers refer to the manuscript version that accompanies the repository release.

## 1. Criteria, thresholds and outcomes

| | Criterion | Threshold | Outcome |
|---|---|---|---|
| C1 | Plane-wave cutoff: change of ΔE(A+B − B+B′) between 80 and 100 Ry (unrelaxed test pair) | ≤ 5 meV | Pass (0.9 meV) → 80/320 Ry |
| C2 | Pressure: \|P₈₀ − P₁₀₀\| | ≤ 1 kbar | Fail at 80 Ry (2.78 kbar); 90 Ry 0.29 kbar → stresses at 90/360 Ry |
| C3 | k mesh: dE per atom and change of the configuration difference to the next denser mesh | ≤ 0.5 meV/atom and ≤ 5 meV | Fail for 2×2×2 (+18.6 meV); pass for 2×2×3 (−0.6 and −2.9 meV) |
| C3b | Force on the energy mesh after relaxation on the coarse mesh | largest component ≤ 10⁻³ Ry/bohr | Fail for 13 of 16 H-cell structures → relaxation continued on the energy mesh (rule R5); all pass afterwards; energy change 1.4–5.2 meV |
| C3c | k convergence of relaxed O60 and O59 (2×2×3 → 2×2×4 and 3×3×3) | ≤ 5 meV per cell | Pass (\|ΔE\| ≤ 0.9 meV for O60, V1P0, V1Q1) |
| C4 | ZnO total energy versus 120 Ry | ≤ 1 meV/atom | Pass at 120 Ry (0.45 meV/atom); no ZnO-containing quantity is reported |
| C5 | Residual stress of the lowest O58 configuration (90/360 Ry): pressure and spread of principal stresses | both ≤ 5 kbar | Pass (BB2: 2.07 kbar; spread 4.40 kbar) |
| C6 | Energetic confirmation of the neutron (B+B′) model: lowest configuration is B+B′ and the lowest non-B+B′ configuration lies above it by | ≥ 0.10 eV | Pass (AB1, +0.756 eV; 7 non-B+B′ configurations computed) |
| C7(i) | Mean Bi_tet offset toward the vacancy (scaled by a_exp/a_PBE) in the lowest configuration | 0.336–0.372 Å | Fail (0.241 Å) |
| C7(ii) | Mean radial distance of the ten O(3) atoms from the ideal 2a site (scaled) | 1.889–2.005 Å | Pass (1.979 Å) |
| C8 | Orientation of the two [BiO₃] umbrellas among the six B+B′ configurations | spread < 25 meV: no preference; gap to second > 50 meV: short-range-order tendency; otherwise no claim | No claim (spread 283 meV; gap 32.0 meV) |
| C9 | Robustness to the cation arrangement (T cell): class ordering preserved and the non-B+B′ − B+B′ gap equal to the H-cell value within | ± 0.10 eV | Fail (ordering preserved; gap 0.571 eV in T versus 0.756 eV in H, difference −0.185 eV; 6/6 B+B′ and 2/8 A+B computed in T) |
| C10 | Definitions of E_int and of the O-rich formation energies | — | Applied as defined; absolute O-rich formation energies not interpreted and, from manuscript v1.7 on, not reported |
| C11 | Band gaps from Kohn–Sham eigenvalues by electron counting | — | Reported without claim of agreement with experiment |
| C12 | Novelty relative to the Fe analogue: (a) C8 gap > 50 meV; (b) \|E_int\| ≥ 0.10 eV; (c) an A+B or B+B configuration within 0.30 eV of B+B′ | at least one | Fail — (a) 32.0 meV; (b) +55.8 meV; (c) 0.756 eV |

## 2. Application rules (each written before the calculations it governs)

- **R1 (13 Nov).** k mesh selection: 2×2×3 is accepted only if both the 2×2×4 (along c) and the 3×3×3 (in-plane) comparisons pass C3.
- **R2 (13 Nov).** C3c added: relaxed O60 and O59 structures must be converged to within 5 meV per cell on the energy mesh; otherwise their energies are taken from the denser mesh.
- **R3 (13 Nov).** C5 is evaluated with a 90/360 Ry single point at the relaxed geometry of the lowest O58 configuration.
- **R4 (13 Nov).** For cost reasons atomic positions are relaxed on the 1×1×2 mesh; energies come from 2×2×3 single points; C3b is checked on the single point.
- **R5 (18 Nov).** A structure failing C3b is relaxed further on the energy mesh with a force threshold equal to the C3b threshold (10⁻³ Ry/bohr); the final energy of that run is used, and the energy change is reported. Rankings, C5 and C7 use the continued geometries.
- **R6 (13 Nov).** Starting geometry: ideal Radaev positions; a Bi_tet that has lost exactly one O(3) is displaced by 0.020a toward its vacancy; all other atoms, including Zn, start at the ideal positions. The same rule applies to every class.
- **R7 (13 Nov).** E_int is evaluated with the two single-vacancy structures that make up the lowest O58 configuration.
- **R8 (16 Nov).** The B+C representative removes the on-axis O(2) neighbour of Bi-II; chosen before any B+C energy was computed.
- **R9 (16 Nov).** C7 is judged only for the lowest O58 configuration; the offsets of all B+B′ configurations, the reference-independent umbrella geometry and the change of the offset during relaxation are reported as information.
- **R10 (17 Nov).** The anisotropy in C5 is the spread of the principal stresses (eigenvalues of the stress tensor), because differences of diagonal components depend on the axes and vanish by symmetry in a P3 cell expressed in cubic axes. Disclosure: the stress tensor of BB1 had been seen before this rule was written; the rule is stricter than the diagonal reading (BB1 would pass the diagonal reading and fails this one, 5.22 kbar). BB1 is not the lowest configuration.
- **R11 (19 Nov).** Additional A+A (both) and A+B (two) configurations were added with the same protocol; C6 and C12(c) are re-evaluated with them.
- **R12 (19 Nov; corrected 21 Nov).** Volume test: BB2 relaxed at a = 10.207 Å. The pre-written interpretation ("inside the C7(i) range: consistent with the PBE volume error; outside: independent of volume") turned out to be a false dichotomy: the offset is outside the range (0.327 Å) but changes strongly with volume (0.245 Å unscaled at a_PBE). Only the measured values are reported; the C7 verdict is unchanged.
- **R13 (21 Nov).** T cell: all six B+B′ and two A+B configurations; relaxation mesh 2×2×1, energy mesh 3×3×2, accepted after the ideal-O60 test passed (−0.7 meV to 4×4×2, < 0.1 meV to 3×3×3).
- **R14 (25 Nov).** Spin test for V1P0 and BB2: the non-spin-polarized ground state is confirmed if the free spin-polarized solution has \|M_tot\| < 0.01 μB, \|M_abs\| < 0.05 μB and \|ΔE\| < 1 meV. Outcome: both moments vanish, but ΔE = +1.10 and +1.09 meV, so the energy condition is missed by 0.1 meV. The spin-polarized solutions lie above, not below, the non-spin-polarized ones; the triplet states lie 1.51 eV (V1P0) and 2.40 eV (BB2) higher.
- **R15 (26 Nov).** Radial-profile ELF descriptor of the paper's Ref. on shell maxima (Paran, submitted), applied to all 38 Bi sites of S60, V1P0 and BB2 with R_m = 2.6 Å, θ = 45°, Δr = 0.05 Å (variations: R_m = 2.8, 3.4 Å; θ = 30°, 60°; Δr = 0.10, 0.20 Å). A site has a lone-pair maximum if its prominence is ≥ 0.10 and the maximum lies ≥ 2.0 Å from every O nucleus, and none if its prominence is ≤ 0.02. Expected pattern: S60 Bi-I, Bi-II none; V1P0 Bi-I present, Bi-II none; BB2 both present; all framework Bi present. The lone-pair wording is used only if this pattern holds at the main setting and at R_m = 2.8 Å and Δr = 0.10 Å. Outcome: the pattern holds in every setting listed except Δr = 0.20 Å, where some framework sites fall below 0.10.

## 3. Additions after 8 December 2026 (before the AI review round)

- **Residual-pressure estimate (0 core-hours).** Pressures of the runs that give the tabulated energies, shifted by the 80 → 90 Ry offset measured on BB2 and BB1 (+3.08 kbar), and the harmonic estimate ΔE = −P²V/(2B₀) with B₀ = 48 GPa (lowest measured sillenite bulk modulus, Bi₁₂TiO₂₀). Reported as an upper bound; tabulated energies are uncorrected. `data/zn_pres.log`, `scripts/zn_pres.py`.
- **H1 (planned 8 Dec):** PAW Löwdin + ELF descriptor for AB1, BS1 and BC1 at their final geometries, same settings as Z4 (Section 2.7). Question: where do the electrons go when a vacancy is not of B+B′ type?
- **H2 (planned 8 Dec):** BB1 and AB1, both relaxed within P3, re-relaxed without symmetry from positions displaced randomly by up to ±0.05 Å per Cartesian component (seeds 11, 12); k112 relaxation (10⁻⁴ Ry/bohr), then continuation on the energy mesh (10⁻³ Ry/bohr). Reading rule, written before the runs: if the symmetry-free relaxation ends within 5 meV of the P3 energy and within 0.05 Å RMS of the P3 positions, the P3 result stands; otherwise the lower energy is reported and the affected comparisons are re-evaluated.

### Outcomes (10 Dec 2026; `data/zn_z5_oku.log`)
- **H2:** both symmetry-free relaxations returned to the P3 structures. BB1: 39 BFGS steps, RMS deviation from the P3 positions 0.003 Å (max 0.014 Å), E − E(P3) = −0.04 meV on the 1×1×2 mesh; AB1: 35 steps, RMS 0.005 Å (max 0.012 Å), −0.04 meV. The reading rule is met on the relaxation mesh, where both energies are directly comparable; the continuation on the energy mesh was not run, because it would start from a geometry identical to the P3 one within 0.005 Å RMS. The P3 results stand.
- **H1:** Löwdin populations (PAW, final NC geometries). In AB1, BS1 and BC1 the Zn population (11.773–11.775) is the same as in S60, V1P0 and BB2 (11.777–11.780). The Bi_tet that keeps four O(3) atoms in AB1 has total population 13.745 (S60 Bi_tet 13.223–13.230; three-coordinate Bi_tet 13.809–13.835) and 6s population 1.937, above the framework mean (1.857), i.e. r = −0.17; Bi-II of BS1 (three O at 2.19–2.23 Å, fourth at 2.61 Å) has 13.757 and r = −0.10; Bi-II of BC1, three-coordinate after its on-axis O(3) moved away, has r = 0.05.
