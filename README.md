# Zn-sillenite-vacancy-DFT

Data and code for

> N. Paran, *Oxygen-vacancy chemistry of zinc sillenite Bi₃₈ZnO₅₈ from first principles* (submitted).

All first-principles calculations were performed with Quantum ESPRESSO 7.2 using the PBE functional. Total energies, forces and geometries use SG15 ONCV pseudopotentials v1.0 (Bi 15, Zn 20, O 6 valence electrons) at 80/320 Ry; stresses use 90/360 Ry. Projected densities of states and Löwdin populations use pslibrary 1.0.0 PAW datasets (Bi.pbe-dn, Zn.pbe-dnl, O.pbe-n) at 60/480 Ry. The pseudopotential files are not redistributed; their md5 checksums are listed in `data/pseudo_md5.txt`.

## Layout

| Folder | Content |
|---|---|
| `calculations/01_yakinsama/` | cutoff and k-point convergence tests: two unrelaxed test configurations X1 (B+B′) and X2 (A+B), ideal (unrelaxed) S60, wurtzite ZnO cutoff test (Section 2.4) |
| `calculations/03_site/<label>/` | one folder per configuration (labels as in Table 2 of the paper). `run.in`/`run.out.gz`: relaxation on the coarse mesh (1×1×2 for the H cell, 2×2×1 for the T cell); `run_N.out.gz`: earlier parts of relaxations restarted after the wall-time limit; `sp_k223/` (H) or `sp_k332/` (T): single point on the energy mesh; `rel_k223/`: relaxation continued on the energy mesh where the single-point force exceeded 10⁻³ Ry/bohr; `sp_k224/`, `sp_k333/`: k-point checks of the relaxed O60 and O59 structures; `*_e090/`: 90/360 Ry stress calculation; `rel_aexp/`: relaxation at the experimental lattice parameter (BB1, BB2) |
| `calculations/03_site/S60T/ideal_k*/` | k-point test of the T cell |
| `calculations/03_site/SPIN/` | spin-polarized tests of V1P0 and BB2 (free moment and total moment fixed at 2 μB) |
| `calculations/04_elek/<S60,V1P0,BB2>/` | PAW single point (`paw.in`), projwfc (`proj.in`; Löwdin populations in `proj.out.gz`), Bi and total PDOS files, norm-conserving single point (`nc.in`) and ELF (`elf.in`) |
| `calculations/**/out/*.save/data-file-schema.xml.gz` | QE XML files (eigenvalues used for the gaps; final positions) |
| `reference/` | isolated O₂ (triplet, 14.0 Å cubic box, 80/320 Ry) |
| `data/` | derived data files and reader output (see below) |
| `scripts/` | input generation, readers and analysis; `scripts/figures/` figure scripts (Google Colab cells); `scripts/jobs/` SLURM job scripts |

All `.out` and XML files are gzip-compressed; input files are plain text. Wavefunctions and charge densities are not included.

## From files to results

| Manuscript item | Data file | Produced by |
|---|---|---|
| Table 1: vacancy-pair counts and symmetry-inequivalent configurations | `data/zn_z0.log` | `scripts/zn_z0.py` |
| Table 2: configurations | `calculations/03_site/*/run.in` | `scripts/zn_z1.py`, `scripts/zn_z3.py uret` |
| Section 2.4: cutoff and k-point convergence | `calculations/01_yakinsama/`; `data/zn_z2_oku.log`, `data/zn_z2c_oku.log` | `scripts/zn_z1.py oku`, `scripts/zn_z2c.py` |
| Section 2.4: continuation energies, single-point forces, residual stress of BB2 | `data/zn_z3_oku.log` | `scripts/zn_z3.py oku` |
| Section 2.1: spin-polarized test | `calculations/03_site/SPIN/*/run.out.gz` | `scripts/spin_in.py` |
| Table 3, Fig. 1: energies of the O58 configurations (H cell) | `data/zn_veri.csv` (column `E_Ry`) | `scripts/zn_csv.py`; figure `scripts/figures/fig1_energies.py` |
| Table 3: Kohn–Sham gaps; Section 3.1: gap of S60 | `data/zn_gap_sp_k223_rerun.log` (also `data/zn_gap_z3.log`) | `scripts/zn_gap.py` |
| Table 4: energies in the T cell | `data/zn_veri.csv` | `scripts/zn_csv.py` |
| Sections 3.1, 3.3: E(V1P0) − E(V1Q1), E_int (Eq. 1) | `data/zn_eint.log` | `scripts/zn_eint.py` |
| Section 3.4: B+B′/A+B energy gap in both cells; BB1 − BB2 at the experimental lattice parameter | `data/zn_veri.csv` | `scripts/check_numbers.py` |
| Section 3.5, Fig. 2: Bi_tet offset, O(3)–2a distance, umbrella geometry, Zn displacement, Boltzmann average | `data/zn_veri.csv`; per-site distances in `data/zn_z3_oku.log` | `scripts/zn_csv.py`, `scripts/check_numbers.py`; figure `scripts/figures/fig2_offset.py` |
| Table 5: Löwdin 6s populations, ratio r, Bi 6s weight above the CBM, PAW gaps | `calculations/04_elek/*/proj.out.gz`, PDOS files; `data/zn_z4_oku_rerun.log` | `scripts/zn_z4.py oku` |
| Fig. 3: Bi 6s PDOS | `data/z4_pdos.csv` | `scripts/zn_z4.py oku`; figure `scripts/figures/fig3_pdos.py` |
| Figs. 4 and 5: ELF map and line profiles | `data/z4_elf.tgz` (Gaussian cube files) | figures `scripts/figures/fig4_elf_map.py`, `scripts/figures/figS1_elf_profile.py` (Fig. 5) |
| Section 3.6, Table 6, Fig. 6: radial-profile ELF descriptor (prominence) of all 38 Bi sites, all mask/bin settings | `data/zn_elf_tr2.csv` | `scripts/figures/figS2_elf_tr2.py` (Fig. 6; reads `data/z4_elf.tgz`) |
| Section 2.4, Tables 3–4: residual pressures and harmonic volume-relaxation estimate | `data/zn_pres.log` | `scripts/zn_pres.py` |
| Section 3.5: Bi_tet and Zn coordination in every configuration (A+B, BC1) | `data/zn_geo_tet.log` | `scripts/zn_geo_tet.py` |
| Section 3.6: orbital character of the empty CBM bands of S60 (59 % O 2p, 25 % Bi_tet 6s) | `data/zn_s60_band.log` | `scripts/zn_s60_band.py` |
| Sections 2.3, 3.7, Tables 5–6: symmetry-free test (BB1, AB1) and electronic structure of AB1, BS1, BC1 (Löwdin, 6s weights, Zn populations) | `data/zn_z5_oku.log`, `data/zn_z5_pdos.log` | `scripts/zn_z5.py` (with `scripts/zn_z4.py`) |
| Section 3.7, Table 6: radial-profile ELF descriptor of AB1, BS1, BC1 | `data/zn_z5_tr2.csv`, `data/zn_z5_tr2.log` | `scripts/zn_z5_tr2.py` (reads `data/z5_elf.tgz`) |
| Section 2.8: dated thresholds and their outcomes | `docs/criteria.md` | — |
| Section 3.6, Fig. 5: ELF maxima along the Bi_tet → vacancy lines | `data/zn_elf_profile.log` | `scripts/figures/figS1_elf_profile.py` (reads `data/z4_elf.tgz`) |
| Table 6 (S60, V1P0, BB2): per-setting summary of the descriptor | `data/zn_elf_tr2_summary.log` | `scripts/zn_tr2_summary.py` |
| One-file bundle of all reader outputs (for audits) | — | `bash scripts/zn_bundle.sh` (header `docs/bundle_header.txt`) |
| (not used in the paper from v1.7 on) O₂ reference energy | `reference/O2.out.gz` | — |

`scripts/check_numbers.py` recomputes the energy and geometry numbers of Sections 3.2–3.5 directly from `data/zn_veri.csv`:

```
python3 scripts/check_numbers.py data/zn_veri.csv
```

## Notes

- The readers in `scripts/` were run on the original working directory (`/arf/scratch/nparan/SilenitZn`), whose `01_yakinsama/`, `03_site/` and `04_elek/` folders correspond one-to-one to `calculations/` here. To rerun them, decompress the files (`gunzip -r calculations`), create `calculations/99_analiz/` with the scripts, and set `SILZ` to the `calculations/` folder; `scripts/zn_z1.py` reads the pseudopotential folder from `SILB`.
- `data/zn_gap_sp_k223_rerun.log` and `data/zn_z4_oku_rerun.log` were produced by rerunning the unchanged scripts on the files in this repository. With Python ≥ 3.12, whose `sum()` uses compensated summation, the mean framework-Bi 6s population of S60 is printed as 1.8588 instead of 1.8587, because its exact value is 1.858750; `data/z4_pdos.csv` is the file from the original run.
- Distances in `data/zn_veri.csv` are scaled by a_exp/a_PBE (column `olcek`, 0.9828), except for the rows marked `@aexp`, which were computed at the experimental lattice parameter.
- Some comments, column headers and printed labels are in Turkish: oku = read, uret = generate, devam = continuation, kayma = offset, sinif = class, bosluk = vacancy, hucre = cell, olcek = scale factor, aci = angle, yakinsama = convergence, elek = electronic.

## Requirements

Python ≥ 3.8 with NumPy, SciPy, pandas and Matplotlib.

## Licence

Code: MIT (see `LICENSE`). Data: CC BY 4.0.

## Contact

Nejdet Paran, Department of Physics, Faculty of Science, Erciyes University, Kayseri, Türkiye — nejdetparan@erciyes.edu.tr — ORCID 0000-0003-0317-0438
