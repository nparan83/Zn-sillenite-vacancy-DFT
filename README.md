# Zn-sillenite-vacancy-DFT

Data and code for

> N. Paran, *Oxygen-vacancy chemistry of zinc sillenite Bi₃₈ZnO₅₈ from first principles* (submitted).

**Status:** the repository is being assembled. The calculation files (`calculations/`), the derived data (`data/`) and the table/figure map below are added before the first release; until then only the scripts are present.

All first-principles calculations were performed with Quantum ESPRESSO 7.2 (PBE; SG15 ONCV pseudopotentials v1.0, 80/320 Ry for energies and 90/360 Ry for stresses; PAW datasets from pslibrary 1.0.0 for projections). The pseudopotential files are not redistributed; their md5 checksums are listed in `data/pseudo_md5.txt`.

## Scripts

| File | Purpose |
|---|---|
| `scripts/zn_z0.py` | Radaev (1991) structure check, supercell classes, symmetry-inequivalent vacancy pairs (Table 1) |
| `scripts/zn_z1.py` | supercell and input generation, convergence tests |
| `scripts/zn_z2c.py` | k-point convergence of the configuration energy difference |
| `scripts/zn_z3.py` | configuration inputs (H and T cells), relaxation continuation, single points, reader (energies, forces, stresses, geometry) |
| `scripts/zn_csv.py` | derived data file `zn_veri.csv` (energies and geometry of all configurations) |
| `scripts/zn_eint.py` | vacancy interaction and formation energies |
| `scripts/zn_gap.py` | Kohn–Sham gaps by electron counting |
| `scripts/zn_z4.py` | PAW projections (Löwdin 6s populations, Bi 6s PDOS weights) and ELF inputs |
| `scripts/spin_in.py` | spin-polarized test inputs |
| `scripts/figures/` | figure scripts (Google Colab cells): Figs. 1–4 and Fig. S1 |

Some comments and printed labels are in Turkish (oku = read, uret = generate, devam = continuation, kayma = offset).

## Licence

Code: MIT (see `LICENSE`). Data: CC BY 4.0.

## Contact

Nejdet Paran, Department of Physics, Faculty of Science, Erciyes University, Kayseri, Türkiye — nejdetparan@erciyes.edu.tr — ORCID 0000-0003-0317-0438
