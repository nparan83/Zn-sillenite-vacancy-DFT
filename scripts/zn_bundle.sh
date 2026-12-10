#!/bin/bash
# zn_bundle.sh : concatenates the reader outputs in data/ into one text file for numerical-provenance audits
# usage: bash scripts/zn_bundle.sh > kaynak_birlesik_SilenitZn.txt   (header with glossary and literature values: docs/bundle_header.txt)
cd "$(dirname "$0")/.."
cat docs/bundle_header.txt
sec() { printf '\n%s\n### FILE: %s   (produced by %s)\n%s\n' "$(printf '=%.0s' {1..100})" "$1" "$2" "$(printf '=%.0s' {1..100})"; cat "$1"; }
sec data/zn_z0.log "scripts/zn_z0.py (Table 1 counts; Radaev geometry check)"
sec data/zn_z2_oku.log "scripts/zn_z1.py oku (cutoff and k tests)"
sec data/zn_z2c_oku.log "scripts/zn_z2c.py (k-mesh tests)"
sec data/zn_z3_oku.log "scripts/zn_z3.py oku (relaxations, single points, forces, stresses, geometry)"
sec data/zn_veri.csv "scripts/zn_csv.py (final energies and geometry of all configurations)"
sec data/zn_gap_sp_k223_rerun.log "scripts/zn_gap.py (Kohn-Sham gaps)"
sec data/zn_eint.log "scripts/zn_eint.py (E_int; single-vacancy difference)"
sec data/zn_pres.log "scripts/zn_pres.py (residual pressures; harmonic estimate)"
sec data/zn_geo_tet.log "scripts/zn_geo_tet.py (Bi_tet and Zn coordination; largest O shift)"
sec data/zn_z4_oku_rerun.log "scripts/zn_z4.py oku (Lowdin, 6s weights, PAW gaps: S60, V1P0, BB2)"
sec data/zn_s60_band.log "scripts/zn_s60_band.py (orbital character of the empty CBM bands of S60)"
sec data/zn_elf_profile.log "scripts/figures/figS1_elf_profile.py (ELF along Bi -> vacancy lines; Fig. 5)"
sec data/zn_elf_tr2_summary.log "scripts/zn_tr2_summary.py from data/zn_elf_tr2.csv (radial-profile descriptor: S60, V1P0, BB2)"
sec data/zn_z5_oku.log "scripts/zn_z5.py oku (AB1, BS1, BC1 Lowdin and geometry; symmetry-free relaxations of BB1, AB1)"
sec data/zn_z5_pdos.log "scripts/zn_z4.py oku applied to AB1, BS1, BC1 (6s weights)"
sec data/zn_z5_tr2.log "scripts/zn_z5_tr2.py (radial-profile descriptor: AB1, BS1, BC1)"
sec data/pseudo_md5.txt "md5sum of the pseudopotential files"
printf '\n%s\n### OUTPUT: python3 scripts/check_numbers.py data/zn_veri.csv\n%s\n' "$(printf '=%.0s' {1..100})" "$(printf '=%.0s' {1..100})"; python3 scripts/check_numbers.py data/zn_veri.csv
