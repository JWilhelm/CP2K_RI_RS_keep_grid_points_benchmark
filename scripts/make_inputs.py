#!/usr/bin/env python3
"""Inputs of the RI-RS D(q) grid-point benchmark (0262).

For each crystal: run "ref" (binary with the fix, default EPS_FILTER) optimises the RI-RS grid and writes the
restart file; runs "fix_e8", "fix_e14", "master_e8", "master_e14" read that file, so these four use the same grid
and AUTO_RI basis and differ only in the binary and EPS_FILTER.
Usage: make_inputs.py <output dir>
"""
import os
import sys

# name, method, structure, lattice constant(s) [Angstrom], elements, metal
CRYSTALS = [
    # all-electron, GAPW, pc-1
    ("Li_bcc_AE", "AE", "bcc", (3.451,), ("Li",), True),
    ("Be_hcp_AE", "AE", "hcp", (2.286, 3.584), ("Be",), True),
    ("Na_bcc_AE", "AE", "bcc", (4.225,), ("Na",), True),
    ("Mg_hcp_AE", "AE", "hcp", (3.209, 5.211), ("Mg",), True),
    ("Al_fcc_AE", "AE", "fcc", (4.050,), ("Al",), True),
    ("Ne_fcc_AE", "AE", "fcc", (4.464,), ("Ne",), False),
    ("Ar_fcc_AE", "AE", "fcc", (5.311,), ("Ar",), False),
    ("C_diamond_AE", "AE", "diamond", (3.567,), ("C",), False),
    ("Si_diamond_AE", "AE", "diamond", (5.431,), ("Si",), False),
    ("SiC_zb_AE", "AE", "zincblende", (4.358,), ("Si", "C"), False),
    ("BN_zb_AE", "AE", "zincblende", (3.616,), ("B", "N"), False),
    ("AlP_zb_AE", "AE", "zincblende", (5.463,), ("Al", "P"), False),
    ("LiH_rs_AE", "AE", "rocksalt", (4.084,), ("Li", "H"), False),
    ("LiF_rs_AE", "AE", "rocksalt", (4.026,), ("Li", "F"), False),
    ("LiCl_rs_AE", "AE", "rocksalt", (5.130,), ("Li", "Cl"), False),
    ("NaCl_rs_AE", "AE", "rocksalt", (5.640,), ("Na", "Cl"), False),
    ("MgO_rs_AE", "AE", "rocksalt", (4.212,), ("Mg", "O"), False),
    ("MgS_rs_AE", "AE", "rocksalt", (5.203,), ("Mg", "S"), False),
    # pseudopotentials, GPW, GTH-PBE + DZVP-MOLOPT-SR-GTH
    ("Li_bcc_GTH", "GTH", "bcc", (3.451,), ("Li",), True),
    ("Al_fcc_GTH", "GTH", "fcc", (4.050,), ("Al",), True),
    ("Ar_fcc_GTH", "GTH", "fcc", (5.311,), ("Ar",), False),
    ("C_diamond_GTH", "GTH", "diamond", (3.567,), ("C",), False),
    ("Si_diamond_GTH", "GTH", "diamond", (5.431,), ("Si",), False),
    ("SiC_zb_GTH", "GTH", "zincblende", (4.358,), ("Si", "C"), False),
    ("BN_zb_GTH", "GTH", "zincblende", (3.616,), ("B", "N"), False),
    ("AlP_zb_GTH", "GTH", "zincblende", (5.463,), ("Al", "P"), False),
    ("GaAs_zb_GTH", "GTH", "zincblende", (5.653,), ("Ga", "As"), False),
    ("LiF_rs_GTH", "GTH", "rocksalt", (4.026,), ("Li", "F"), False),
    ("NaCl_rs_GTH", "GTH", "rocksalt", (5.640,), ("Na", "Cl"), False),
    ("MgO_rs_GTH", "GTH", "rocksalt", (4.212,), ("Mg", "O"), False),
]

GTH_VALENCE = {"Li": 3, "Al": 3, "Ar": 8, "C": 4, "Si": 4, "B": 3, "N": 5, "P": 5, "Ga": 13, "As": 5,
               "F": 7, "Na": 9, "Cl": 7, "Mg": 10, "O": 6}

RUNS = {"ref": ("pull_request", None), "fix_e8": ("pull_request", None), "fix_e14": ("pull_request", "1.0E-14"),
        "master_e8": ("current_master", None), "master_e14": ("current_master", "1.0E-14")}


def cell_and_coords(structure, lattice, elements):
    """Primitive cell vectors and Cartesian positions in Angstrom."""
    a = lattice[0]
    if structure == "bcc":
        cell = [[-a / 2, a / 2, a / 2], [a / 2, -a / 2, a / 2], [a / 2, a / 2, -a / 2]]
        return cell, [(elements[0], (0.0, 0.0, 0.0))]
    if structure == "hcp":
        c = lattice[1]
        cell = [[a, 0.0, 0.0], [-a / 2, a * 3**0.5 / 2, 0.0], [0.0, 0.0, c]]
        frac = [(1 / 3, 2 / 3, 1 / 4), (2 / 3, 1 / 3, 3 / 4)]
        coords = []
        for f in frac:
            coords.append((elements[0], tuple(sum(f[i] * cell[i][j] for i in range(3)) for j in range(3))))
        return cell, coords
    cell = [[0.0, a / 2, a / 2], [a / 2, 0.0, a / 2], [a / 2, a / 2, 0.0]]
    if structure == "fcc":
        return cell, [(elements[0], (0.0, 0.0, 0.0))]
    if structure in ("diamond", "zincblende"):
        second = elements[1] if structure == "zincblende" else elements[0]
        return cell, [(elements[0], (0.0, 0.0, 0.0)), (second, (a / 4, a / 4, a / 4))]
    if structure == "rocksalt":
        return cell, [(elements[0], (0.0, 0.0, 0.0)), (elements[1], (a / 2, 0.0, 0.0))]
    raise ValueError(structure)


def input_text(name, method, structure, lattice, elements, metal, eps_filter, restart):
    cell, coords = cell_and_coords(structure, lattice, elements)
    kpoints = "MACDONALD 4 4 4 0.125 0.125 0.0" if structure == "hcp" else "MONKHORST-PACK 4 4 4"
    if method == "AE":
        files = "    BASIS_SET_FILE_NAME EMSL_BASIS_SETS\n    POTENTIAL_FILE_NAME ALL_POTENTIALS\n"
        qs, cutoff = "      METHOD GAPW\n", "      CUTOFF 300\n      REL_CUTOFF 50\n"
    else:
        files = "    BASIS_SET_FILE_NAME BASIS_MOLOPT\n    POTENTIAL_FILE_NAME GTH_POTENTIALS\n"
        qs, cutoff = "      METHOD GPW\n", "      CUTOFF 400\n      REL_CUTOFF 60\n"
    smear = ("      &SMEAR ON\n        METHOD FERMI_DIRAC\n        ELECTRONIC_TEMPERATURE [K] 1000\n"
             "      &END SMEAR\n      ADDED_MOS -1\n") if metal else ""
    rpa_extra = ""
    if eps_filter:
        rpa_extra += f"          EPS_FILTER {eps_filter}\n"
    if restart:
        rpa_extra += f"          RESTART_FILE_NAME ../ref/{name}-RI_RS_RPA.restart\n"
    kinds = ""
    for el in sorted(set(elements)):
        if method == "AE":
            kinds += f"    &KIND {el}\n      BASIS_SET pc-1\n      POTENTIAL ALL\n    &END KIND\n"
        else:
            kinds += (f"    &KIND {el}\n      BASIS_SET DZVP-MOLOPT-SR-GTH-q{GTH_VALENCE[el]}\n"
                      f"      POTENTIAL GTH-PBE-q{GTH_VALENCE[el]}\n    &END KIND\n")
    cell_txt = "".join(f"      {v}  {x:.8f}  {y:.8f}  {z:.8f}\n" for v, (x, y, z) in zip("ABC", cell))
    coord_txt = "".join(f"      {el}  {x:.8f}  {y:.8f}  {z:.8f}\n" for el, (x, y, z) in coords)
    return f"""&GLOBAL
  PROJECT {name}
  PRINT_LEVEL MEDIUM
  RUN_TYPE ENERGY
&END GLOBAL
&FORCE_EVAL
  &DFT
{files}    SORT_BASIS EXP
    &KPOINTS
      SCHEME {kpoints}
    &END KPOINTS
    &MGRID
{cutoff}    &END MGRID
    &QS
{qs}      EPS_DEFAULT 1.0E-16
    &END QS
    &SCF
      EPS_EIGVAL 1.0E-11
      CHOLESKY OFF
      EPS_SCF 1.0E-07
      MAX_SCF 400
{smear}      &MIXING
        METHOD BROYDEN_MIXING
        ALPHA 0.2
        BETA 0.5
        NBUFFER 32
        GMIX_P T
      &END MIXING
      &PRINT
        &RESTART OFF
        &END RESTART
      &END PRINT
    &END SCF
    &XC
      &XC_FUNCTIONAL PBE
      &END XC_FUNCTIONAL
      &WF_CORRELATION
        &RI_RS_RPA
{rpa_extra}          NUM_TIME_FREQ_POINTS 8
          REGULARIZATION_RI 1.0E-06
          &RI_RS
            TIKHONOV 1.0E-6
            &AUTO_RI
              RI_AO_RATIO 3
            &END AUTO_RI
            &GRID_OPTIMIZATION
              RS_AO_RATIO 10
            &END GRID_OPTIMIZATION
          &END RI_RS
        &END RI_RS_RPA
      &END WF_CORRELATION
    &END XC
  &END DFT
  &SUBSYS
    &CELL
{cell_txt}    &END CELL
    &COORD
{coord_txt}    &END COORD
{kinds}  &END SUBSYS
&END FORCE_EVAL
"""


def main():
    out = sys.argv[1]
    for name, method, structure, lattice, elements, metal in CRYSTALS:
        for run, (binary, eps) in RUNS.items():
            d = os.path.join(out, name, run)
            os.makedirs(d, exist_ok=True)
            with open(os.path.join(d, "run.inp"), "w") as f:
                f.write(input_text(name, method, structure, lattice, elements, metal, eps, run != "ref"))
            with open(os.path.join(d, "binary"), "w") as f:
                f.write(binary + "\n")


if __name__ == "__main__":
    main()
