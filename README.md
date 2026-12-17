# RI-RS with k-points: which grid points are kept in the fit

At the default `EPS_FILTER` (1e-8), the current CP2K master gives a wrong RPA correlation energy E_c or exact-exchange energy E^EXX (more than 0.1 meV off, or an abort) in 7 of 30 crystals, all of them all-electron: Ar, AlP, LiCl, MgS, Si, Ne and NaCl (abort). With the pull request the energies are right in 30 of 30 crystals (all deviations ≤ 0.01 meV).

This repository contains all inputs, outputs and scripts of that test.

## What the pull request changes

The pull request changes the routine `solve_for_Z_lP_q` in `src/ri_rs/ri_rs_kp_compute_Z_lP.F`. This routine does the fit of RI-RS (resolution of the identity with real-space grid points r_l) with k-points. The fit is used by `RI_RS_RPA` (E_c and E^EXX), by periodic G₀W₀ with RI-RS, and by RI-RS Hartree-Fock and hybrid functionals.

The fit uses the matrix D_ll′(q), the Fourier transform of

D_ll′(R) = [ Σ_μ φ_μ(r_l) φ_μ(r_l′ + R) ]²,

scaled by s_l = √D_ll(q). Grid points with a small s_l are removed from the fit.

- **Current CP2K master:** grid points with s_l < √EPS_FILTER · max_l s_l are removed. With all-electron basis sets, a tight core function makes max_l s_l large, so valence grid points that the fit needs are removed (all-electron Ar: 85 of 180 grid points lie below 1e-4 · max_l s_l). The result then depends on `EPS_FILTER`.
- **Pull request:** when the coefficients d_lP are computed analytically (accurate to machine precision), grid points with s_l < √(machine epsilon) · max_l s_l are removed. When d_lP is computed by quadrature (its accuracy is `EPS_FILTER`), the cut of the current CP2K master stays.

The source change is in `fix.patch`.

## Test set

The 30 crystals were fixed before the runs:

- 18 all-electron (GAPW, pc-1 basis): Li, Be, Na, Mg, Al, Ne, Ar, C, Si, SiC, BN, AlP, LiH, LiF, LiCl, NaCl, MgO, MgS
- 12 with GTH-PBE pseudopotentials and the DZVP-MOLOPT-SR-GTH basis: Li, Al, Ar, C, Si, SiC, BN, AlP, GaAs, LiF, NaCl, MgO

Settings: PBE, primitive cells at the experimental lattice constants, 4x4x4 k mesh (hcp: `MACDONALD 4 4 4` with in-plane shift), metals with Fermi-Dirac smearing at 1000 K, `AUTO_RI` with `RI_AO_RATIO 3`, `RS_AO_RATIO 10`, 8 time/frequency points. CP2K source revision 2602bdb07.

## Runs

Five runs for each crystal:

| Run | Code | EPS_FILTER | RI-RS grid |
|---|---|---|---|
| `ref` | pull request | 1e-8 (default) | optimised, written to `<crystal>-RI_RS_RPA.restart` |
| `fix_e8` | pull request | 1e-8 (default) | read from the restart file of `ref` |
| `fix_e14` | pull request | 1e-14 | read from the restart file of `ref` |
| `master_e8` | current CP2K master | 1e-8 (default) | read from the restart file of `ref` |
| `master_e14` | current CP2K master | 1e-14 | read from the restart file of `ref` |

The last four runs of a crystal therefore use the same RI-RS grid and the same `AUTO_RI` basis; they differ only in the code and in `EPS_FILTER`.

The reference value is `master_e14`. The pull request at `EPS_FILTER 1e-14` (`fix_e14`) gives the same energies to 0.003 meV or better.

## Table of all test cases

Columns 2 and 3 are the reference values (`master_e14`). ΔE_c and ΔE^EXX are the deviations from the reference at the default `EPS_FILTER` 1e-8, for the current CP2K master (`master_e8`) and for the pull request (`fix_e8`).

| Crystal | E_c (Ha), EPS_FILTER 1e-14 | E^EXX (Ha), EPS_FILTER 1e-14 | current master: ΔE_c (meV) | current master: ΔE^EXX (meV) | pull request: ΔE_c (meV) | pull request: ΔE^EXX (meV) |
|---|---:|---:|---:|---:|---:|---:|
| AlP zb (all-electron) | -0.3266727642 | -40.8540052228 | -160.808 | -13.921 | 0.000 | 0.000 |
| Al fcc (all-electron) | -0.1688882141 | -18.1450218662 | 0.000 | 0.000 | 0.000 | 0.000 |
| Ar fcc (all-electron) | -0.2219295616 | -30.1478121638 | -424.905 | -1956.945 | 0.000 | 0.000 |
| BN zb (all-electron) | -0.3806564157 | -10.6276011410 | 0.000 | 0.000 | 0.000 | 0.000 |
| Be hcp (all-electron) | -0.1862949365 | -5.5940596974 | 0.000 | 0.000 | 0.000 | 0.000 |
| C diamond (all-electron) | -0.3962320137 | -10.4336900223 | 0.000 | 0.000 | 0.000 | 0.000 |
| LiCl rs (all-electron) | -0.2825160545 | -29.4266353131 | -159.600 | -171.662 | 0.001 | 0.000 |
| LiF rs (all-electron) | -0.3406386387 | -11.9551185280 | -0.001 | 0.000 | -0.001 | 0.000 |
| LiH rs (all-electron) | -0.1082483972 | -2.1660095874 | 0.000 | 0.000 | 0.000 | 0.000 |
| Li bcc (all-electron) | -0.0779679451 | -1.7870277257 | 0.000 | 0.000 | 0.000 | 0.000 |
| MgO rs (all-electron) | -0.3275357208 | -24.4342770265 | 0.000 | 0.000 | 0.000 | 0.000 |
| MgS rs (all-electron) | -0.2711330177 | -41.1682495660 | -160.274 | -177.612 | 0.000 | 0.000 |
| Mg hcp (all-electron) | -0.1462847215 | -32.0346082933 | 0.000 | 0.000 | 0.000 | 0.000 |
| NaCl rs (all-electron) | -0.2566861741 | -41.6251839119 | aborted¹ | aborted¹ | 0.000 | 0.000 |
| Na bcc (all-electron) | -0.0454024641 | -13.9698097771 | 0.000 | 0.000 | 0.000 | 0.000 |
| Ne fcc (all-electron) | -0.2400073590 | -12.0594496961 | 10.527 | 11.537 | 0.000 | 0.000 |
| SiC zb (all-electron) | -0.3712384970 | -25.6499396212 | 0.000 | 0.000 | 0.000 | 0.000 |
| Si diamond (all-electron) | -0.3390652035 | -40.7375961565 | -48.692 | -1.201 | 0.000 | 0.000 |
| AlP zb (GTH) | -0.2983305190 | -2.2283520403 | 0.000 | 0.000 | 0.000 | 0.000 |
| Al fcc (GTH) | -0.1413832360 | -0.6647415557 | 0.000 | 0.000 | 0.000 | 0.000 |
| Ar fcc (GTH) | -0.0700346445 | -3.4125935048 | 0.000 | 0.000 | 0.000 | 0.000 |
| BN zb (GTH) | -0.3721453273 | -3.3802832175 | 0.000 | 0.000 | 0.000 | 0.000 |
| C diamond (GTH) | -0.3871533673 | -3.1979075857 | 0.000 | 0.000 | 0.000 | 0.000 |
| GaAs zb (GTH) | -0.4311614749 | -9.0764562955 | 0.000 | 0.000 | 0.000 | 0.000 |
| LiF rs (GTH) | -0.2811341146 | -6.2560495968 | 0.009 | 0.000 | 0.009 | 0.000 |
| Li bcc (GTH) | -0.0437285135 | -1.7612551074 | 0.000 | 0.000 | 0.000 | 0.000 |
| MgO rs (GTH) | -0.3471460814 | -11.6272815868 | 0.000 | 0.000 | 0.000 | 0.000 |
| NaCl rs (GTH) | -0.2690857631 | -9.6174676992 | 0.000 | 0.000 | 0.000 | 0.000 |
| SiC zb (GTH) | -0.3430085095 | -2.7288019645 | 0.000 | 0.000 | 0.000 | 0.000 |
| Si diamond (GTH) | -0.3077253393 | -2.1162424270 | 0.000 | 0.000 | 0.000 | 0.000 |

¹ CP2K aborts with "Screened dielectric Cholesky factorization failed".

zb = zinc blende, rs = rock salt. The same table as plain text: `table_of_all_test_cases.txt`.

## Regtests

The reference values of four regtests change: HSE06 test 05 of `regtest-kp-hfx-ri-rs` and the G₀W₀ tests 12, 13 and 14 of `regtest-gw-realspace-kp`. Each test runs at the `EPS_FILTER` of its input. The last column is the same input run at `EPS_FILTER 1e-14`, where the current CP2K master and the pull request give the same result; the pull request agrees with it.

| Test | Quantity | current master | pull request | EPS_FILTER 1e-14 |
|---|---|---:|---:|---:|
| regtest-kp-hfx-ri-rs/05_RIRS_HSE06_HI_soc_forces_stress | energy (Ha) | -11.97926872 | -12.00467627 | -12.00467655 |
| | force x atom 1 | -0.0243254090 | -0.0125154312 | -0.0125149589 |
| | stress 1/3 Tr (bar) | 20551.62069 | 14944.82499 | 14943.72983 |
| regtest-gw-realspace-kp/12_RIRS_G0W0_PBE_2D_AUTO_RI_H2_odd_k | G₀W₀ gaps (eV) | 23.241/24.794 | 26.177/27.143 | 26.183/27.144 |
| regtest-gw-realspace-kp/13_RIRS_G0W0_PBE_2D_AUTO_RI_H2_GAPW | G₀W₀ gaps (eV) | 23.094/24.008 | 25.740/25.987 | 25.727/25.955 |
| regtest-gw-realspace-kp/14_RIRS_G0W0_PBE_2D_AUTO_RI_H2_GPW | G₀W₀ gaps (eV) | 23.102/24.016 | 25.742/25.990 | 25.729/25.958 |

Run time (s), current master / pull request: HSE06 05 4.02/4.05, G₀W₀ 12 4.01/3.86, G₀W₀ 13 3.74/3.59, G₀W₀ 14 3.98/3.93.

The same numbers as plain text: `regtests.txt`.

## Files

```
crystals/<crystal>/<run>/run.inp      CP2K input
crystals/<crystal>/<run>/run.out      CP2K output
crystals/<crystal>/<run>/binary       which binary was used: pull_request or current_master
crystals/<crystal>/ref/<crystal>-RI_RS_RPA.restart
                                      RI-RS grid read by the other four runs
scripts/make_inputs.py                writes all inputs
scripts/run_bench.sbatch              Slurm script (one node): runs the five runs of the crystals
                                      given as arguments; needs BENCH_DIR and LIBINT_LIB
scripts/collect_energies.sh           prints E_c, E^EXX and the total energy of every run
fix.patch                             source change of the pull request
table_of_all_test_cases.txt           table of all test cases as plain text
regtests.txt                          regtest values as plain text
```

`<crystal>` is e.g. `Ar_fcc_AE` (all-electron) or `Ar_fcc_GTH`; `<run>` is one of `ref`, `fix_e8`, `fix_e14`, `master_e8`, `master_e14`.
