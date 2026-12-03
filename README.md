# psscreen: photosensitizer screening (absorption + ISC)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24733529.svg)](https://doi.org/10.5281/zenodo.24733529)

A framework for ranking candidate photosensitizers for photodynamic therapy (PDT) on two criteria:
absorption in the therapeutic window and S1→Tn intersystem crossing (ISC). It starts from the
approach of arXiv:2512.15889 (Xanadu), fixes its weak points, and provides a classical backend
validated against experiment plus a PennyLane quantum backend that implements the paper's two
algorithms on small active spaces (simulator).

## Pipeline

```
SMILES ──RDKit/MMFF──► GFN2-xTB (tblite) ──► B3LYP/def2-SVP (PySCF, density fitting)
        │
        ├─ Singlets: TDDFT (RPA), own Davidson solver, full space         psscreen/tdwin.py
        ├─ Triplets: explicit TDA in an orbital window                    psscreen/tdwin.py
        ├─ ΔSCF/ROKS correction of S1 and T1 (the "cyanine problem")      psscreen/deltascf.py
        ├─ SOC: effective 1e operator calibrated on atomic spectra        psscreen/soc.py
        │        <S_m|H_SO|T_n,M> from TDA amplitudes, summed over M
        ├─ Rates: k_r (Einstein/Strickler-Berg), k_ISC golden rule with   psscreen/rates.py
        │        Marcus-Levich-Jortner Franck-Condon factors (S-T gap
        │        included), Φ_T, Φ_F
        └─ PDT score: window × brightness × Φ_T × (T1 > O2 1Δg)           psscreen/pipeline.py

Quantum backend (psscreen/quantum_pl.py, PennyLane):
  CAS(n,n) → 2n qubits (Jordan-Wigner)
  ├─ Threshold projection with QSVT (qml.QSVT + block encoding + PCPhase) → dipole weight in a window
  ├─ ISC proxy: |<T,M| e^{-iH_SOC t} |S1>|² with qml.TrotterProduct
  ├─ Z2 tapering (qml.taper) and FTQC resources (double factorization)
  └─ ActiveSpaceBackend (backends.py): exports FCIDUMP or accepts any external solver
```

## What it fixes relative to the paper

| Weakness of the paper | Here |
|---|---|
| No dynamic correlation (CASCI only) | Classical TDDFT + ΔSCF backend; optional CASCI/NEVPT2; the quantum result is compared against both |
| ISC proxy ≈ \|⟨T\|H_SOC\|S⟩\|², no gap or vibronic effects | k_ISC from the golden rule with Marcus-Levich-Jortner FCWD and all T_n, not only T1 |
| One-electron SOC without screening | Per-element constants calibrated to reproduce experimental atomic ζ_np (equivalent to a Koseki-type Z_eff; C 3.5, N 4.4, F 6.4 come out on their own) |
| No experimental validation | Validation against 4 molecules with published data (`validation/`) |

## Installation

### macOS (Apple Silicon), recommended: conda/mamba

```bash
# if you do not have conda: brew install miniforge
git clone git@github.com:pifparfait/psscreen.git && cd psscreen
conda env create -f environment.yml
conda activate psscreen
python tests/test_tdwin.py && python tests/test_soc.py   # quick check (~1 min)
```

Mac notes: PySCF uses OpenMP; set the thread count with `export OMP_NUM_THREADS=8` (performance
cores). If `pip install pyscf` fails on arm64, use the conda-forge build (above).

### pip only (Linux, or Mac with compilers)

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

## Usage

```bash
python screen.py candidates.csv --out runs/        # columns: name,smiles
python validation/run_validation.py               # classical (all 4 molecules, or pass names)
python validation/run_quantum.py BDP 4 6          # quantum: CAS(4,4) and CAS(6,6)
python validation/report.py                       # predicted vs experimental tables
python tests/test_tdwin.py && python tests/test_soc.py && python tests/test_quantum_pl.py && python tests/test_active_space.py
```

A real quantum backend (hardware or QPE) plugs in as `ActiveSpaceBackend(solver=f)` with
`f(h1, h2, ncas, nelecas, nroots, spin) -> energies`, or by replacing the functions in
`quantum_pl.py`, which already work on the qubit Hamiltonian.

## Running on a Linux server (e.g. a lab machine)

```bash
git clone git@github.com:pifparfait/psscreen.git && cd psscreen
bash scripts/setup_server.sh          # installs Miniforge if needed, creates the env, runs quick tests
bash scripts/run_validation_server.sh # classical + quantum + CASCI/NEVPT2 reference, in the background
```

Memory guide: the 60-atom aza-BODIPY run needs about 12 GB with `PSS_EWIN_SINGLETS=25` and
considerably more with the default full space (60 eV window). Set `OMP_NUM_THREADS` to the number
of cores you want to use.

## Validation set

| Molecule | Experiment | Reference |
|---|---|---|
| BODIPY core | λ 503 nm, Φ_F ≈ 1 | Schmitt et al., J. Fluoresc. 2009 |
| BDP (1,3,5,7-tetramethyl-8-phenyl) | λ 503 nm, Φ_F 0.45, no ISC (toluene) | Ly et al., PCCP 2021 |
| I2-BDP (2,6-diiodo) | λ 537 nm, k_ISC 3.5×10⁹ s⁻¹, Φ_T 0.84 (toluene) | Ly et al., PCCP 2021 |
| Tetraphenyl aza-BODIPY | λ ≈ 650-655 nm, Φ_F 0.34 | Killoran 2002; Gorman 2004; Loudet 2008 |

## Empirical parameters (state them when you use the framework)

- `k_ic` (S1→S0 internal conversion): 1.5e8 s⁻¹ by default (non-radiative rate measured for BDP).
- MLJ: λ_s = 0.10 eV, ħω = 0.17 eV, S = 0.8. A sensitivity analysis is included in `validation/report.py`.
- Vertical energies at the S0 geometry, gas phase (no PCM in the in-house TDDFT yet).

## Cost

A 43-atom molecule on 4 cores takes on the order of 10-45 min; 60 atoms about 1 h or more.

## Screening a candidate list on a server

```bash
bash scripts/run_screen_server.sh screening/candidates_round1.csv          # background, resumable
AUTO_PUSH=1 OMP_NUM_THREADS=32 bash scripts/run_screen_server.sh screening/candidates_round1.csv
```

Results (one JSON per molecule, `ranking.md`, geometries) go to `screening/runs/<csv name>/`. With
`AUTO_PUSH=1` they are pushed to the `results-tars` branch when the run finishes. `screening/candidates_round1.csv`
holds heavy-atom variants of the validated BDP scaffold (Cl/Br/I), a distyryl-I2 red-shifted dye, and
Br/I-substituted aza-BODIPYs. Rankings are predictions: the validation set has only four molecules.

## Reproducing the paper

The manuscript (`paper/main.tex`, SI `paper/si.tex`) names no scripts; this table maps each result to the code
that produces it.

| Result | Script |
|---|---|
| Pipeline rates and yields (Table 2, Table S7); rate error budget (Table 1) | `validation/run_validation.py`, `screen.py`; windowed TDA test `tests/test_tdwin.py` |
| Accuracy budget (Figure 2, Table S8) | `python paper/analysis/accuracy_budget.py --xc-dir validation/runs_xc` (without `--xc-dir` the functional-dependence table of Table S12 is left out), `paper/analysis/tolerance_curve.py` (`--plot` redraws Figure 2 from the stored JSON) |
| Multimode line shape and tolerances (Section S12) | `paper/analysis/fcwd_multimode.py`, `paper/analysis/fcwd_table.py`, `paper/analysis/tolerance_multimode.py`, `paper/references/run_s0_hessian.py`, `paper/references/run_vertical_gradients.py` |
| Adiabatic energies (Section S13) | `paper/references/run_adiabatic.py` |
| All-electron SOC benchmark (Table S6) | `paper/references/run_soc_benchmark.py` |
| Upper-triplet treatment, TDA window (Tables S10-S11) | `paper/analysis/tn_shift_check.py`, `paper/references/run_tda_full.py`, `paper/analysis/tda_full_check.py` |
| Functional and conformer dependence (Tables S12-S13) | `validation/run_xc_scan.py`, `validation/conformers.py`, `paper/analysis/xc_conformer_table.py` |
| Canonical-window and pi-space multireference (Table 3, Tables S2-S4, S17) | `paper/references/run_sa_nevpt2.py`, `paper/references/run_cas_sweep.py`, `paper/references/run_pi_cas.py` |
| QSVT filter and full CAS(4,4) call (Table S5) | `psscreen/isc_filtered.py`, `paper/quantum/run_filtered_isc.py`, `paper/quantum/full_circuit_cas44.py` |
| THC fit, one-norm and qubits | `paper/quantum/thc_error.py`, `paper/quantum/thc_regularized.py`, `paper/quantum/thc_pennylane_resources.py`, `paper/quantum/logical_qubits.py` |
| Decision costs (Table 5, Figure 3, Table S9) | `paper/quantum/decision_cost.py`, `paper/quantum/degree_direct.py`, `paper/quantum/ae_demo.py`, `paper/quantum/cas_consistent_p.py`, `paper/quantum/alpha_so.py` |
| Larger active spaces (Table 4) | `paper/quantum/active_space_scaling.py` |
| QSVT asymmetric-spectrum test, MLAE coverage (Sections S4-S5) | `paper/quantum/parity_test.py`, `paper/quantum/mlae_coverage.py` |
| Self-consistent CASCI rates and costs (Section S4) | `paper/quantum/cas_consistent_p.py` |
| Trial-state overlap gamma^2 (Section S4) | `paper/quantum/gamma_overlap.py` |
| D2 statistical validation (Section S4) | `paper/quantum/d2_validation.py`; other thresholds: `P_TH=1e-7 RATIOS=0.1,0.5,2,10 python paper/quantum/d2_validation.py` (and `P_TH=1e-9`) |
| THC rank and the ISC rate of aza-BDP-Br2 (Section S13) | `paper/quantum/thc_observable.py` |
| THC rank convergence for aza-BDP-Br2 (Table S18, Section S13) | `python paper/quantum/thc_regularized.py azaBDP_Br2 --ranks 33 44 55 --starts 2 --rhos 0 --tag _convergence`; `... --ranks 44 --starts 2 --rhos 0 1e-7 1e-6 --tag _r44reg`; rate on the same fits: `... --ranks 44 --starts 2 --rhos 0 1e-7 --tag _r44reg_obs --observable`. The fits stop at the iteration limit, so a rerun gives a different fit. Where each reported rank-44 fit is stored: the selected penalized fit (0.006 eV, 10.2 Ha) in `azaBDP_Br2.thc_regularized_r44reg.json` (`rho = 1e-07`; metrics only, its factors were not saved); the repeat with rate ratio 1.10 (0.008 eV, 10.1 Ha) in `azaBDP_Br2.thc_observable.json` (rank 44; metrics only); the repeat with ratio 1.21 (0.019 eV, 10.1 Ha) in `azaBDP_Br2.thc_regularized_r44reg_obs.json` (`rho = 1e-07`), with its factors in `azaBDP_Br2.thc_factors_r44reg_obs.npz` |
| Workflow figure (Figure 1) | `paper/analysis/workflow_figure.py` |
| SI tables and structures | `paper/analysis/make_si_tables.py`, `paper/analysis/chart_structures.py` |

## License and citation

MIT License (see `LICENSE`). To cite the code, use `CITATION.cff` or the Zenodo archive of release v1.1.1, which accompanies the submitted manuscript:
[doi:10.5281/zenodo.24760118](https://doi.org/10.5281/zenodo.24760118). All versions: [doi:10.5281/zenodo.24733529](https://doi.org/10.5281/zenodo.24733529).
