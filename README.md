# sparse-ergm-degree-caps

This repository holds the code, exact certificates, formal (Lean) checks and simulation outputs for

> Mayank Kejriwal. *Transitivity in sparse exponential random graph models with degree caps.* Under review.
>
> To request the manuscript, please contact the author.

It contains only code written for this project, together with the outputs that code produced. Third-party data are not included; see [Data](#data).

## In plain terms

In most social networks, two people who share a friend are much more likely to know each other than two people picked at random. Statisticians capture this "friends of friends become friends" pattern with *exponential random graph models* (ERGMs). These models are widely used in sociology, economics and public health, for example through the `ergm` package in R. One way to measure the pattern is to count the connections that are part of at least one triangle.

This project asks whether that model still works for large networks in which each person has only a modest number of connections. The findings:

- **Without a limit, the model breaks.** On large networks, almost all of the model's probability goes to a strange configuration in which one person is connected to nearly everyone (a "hub"). Standard simulation methods do not reveal this, because they stay stuck in realistic-looking networks.
- **A cap on connections fixes it.** If no one may have more than a set number of connections, the model behaves well. Real data often come with such a cap: surveys that ask people to name at most a few contacts, or platforms with friend limits. The cap may grow with the network: for n people, up to a constant times n^(2/3).
- **With the cap, the parameters can be estimated from a single network**, with standard errors that are valid in large networks.
- **Checked on data.** The results are tested by simulation and on 150 networks of family ties and money lending from 75 villages in Karnataka, India.

This repository lets anyone rerun those simulations, fits and checks.

## Contents

| Folder | What it holds |
|---|---|
| `checks/sim/` | The C Metropolis–Hastings sampler (`ergm_sim.c`) and its job lists, run scripts and raw outputs (`runs*/`). |
| `checks/clt/` | Limit free energy, Fisher information and bias computations (`predict.py` is used by most other scripts). |
| `checks/uniqueness/` | Exact integer certificates for condition (MI). |
| `checks/constant/` | Finite-n cap ranges, the hub threshold, and the exhaustive check of the exploration encoding (n ≤ 7). |
| `checks/consistency/`, `checks/hub/` | Free-energy scans and the hub lower bound. |
| `checks/review_memo9/` | Independent exact checks of the fixed-cap CLT argument. |
| `lean/` | Lean 4 / Mathlib proofs of selected lemmas. |
| `application/` | Village-network fits: sampler (`ergm_fit.c`), fitting, sensitivity and transport scripts, and their outputs (`fits.json`, etc.). |
| `paper/figures/` | Scripts that build Table 1, Figures 2–4 and the per-village table from the outputs above. |

Docstrings refer to numbered internal working memos (for example "memo 8"). Those memos are not part of this repository. The final statements and proofs are in the paper and its supplement.

## Where each result comes from

| Paper item | Script(s) | Output |
|---|---|---|
| Table 1, Figure 3 (coverage, QQ-plots) | `checks/sim/run_indep.sh` with `jobs_indep.txt`, then `paper/figures/make_table1_indep.py` and `make_qq_indep.py` | `checks/sim/runs_indep/`, `paper/figures/table1_indep*.{json,tex,npz}`, `fig_qq_indep.pdf` |
| Figure 2 (free energy) | `paper/figures/make_freeenergy_fig.py` | `fig_freeenergy.pdf` |
| Table 2, village fits | `application/run_all.py`, `application/analyse_fits.py` | `application/fits.json`, `fits_summary.txt` |
| Figure 4 (transport) | `application/transport.py`, `paper/figures/make_transport_fig.py` | `application/transport.json`, `fig3_transport.pdf` |
| Per-village table (supplement) | `paper/figures/make_village_table.py` | printed LaTeX rows |
| Theorem 4(ii) certificates | `checks/uniqueness/cert_int.py`, `coeff_cert.py` | `cert_int_out.txt` |
| Finite-n cap ranges (Theorem 2) | `checks/constant/cap_range_paper.py` | printed table |
| Encoding injectivity check | `checks/constant/enum_tc.py`, `inject.py` | `tc_n{5,6,7}.json`, `inject_n7.txt` |
| Hub threshold (Proposition 1) | `checks/constant/hub_threshold.py` | `hub_threshold_out.txt` |
| Lean checks (Theorem 1 bounds; cap-theorem core) | `lean/HubBound.lean`, `lean/CapBound.lean`, `lean/Lemma4Prime.lean` | — |

## Requirements

- **C compiler.** Build the samplers with:
  - `cc -O2 -o checks/sim/ergm_sim checks/sim/ergm_sim.c -lm`
  - `cc -O2 -o application/ergm_fit application/ergm_fit.c -lm`
- **Python.** Used with Python 3.9, NumPy 2.0, SciPy 1.13, Matplotlib 3.9 and h5py; see `requirements.txt`.
- **Lean.** The Lean files were checked with Lean `v4.36.0` and Mathlib at commit `fc4f59e577fe`, inside a standard Lake project that depends on Mathlib: `lake env lean lean/HubBound.lean`.

Run the scripts from their own folder, for example `cd paper/figures && python3 make_table1_indep.py`. Paths are resolved relative to the repository root.

## Data

The village networks are **not** redistributed here. They are part of the replication package of

> A. Banerjee, E. Breza, A. G. Chandrasekhar, E. Duflo, M. O. Jackson and C. Kinnan. *Replication package for: Changes in Social Network Structure in Response to Exposure to Formal Credit Markets.* Zenodo, version v2, 2022. doi:[10.5281/zenodo.7706650](https://doi.org/10.5281/zenodo.7706650) (CC BY 4.0).

To use them:
1. Download the package.
2. Set `WAVE2_MAT` to the path of `FINAL REPLICATION/Wave Matching/Wave_2.mat`, or copy that file to `data/Wave_2.mat`.

The fitted parameters in `application/fits.json` are derived from these data.

The hub sizes of large online networks quoted in the supplement are taken from the KONECT collection (Kunegis, 2013, doi:10.1145/2487788.2488173). No KONECT data are included.

## Licence

- **Code:** MIT licence (`LICENSE`).
- **Outputs:** the simulation outputs, certificates and derived fits are released under CC BY 4.0 (`LICENSE-outputs.md`).
