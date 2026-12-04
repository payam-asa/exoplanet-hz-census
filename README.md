# Rocky Planets in the Habitable Zone — a dated census of the NASA Exoplanet Archive

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24442221.svg)](https://doi.org/10.5281/zenodo.24442221)

Code and data for two research notes in *Research Notes of the AAS*:

1. *Rocky Planets in the Habitable Zone: A Dated, Reproducible Census of the NASA
   Exoplanet Archive with Radius-Provenance Flags* (Asadinia et al., submitted) —
   notebook `Exoplanet_P1_P2.ipynb`, Parts A–C.
2. *How Often Does a Planet's Habitable-Zone Status Depend on the Paper?
   Solution-to-Solution Scatter in the NASA Exoplanet Archive* (Asadinia et al., in prep.) —
   notebook `Exoplanet_P2_PS_scatter_v2.ipynb`, Part E (see below).

It also holds the analysis for a full paper in preparation (Asadinia, in prep.) on whether
the quoted error bars of published solutions explain the scatter between papers —
notebook `Exoplanet_Q2_errorbars.ipynb`, Part F (see below).

For note 1, `Exoplanet_P1_P2.ipynb` downloads the NASA Exoplanet Archive Planetary Systems Composite
Parameters table (`pscomppars`), selects rocky planets in the habitable zone (HZ),
ranks them by the Earth Similarity Index (ESI), and flags whether each planet's
radius was **measured by transit** or **estimated** by the archive from a
mass–radius relation. All note 1 results come from the archive download of
**22 November 2026**.

## Contents

| File | Description |
|---|---|
| `Exoplanet_P1_P2.ipynb` | Analysis notebook (Parts A–C reproduce this release; Part D is a separate, unpublished project and its outputs have been cleared) |
| `pscomppars_2026-11-22.csv` | Archive snapshot used for all results (6,473 confirmed planets, 21 columns) |
| `P2_rocky_HZ_ranked_2026-11-22.csv` | The 32 rocky HZ planets, ranked by ESI, with radius-source and controversy flags |
| `P2_HZ_diagram_2026-11-22.png` | Figure 1 of note 1: insolation vs stellar temperature with HZ boundaries (300 dpi) |
| `Exoplanet_P2_PS_scatter_v2.ipynb` | Part E notebook (note 2): classifies every published solution separately |
| `ps_2026-11-23.csv` | Archive snapshot of the Planetary Systems (`ps`) table (40,428 solutions, 6,473 planets) |
| `pscomppars_reflinks_2026-11-24.csv` | Source references of a, L★ and T_eff in `pscomppars` (snapshot of 24 Nov 2026) |
| `P2E_ps_solutions_candidates_2026-11-23.csv` | Every published solution of the 43 candidate planets, with S, HZ class, radius and rocky flag |
| `P2E_ps_scatter_summary_2026-11-23.csv` | One row per candidate planet: number of solutions, label changes, S and R ranges |
| `P2E_ps_solutions_candidates_2026-11-23_allsoltypes.csv`, `P2E_ps_scatter_summary_2026-11-23_allsoltypes.csv` | Same, sensitivity run including Kepler/TESS pipeline and candidate solutions |
| `P2E_HZ_literature_scatter_2026-11-23.png` | Figure 1 of note 2 (300 dpi) |
| `Exoplanet_Q2_errorbars.ipynb` | Part F notebook (paper in preparation): error-bar adequacy, probabilistic HZ classification, homogeneous references |
| `Q2_F9_cell.py` … `Q2_F14_cell.py` | Source of notebook cells F9–F14 (loaded into the notebook with `%load`; kept for reference; F11 is `Q2_F11v_cell.py`) |
| `stellarhosts_2026-11-30.csv` | Archive snapshot of the Stellar Hosts (`stellarhosts`) table, all rows and columns (48,167 rows) |
| `ps_suppl_2026-11-23keys_2026-11-30.csv` | Columns missing from `ps_2026-11-23.csv` (limit flags; errors of R★, M★, M_p, e) for the same Published Confirmed rows |
| `gaiadr3_ap_hosts_2026-12-03.csv` | Gaia DR3 astrophysical parameters (GSP-Phot T_eff and R★, GSP-Spec T_eff, FLAME R★) of 4,739 hosts, from the Gaia ESA Archive web interface (`gaiadr3.astrophysical_parameters`), 3 Dec 2026 |
| `gaia_dr3_host_ids.csv` | Gaia DR3 `source_id` of the 4,756 Stellar Hosts hosts with a Gaia DR3 identifier (the host list uploaded to the Gaia archive for the F11 query) |
| `gaiadr3_plx_missing_2026-12-02.csv` | Gaia DR3 parallaxes of three candidate hosts without a distance in the archive (VizieR I/355/gaiadr3, CfA mirror) |
| `Q2F_*_2026-11-23_collapse.*`, `Q2F_*_SH_*_2026-11-30.csv` | Part F outputs F2–F8 (43 candidate planets) |
| `Q2F9_*`, `Q2F9b_*`, `Q2F9c_*`, `Q2F10_*`, `Q2F12_*`, `Q2F14_*` (`…_collapse_allpl`) | Part F outputs F9–F14 (all planets with ≥ 2 independent solutions; references). F11 writes its Gaia DR3 results as `Q2F10_*_GAIADR3_*` and `Q2F10_summary_allrefs_*` |
| `requirements.txt` | Python packages |
| `CITATION.cff` | Citation metadata |
| `LICENSE` | MIT licence (code) |

## Method

| Step | Definition |
|---|---|
| Insolation | S = L / a² (Earth units; `st_lum` is log₁₀ L/L☉, `pl_orbsmax` in AU) |
| Equilibrium temperature | T_eq = 278.6 K · S^¼ · (1 − A)^¼, with Bond albedo A = 0.3 |
| Habitable zone | Kopparapu et al. (2014): conservative = runaway → maximum greenhouse; optimistic = recent Venus → early Mars. Valid for 2600 ≤ T_eff ≤ 7200 K; planets outside that range are flagged (`teff_in_range = False`) |
| Rocky | R ≤ 1.6 R⊕ (Rogers 2015) |
| ESI | 1 − √(½[((R−1)/(R+1))² + ((S−1)/(S+1))²]) (radius + insolation form; Schulze-Makuch et al. 2011) |
| Radius source | `tran_flag = 1` → "measured (transit)"; otherwise "estimated (archive M-R)" (Chen & Kipping 2017 relation, applied by the archive) |

Sanity checks in the notebook: Earth gives S = 1, T_eq = 254.8 K and ESI = 1; the
Sun's HZ is 0.95–1.68 AU.

## Main results (archive download 22 Nov 2026)

- 6,473 planets → 5,873 with S and T_eff → 1,215 rocky → **32 rocky HZ planets**
  (20 conservative, 12 optimistic only).
- **14 of the 32 (44%) have estimated, not measured, radii**; 18 are transit-measured.
- Of 276 HZ planets with a radius, 32 are rocky and 137 are giants; 133 of those
  giants are radial-velocity detections (detection bias, not an occurrence rate).

## Part E — solution-to-solution scatter (note 2)

`Exoplanet_P2_PS_scatter_v2.ipynb` uses the Planetary Systems (`ps`) table, which keeps
one row per planet per published solution, instead of the composite table.

| Step | Definition |
|---|---|
| Solutions | Only `soltype = "Published Confirmed"` (20,788 of 40,428); `USE_ALL_SOLTYPES = True` gives the sensitivity run |
| Insolation | S = L / a²; if `st_lum` is blank, L = R★² (T_eff / 5772 K)⁴; if `pl_orbsmax` is blank, a from Kepler's third law; archive `pl_insol` as last resort (method stored in `S_src`) |
| HZ class | Kopparapu et al. (2014), evaluated at each solution's own T_eff, clipped to 2600–7200 K |
| Rocky | R ≤ 1.6 R⊕; without a radius but with M ≤ 3 M⊕, R = M^0.279 (Chen & Kipping 2017), flagged `estimated (C&K17)` |
| Candidates | The 32 rocky HZ planets of note 1 plus every planet that is rocky and in the HZ in at least one published solution (43) |
| Testable | At least two solutions with an HZ class |

Main results (`ps` download of 23 Nov 2026):

- **16 of the 30 testable planets** change HZ class or rocky flag between papers;
  median S_max / S_min = 1.39.
- Of the 32 planets of note 1, 19 are testable and **5 change label**
  (K2-72 e, Kepler-1229 b, Kepler-442 b, Kepler-296 e, K2-3 d).
- In `pscomppars`, **8 of the 32** combine a, L★ and T_eff from two or more sources.
- **Kepler-1512 b** is in the HZ only in the composite table (S = 1.08); no published
  solution places it there.
- Sensitivity run (all 40,428 solutions): 26 of 39 testable planets change label;
  median S_max / S_min = 1.56.

Part E loads the frozen snapshots `ps_2026-11-23.csv` and
`pscomppars_reflinks_2026-11-24.csv` when they are in the same folder, so running it
reproduces these numbers exactly. It also needs `P2_rocky_HZ_ranked_2026-11-22.csv`.

## Part F — are the error bars big enough? (paper in preparation)

`Exoplanet_Q2_errorbars.ipynb` asks whether the differences between published solutions
are consistent with their quoted uncertainties, and how certain each candidate's
rocky-HZ status is. It loads the frozen files only (no new download is needed to
reproduce the results). F11 and the three parallaxes of F12 read frozen files too; they download only if those files are missing.

| Cell | What it does |
|---|---|
| F0–F2 | Settings; frozen data; S and its asymmetric error per solution (same S as note 2) |
| F2b | Independent solutions: rows that borrow stellar parameters from another source (`st_refname` ≠ `pl_refname`) are counted once per planet and source (`MODE = "collapse"`, main) |
| F3, F3b, F3c, F4 | Pairwise z = Δx / σ for S, T_eff, R★, R_p; Birge ratios; robust scale (median \|z\| / 0.6745); same test on the Stellar Hosts table |
| F5, F5b | Monte Carlo P(HZ) and P(rocky HZ) per planet (quoted errors, mixture of papers, inflated errors; weighting and isotropic sin i sensitivity) |
| F6–F8 | Density test (Zeng et al. 2016 rock line), eccentricity, equilibrium temperature and greenhouse warming needed |
| F9 | Same error-bar test for every planet with ≥ 2 independent Published Confirmed solutions (duplicate (planet, paper) rows reduced to one) |
| F9b | Robustness: z in ln S; equal weight per planet/host |
| F9c | Mixture model: \|z\| ~ (1 − f) HalfNormal(s_core) + f HalfNormal(s_out), EM fit, bootstrap over planets/hosts |
| F10 | Each paper's own T_eff and R★ against TIC v8 (Stassun et al. 2019) and Gaia DR2 rows of the Stellar Hosts table |
| F11 | Same against Gaia DR3 astrophysical parameters (Gaia ESA Archive, 3 Dec 2026): GSP-Phot T_eff and R★; GSP-Spec T_eff with FLAME R★ |
| F12 | Homogeneous M-dwarf radii, R★ = 1.9515 − 0.3520 M_K + 0.01680 M_K² (Mann et al. 2015; 4.6 ≤ M_K ≤ 9.8), distance from the archive parallax; P(rocky HZ) recomputed with these radii |
| F14 | Paper − reference T_eff and R★ against reference T_eff for all four references (median per 250 K bin, 16–84% band); M dwarfs (< 3900 K) against hotter stars |

Seeds are fixed in each Monte Carlo or bootstrap cell (F5 20261130, F5b 20261201, F6 20261202,
F7 20261203, F8 20261204, F12 20261205, F9c 20261206). Outputs end in `_collapse` (43
candidates) or `_collapse_allpl` (all planets).

Main results so far (PS snapshot of 23 Nov 2026; Stellar Hosts of 30 Nov 2026):

- 30% of Published Confirmed rows with stellar values (5,828 of 19,390) take them from
  another source, mostly TIC v8.
- All planets (4,190 with ≥ 2 independent solutions): the core of the \|z\| distribution is
  narrower than the quoted errors imply (robust scale 0.65–0.85), but the tail is heavy:
  |z| < 3 for 96–98% of pairs instead of 99.7%, and ~1% of pairs differ by more than 5σ.
- Mixture model: pairs involving the 43 HZ candidates are more often outliers than other
  pairs (T_eff 0.17 vs 0.07; R★ 0.31 vs 0.20; R_p 0.29 vs 0.21; S no difference).
- With M sin i masses corrected, 8 of the 43 candidates have P(rocky HZ) ≥ 0.95
  (TRAPPIST-1 d/e/f/g, TOI-700 d, Kepler-62 f, Kepler-1649 c, LP 890-9 c).
- With one radius method for all M-dwarf hosts (F12), M-dwarf radii in papers before 2018 are
  7.6% smaller than Mann et al. (2015) and those from 2018 on 0.8% smaller; 6 single-star
  candidates change rocky-HZ label.
- Against Gaia DR3 (F11, F14): above 3900 K all four references agree (R★ within −1.9 to −2.6%);
  below 3900 K the Gaia radii (DR2, GSP-Phot, FLAME) are 11.6–13.2% larger than the papers', while TIC v8
  (which uses Mann et al. 2015 for cool dwarfs) differs by −0.9%. The ~13% offset of the HZ candidates'
  hosts is an M-dwarf effect.
- Archive consistency notes: `sy_dist` and 1000/`sy_plx` differ by > 5% for 105 of 4,625 hosts
  (e.g. GJ 273), so F12 uses the parallax.

These numbers are preliminary until the paper is published.

## Reproducing the results

Tested with Python 3.7.3 in a local Jupyter notebook.

```bash
git clone https://github.com/payam-asa/exoplanet-hz-census.git
cd exoplanet-hz-census
pip install -r requirements.txt
jupyter notebook Exoplanet_P1_P2.ipynb            # note 1
jupyter notebook Exoplanet_P2_PS_scatter_v2.ipynb  # note 2
jupyter notebook Exoplanet_Q2_errorbars.ipynb      # Part F (run top to bottom)
```

For note 1, Part A downloads a **new** copy of the archive, and the archive changes over time.
To reproduce the numbers above exactly, use the snapshot in this repository instead:
replace the `df_raw = tap_query(...)` line in Part A with

```python
df_raw = pd.read_csv("pscomppars_2026-11-22.csv")
```

then run Parts A–C. Output files are named with the run date.

## Data source and acknowledgement

This research has made use of the NASA Exoplanet Archive, which is operated by the
California Institute of Technology, under contract with the National Aeronautics
and Space Administration under the Exoplanet Exploration Program
(Planetary Systems: doi:[10.26133/NEA12](https://doi.org/10.26133/NEA12);
Planetary Systems Composite Parameters: doi:[10.26133/NEA13](https://doi.org/10.26133/NEA13);
Stellar Hosts: doi:[10.26133/NEA40](https://doi.org/10.26133/NEA40)).
Part F also uses Gaia DR3 data (Gaia Collaboration, Vallenari et al. 2023): astrophysical parameters
from the Gaia ESA Archive (Creevey et al. 2023; Andrae et al. 2023) and three parallaxes obtained
through VizieR (doi:[10.26093/cds/vizier.1355](https://doi.org/10.26093/cds/vizier.1355)).
This work has made use of data from the European Space Agency (ESA) mission Gaia
(https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium
(DPAC, https://www.cosmos.esa.int/web/gaia/dpac/consortium).

## How to cite

Please cite the research notes (once published) and this archive. The DOI
10.5281/zenodo.24442221 always points to the latest version; each version also has
its own DOI:

| Version | Content | DOI |
| --- | --- | --- |
| v1.2 (4 Dec 2026) | Part F completed: Gaia DR3 references (F11) and reference comparison (F14) | [10.5281/zenodo.24820210](https://doi.org/10.5281/zenodo.24820210) |
| v1.1 (Dec 2026) | Parts A–C, E and F | [10.5281/zenodo.24741660](https://doi.org/10.5281/zenodo.24741660) |
| v1.0 (22 Nov 2026) | Parts A–C (note 1) | [10.5281/zenodo.24442222](https://doi.org/10.5281/zenodo.24442222) |

> Asadinia, P. 2026, *Rocky planets in the habitable zone: code and data* (v1.2),
> Zenodo, doi:10.5281/zenodo.24442221

GitHub's "Cite this repository" button uses `CITATION.cff`.

## Licence

- **Code** (both notebooks): MIT — see `LICENSE`.
- **Derived data and figures** (`P2_*`, `P2E_*` and `Q2F*` files): [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- **Archive snapshots** (`pscomppars_2026-11-22.csv`, `ps_2026-11-23.csv`,
  `pscomppars_reflinks_2026-11-24.csv`, `stellarhosts_2026-11-30.csv`,
  `ps_suppl_2026-11-23keys_2026-11-30.csv`): NASA Exoplanet Archive data,
  redistributed unchanged; please acknowledge the archive as above.
  `gaiadr3_plx_missing_2026-12-02.csv`, `gaiadr3_ap_hosts_2026-12-03.csv`: Gaia DR3 values (ESA/Gaia/DPAC), unchanged.

## Author

Payam Asadinia, 
ORCID [0009-0002-3953-6104](https://orcid.org/0009-0002-3953-6104).
Student contributors are credited in the research note.

## References

- Chen, J., & Kipping, D. 2017, ApJ, 834, 17
- Andrae, R., et al. 2023, A&A, 674, A27
- Creevey, O. L., et al. 2023, A&A, 674, A26
- Gaia Collaboration, Vallenari, A., et al. 2023, A&A, 674, A1
- Kopparapu, R. K., et al. 2014, ApJL, 787, L29
- Mann, A. W., Feiden, G. A., Gaidos, E., Boyajian, T., & von Braun, K. 2015, ApJ, 804, 64
- Rogers, L. A. 2015, ApJ, 801, 41
- Schulze-Makuch, D., et al. 2011, Astrobiology, 11, 1041
- Stassun, K. G., et al. 2019, AJ, 158, 138
- Zeng, L., Sasselov, D. D., & Jacobsen, S. B. 2016, ApJ, 819, 127
