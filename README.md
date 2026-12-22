# Which Field Did Green Bank Observe? Testing Discrepant Breakthrough Listen Coordinates with Galactic H I and Scan Timing

Mustafa Bulutoglulari · [ORCID](https://orcid.org/0009-0007-7950-8040) · Marsirius AI Labs · 22 December 2026

**[Preprint PDF, 15 pages](preprint.pdf)** · [Version 2.0.0](https://github.com/mbmarsirius/gbt-field-audit/releases/tag/v2.0.0) · Not peer reviewed

[Version 2 DOI](https://doi.org/10.5281/zenodo.25533033) · [Version 1 DOI](https://doi.org/10.5281/zenodo.25502130) · [Original analysis](https://github.com/mbmarsirius/gbt-field-audit/releases/tag/v1.0.0) · [Author and publications](https://mbmarsirius.github.io/mustafa-bulutoglulari/)

## What changed in version 2

The 21 cm test can distinguish both directions. Of 31 previously unexamined southern line intervals, 29 pass quality checks. All 29 favor the southern field and 26 meet the full rule. In a separate check, nine new comparison scans favor south. Seven pass the stricter rule. Across six sequences, the comparison groups have opposite median preferences even when the observing role and even scan parity agree.

The release also covers a short scan of HIP 11446, a comparison near HIP 116936 and a timing test of 102 transitions. Four catalog pairs exceed the available time under the stated assumptions. The strongest conflict fails the spectral checks at the endpoints. No antenna trajectory or source of a narrowband signal is inferred.

## Reproduce the additional results

See the [measurements and code](analysis-v2/) for the input definitions, units and limitations. Use a Python environment with the packages in [requirements.txt](analysis-v2/requirements.txt). Run in a writable copy with assertions enabled.

```sh
cd analysis-v2
python3 -B check.py
python3 -B figures.py
```

## Reproduce the original tests from the repository root

Use Python 3.9 or later from this directory. The scripts use only the standard library. The first command prints a JSON report. The second runs six tests, including threshold and sensitivity checks.

```sh
python3 -B analyze.py
python3 -B -m unittest -v
```

This release starts from derived measurements. It recomputes classifications, contrasts, packing residuals, counts, timing predictions and errors. The inputs already incorporate archive matching, stellar propagation, sky interpolation, spectrum processing, velocity corrections, Fourier bounds and horizontal coordinate transforms. Repeating those upstream operations requires the original sources and additional processing. The upstream observation arrays, survey pixels and hit files are available from the source archives.

## Original comparison in version 1

**H** denotes the numeric header field and **S** the propagated stellar position. A higher correlation indicates preference. A decisive outcome also requires separation between models, sufficient fit and stability. Excluded scans have blank scores and never enter the preference counts.

| Cohort | Selected | Usable | Higher H score | Decisive H | Decisive S |
|---|---:|---:|---:|---:|---:|
| Initial comparison scans | 6 | 6 | 6 | 6 | 0 |
| Packing signature | 26 | 24 | 0 | 0 | 5 |
| Earlier sign reversals | 3 | 3 | 3 | 2 | 0 |
| Additional sign cases, primary | 51 | 46 | 46 | 23 | 0 |
| Additional sign cases, wider cut | 3 | 3 | 3 | 3 | 0 |

The report also covers the other 24 initial scans and three epochs of HIP 116215. Repeated fields and sessions are correlated. The primary extension spans 14 sessions after exclusions. These comparisons cannot establish the exact boresight, commanded pointing, cause of a discrepancy or origin of any candidate signal.

## Finding a scan

Use the [Breakthrough Listen archive](https://breakthroughinitiatives.org/opendatasearch) and the December 2026 GBT product identifiers in the tables. The numeric HIP label and session directory provide additional search keys. In `data/spectra.csv`, `medium_id` identifies the .0002.h5 line product and `fine_id` identifies the .0000.h5 product from the same acquisition. For example, 70688 and 70687 refer to one observation of HIP 53759. The IDs are product identifiers, so do not infer one by arithmetic from the other.

To inspect the decision and signed score difference for this example, run

```sh
python3 -B - <<'PY'
import analyze
scan = next(r for r in analyze.load("spectra") if r["medium_id"] == "70688")
print(scan["session"], scan["hip"], analyze.classify(scan), analyze.contrast(scan))
PY
```

## Table definitions

- [census.csv](data/census.csv) groups 13,166 distinct archive scans by session, band, stellar declination sign and diagnostics. Weight each row by `scans`. The report also recalculates the southern minus northern offset fraction with each session omitted in turn, in percentage points. The selection uses GBT HDF5 queries at 1200–1800 and 1800–3500 MHz, minimum size parameter 12 GB, start MJD in [57388, 58484), numeric HIP labels and the .0000.h5 suffix. The offset threshold is a great-circle separation over 600 arcsec from the propagated star. `class30` uses a 30 arcsec declination tolerance for direct, packing (dms), sign reversal or ambiguous matches. `offset_in_pair` identifies which matched products exceed 600 arcsec from the star. `pair_separated` compares the products to each other.
- [products.csv](data/products.csv) contains 192 file pairs from six discrepancy-selected session and band combinations. `dec_change_arcsec` is hit-list minus native declination. For the negative cases, `tail_arcsec` is the magnitude remaining after removing integer degrees. All have at least one whole degree and nonzero sexagesimal seconds. In this domain the signed-degree packing model predicts a change of twice the tail minus 2440 arcsec. Positive controls predict zero change. The absolute residual maxima are below 0.914 and 0.939 milliarcseconds respectively. `sep_arcsec` is the angular separation. The last two columns give the hit-list minus native barycentric frequency correction in Hz per GHz and its change over 300 seconds.
- [spectra.csv](data/spectra.csv) includes all 116 tested scans. For the extension, `role` describes the ABACAD name pattern and `prior_day` marks an integer MJD represented in the earlier series. The extension selects L-band cases with stellar declination below −1 degree and positive recorded declination, excluding ten scans in the earlier series. The primary sign cut requires the absolute sum of the two declinations to be within 30 arcsec. The wider tier admits additional cases below 0.03 degrees. `kept_fraction`, `channels` and `spikes` describe retained integrations, common channels and rejected narrow columns. The primary score is the normalized correlation of baseline-subtracted spectra. `similarity` compares the templates. `lag` counts retained samples, `thirds` counts agreeing time segments, and `stable` requires the winner to persist under both processing variations. The last four fields come from a separate 1.5 and 8 km/s Gaussian filter pair. They give a fixed H score, independently shifted H and S maxima within ±55 km/s, and a Fourier magnitude upper bound for shifts of S. This bound applies only to the processed profile.
- [timing.csv](data/timing.csv) uses high-resolution product IDs for consecutive L-band scans. `excess_s` is the rounded start separation less 300 seconds. Absolute azimuth and elevation changes are in degrees. The mixed model replaces only flagged declinations with the positive recorded values. The code fits a median overhead on 1,429 northern reference transitions outside flagged sessions and evaluates 102 transitions touching flagged entries. It selects 74 where predictions differ by at least 30 seconds. Timing supports large angular changes but has poor directional specificity.

## Sources and credit

We acknowledge the Breakthrough Listen team and Green Bank Observatory, [Danny C. Price's hit-list release](https://doi.org/10.5281/zenodo.7600403), the [Hipparcos new reduction](https://doi.org/10.1051/0004-6361:20078357), and [HI4PI](https://doi.org/10.1051/0004-6361/201629178) via [CDS](https://alasky.cds.unistra.fr/HI4PI/C_HI4PI_HI/properties). The packing hypothesis follows prior public reports by [Tarvorix](https://github.com/Tarvorix/oddstar/pull/4) and [dvgyl](https://github.com/UCBerkeleySETI/breakthrough/issues/19). Slew rates follow the [GBT observing notes](https://greenbankobservatory.org/~fghigo/gbtdoc/vlbinfo.html).

The archived [Cold Case analysis](https://doi.org/10.5281/zenodo.25244080) and [Volynets audit](https://github.com/ivolunu-rgb/bl-declination-sign-audit/tree/d719a232cdaf47f9c5b44c4133ad097613c3e0ef) are important antecedents. The 64 L-band sign cases were all in that audit. We test which of the two sky regions the spectra favor. The file reduction-versions.txt documents the upstream environment and is unnecessary for running these scripts.

## Provenance and review

This preprint reports an archival analysis of public observations. OpenAI Codex and multiple AI agents were used for study design, literature review, code, data analysis, verification, plotting and manuscript drafting. The author reviewed the methods, analyses, code outputs and figures and takes scientific responsibility for this work. The linked software reproduces the reported core comparisons from derived tables. No journal peer review is claimed.

Please cite the named author, paper title, version, date and repository URL. Original observations and third-party products remain subject to their respective terms.
