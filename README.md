# Reversibility eliminates the autocatalytic threshold

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20702317.svg)](https://doi.org/10.5281/zenodo.20702317)

Reproducibility code for the result:

> **In reversible (ligation + cleavage) autocatalytic-set models, the critical
> catalysis level required for self-sustenance vanishes with polymer length:
> `c_c(L) → C/L → 0`, with `C = -ln(1-θ)/θ` (= `2 ln 2 = ln 4 ≈ 1.386` for the
> standard availability threshold θ = 1/2).** The result is universal across
> monomer alphabet size *b* and across the threshold-definition level *θ*. By
> contrast, the irreversible (ligation-only) model has a finite threshold floor
> (`γ_c = 1 − √3/2 ≈ 0.134`).

**Partial reversibility (v1.1):** any nonzero reversible fraction ρ>0 eliminates the
threshold with the *same* ρ-independent asymptote `c_c → 2 ln 2 / L`; ρ sets only the
crossover length, and ρ=0 is a singular point (finite floor). So even modest reversibility,
as in realistic prebiotic chemistry, suffices. See `figures/fig6_partial.png`.

Mechanism: at threshold the availability front sits at the longest molecules,
where cleavage parents (longer molecules) are unavailable, so support is
ligation-only over ≈ L routes; the marginal condition `1 − exp(−γL) = θ` gives
`γ_c·L = −ln(1−θ)`, and with `A/N = θ` this yields `c_c·L = −ln(1−θ)/θ`.

## What is (and is not) in this repository
This repository contains **only** the polymer autocatalytic-set model and the
analysis/verification code needed to reproduce the result. The candidate scaling
law was identified by standard symbolic curve-fitting over a library of asymptotic
forms (`scipy.optimize.curve_fit`), then **derived analytically** and verified by
independent methods. **No proprietary discovery tooling is required to reproduce
any result here** (see `NOTICE`).

## Files (`src/`)
| File | Purpose |
|------|---------|
| `raf_meanfield_cleavage.py` | Reversible (ligation+cleavage) mean-field model; `critical_c(L)` |
| `raf_meanfield.py` | Irreversible (ligation-only) mean-field model (finite floor) |
| `raf_extended.py` | Stochastic Monte-Carlo RAF model (`find_pcN`, cleavage=True/False) |
| `raf_reversible_law.py` | Identifies the scaling law `c_c ≈ A/L (+B/L²)` by candidate fitting |
| `raf_asymptotic_law.py` | Large-L coefficient; compares `lim(c_c·L)` to known constants |
| `raf_richardson.py` | Richardson extrapolation → `lim(c_c·L) = 2 ln 2` (0.014%) |
| `raf_derivation_check.py` | Numerically verifies the front-mechanism derivation |
| `raf_bary.py` | Universality across alphabet size b (b = 2,3,4,8) |
| `raf_theta.py` | Coefficient `= −ln(1−θ)/θ`; `1/L→0` for all θ |
| `raf_mc_confirm.py` | Monte-Carlo confirmation vs mean-field (≈1% at L=7–9) |
| `raf_figs.py` | Generates the figures into `../figures/` |
| `raf_partial.py` | Partial reversibility: c_c(L,ρ) over reversible-fraction ρ |
| `raf_partial_analyze.py` | Confirms ρ-independent asymptote 2 ln 2; ρ=0 singular |

(Code comments are in Japanese; this README documents each script in English.)

## Reproduce
```bash
pip install -r requirements.txt
cd src
python raf_reversible_law.py     # discovery of c_c ≈ A/L (+B/L^2)
python raf_richardson.py         # lim(c_c·L) = 2 ln 2
python raf_derivation_check.py   # front-mechanism verification
python raf_bary.py               # alphabet-size universality
python raf_theta.py              # threshold-level formula -ln(1-θ)/θ
python raf_mc_confirm.py         # Monte-Carlo confirmation
python raf_figs.py               # figures -> ../figures/
```
Requires Python 3.10+; results are deterministic (mean-field) or seeded (MC).

## Honest scope / limitations
- Mean-field, b-ary polymer, sequence-non-specific idealized model.
- `c_c → 0` is the idealized limit; the robust first-order claim is the **1/L
  scaling** and the **widening reversible-vs-irreversible gap with length**.
- The exact coefficient depends on the operational threshold definition θ
  (`C = −ln(1−θ)/θ`); the physics (`1/L → 0`, threshold elimination) is robust.
- Direct large-L Monte-Carlo is exponentially costly; MC and mean-field agree to
  ≈1% where they overlap (L = 7–9).

## Citation
Terada, M. (2026). *Reversibility Eliminates the Autocatalytic Threshold: the
critical catalysis of a reversible autocatalytic set vanishes with polymer length
(c_c → 2 ln 2 / L → 0).* Zenodo. https://doi.org/10.5281/zenodo.20702317
(see `paper/` and `CITATION.cff`).

## License
Code: MIT (`LICENSE`). See `NOTICE` regarding excluded proprietary tooling.
