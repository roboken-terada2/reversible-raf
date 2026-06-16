# Reversibility and the autocatalytic threshold — a mean-field 1/L scaling and its limits

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20702317.svg)](https://doi.org/10.5281/zenodo.20702317)

> **⚠️ Corrigendum (v2, 2026-06).** Earlier versions (a) did not cite the
> directly relevant prior work of **Mossel & Steel (2005)** and **Hordijk &
> Steel (2011)**, who already established that the catalysis required for RAF
> emergence grows only ~linearly with maximum length *n* (so the per-reaction
> requirement *decreases* with length), and (b) overstated the headline
> `c_c → 0`. That vanishing is a property of the **mean-field approximation
> only**: it was checked against Monte-Carlo at just `L = 7–9`, and mapping our
> parameter `c = p·N` to Hordijk–Steel's per-molecule `f = p·|R|`
> (`|R|/N ≈ n/2`, `f ≈ 1.097 + 0.0189 n`) instead implies a **small positive
> floor** `c_c → ≈ 0.04`, not 0. The mean field most plausibly over-counts
> cleavage-route multiplicity (treats the `≈ 2^{j+1}` routes as independent).
> **Robust, model-independent claims:** reversibility lowers the required
> catalysis vs. the irreversible case, and the requirement falls with length.
> The exact `c_c → 0` is mean-field-specific and unvalidated at large *L*.

Reproducibility code for the (mean-field, qualified) result:

> In a **mean-field** reversible (ligation + cleavage) autocatalytic-set model,
> the critical catalysis parameter follows `c_c(L) ≈ C/L`, with
> `C = -ln(1-θ)/θ` (= `2 ln 2 = ln 4 ≈ 1.386` for the standard availability
> threshold θ = 1/2); `c_c·L` is independent of monomer alphabet size *b*. The
> irreversible (ligation-only) mean field instead retains a finite floor
> (`γ_c = 1 − √3/2 ≈ 0.134`) — this reversible-vs-irreversible **contrast** is
> the central qualitative finding. The `L→∞` limit `c_c→0` holds *within the
> mean field only* (see Corrigendum).

**Partial reversibility (v1.1):** within the mean field, any nonzero reversible fraction
ρ>0 gives the *same* ρ-independent asymptote `c_c·L → 2 ln 2`; ρ sets only the
crossover length, and ρ=0 is a singular point (finite floor). (Same mean-field caveat
applies.) See `figures/fig6_partial.png`.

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
- **Principal limitation (v2):** `c_c → 0` is internal to the mean field and is
  **not** established for the full combinatorial RAF model. The mean field treats
  the `≈ 2^{j+1}` cleavage routes to a molecule as independent, over-counting
  availability and likely driving `c_c` artificially to 0. Hordijk–Steel's
  empirical linear `f(n)`, mapped via `c = p·N = f·(N/|R|) ≈ 2f/n`, instead implies
  a small positive floor (`c_c → ≈ 0.04`). Which is correct is **unresolved** and
  needs large-L combinatorial validation.
- Mean-field, b-ary polymer, sequence-non-specific idealized model.
- Model-independent claims: the requirement *decreases* with length and the
  reversible-vs-irreversible *gap*; **not** an exact vanishing.
- The exact mean-field coefficient depends on the threshold definition θ
  (`C = −ln(1−θ)/θ`).
- Direct large-L Monte-Carlo is exponentially costly; available MC reaches only
  L = 7–9, agreeing with the mean field to ≈1% but unable to distinguish
  `c_c → 0` from `c_c → small constant`.

## Prior work (added in v2)
- Mossel, E. & Steel, M. (2005). Random biochemical networks: the probability of
  self-sustaining autocatalysis. *J. Theor. Biol.* **233**, 327–336.
- Hordijk, W. & Steel, M. (2011). Required levels of catalysis for emergence of
  autocatalytic sets... *Int. J. Mol. Sci.* **12**, 3085–3101.
These established the slow (≈linear) growth of required catalysis with length; the
qualitative "longer reversible polymers need less catalysis" phenomenon is theirs.
This repo's incremental additions: the closed-form mean-field coefficient, the
reversible-vs-irreversible floor contrast, and b/θ-robustness — all mean-field.

## Citation
Terada, M. (2026). *Reversibility and the Autocatalytic Threshold: a Mean-Field
1/L Scaling Law and Its Limits* (v2, corrected). Zenodo.
https://doi.org/10.5281/zenodo.20702317 (see `paper/` and `CITATION.cff`).

## License
Code: MIT (`LICENSE`). See `NOTICE` regarding excluded proprietary tooling.
