# archaeo-dig-ev

A spatial multinomial expected-value model for prioritising archaeological excavation,
built entirely from public data, with an interactive map a practitioner can put in front
of a funding body.

The worked example covers **Kilmartin Glen and Mid-Argyll, Scotland** (24 km × 24 km).
Retarget it to any Scottish study area by editing `config.yml`.

**Web map:** open `docs/index.html` in a browser after running the pipeline (or serve
`docs/` with GitHub Pages). With live internet access the map uses OpenStreetMap tiles;
otherwise it falls back to an embedded hillshade basemap rendered from the same open data.

## Results for Kilmartin Glen (default configuration)

* **Validation** (4 km spatial blocks, 5 folds): any-site AUC 0.80; per-type AUC 0.74
  (post-medieval) to 0.87 (rock art). The top 10% of land ranked by expected value holds
  39% of held-out sites (Kvamme gain 0.74); the top 20% holds 61%. Predicted and recorded
  held-out counts agree closely except rock art (261 v 220).
* **Zoning:** zone A is 5.0% of the 45,121 ha of unrecorded, unprotected ground and holds a
  quarter of its expected research value.
* **Effort correction:** surveyed like accessible open ground, the study area would hold
  ≈460 more sites than Canmore records, mostly rock art and post-medieval settlement under
  forestry and on remote moorland. Forestry hides an estimated 73% of rock art.
* **Economics:** at the default values (£50k per newly found settlement site) and
  commercial evaluation costs, no candidate block repays on discovery value alone. The best,
  near Kilmartin (NM 8383 0077), expects 0.89 new sites worth £16k against a £28k
  evaluation and breaks even if a new settlement site is worth £85k or more. The map
  reports that break-even for every block, so a proposal can set it against the panel's own
  valuation.

## What the model does

The landscape is a lattice of 30 m cells *i*. Each cell holds exactly one of *K* mutually
exclusive states: no site (*k* = 0, the baseline) or one of five site types:

| k | Class | Canmore types (examples) |
|---|---|---|
| 1 | Settlement & domestic | duns, forts, hut circles, roundhouses, crannogs, burnt mounds |
| 2 | Funerary & ceremonial monument | cairns, chambered cairns, cists, standing stones, stone circles, henges |
| 3 | Prehistoric rock art | cup-and-ring and cup-marked rocks |
| 4 | Artefact findspot / lithic scatter | flint and stone tools, prehistoric pottery and metalwork |
| 5 | Post-medieval rural settlement | farmsteads, townships, shieling huts |

**Spatial multinomial logit** (mgcv, `family = multinom`, REML):

```
P_ik = exp(X_i b_k + u_ik) / (1 + sum_m exp(X_i b_m + u_im))
```

* `X_i`: elevation, slope, local prominence (300 m and 1 km TPI), aspect, Tobler walking
  time to fresh water, distance to the coast, a cumulative-viewshed visibility index, and
  topsoil organic carbon and pH. Elevation, slope, 300 m prominence, water, coast and
  visibility are penalised cubic-regression smooths; 1 km prominence, aspect and soils are linear.
* `u_ik`: a thin-plate spline `s(x, y)` per class, a low-rank Gaussian-process-like
  spatial random effect for clustering that terrain does not explain.
* **Survey effort:** distance from vehicle access and modern forestry enter every linear
  predictor (the observer-bias-covariate approach of Warton et al. 2013). For prediction
  they are fixed at "accessible open ground", so the surface estimates where sites *are*,
  not where archaeologists have looked.
* **Case-control fitting:** every labelled cell plus a random sample of unlabelled cells;
  the intercepts are prior-corrected by the log sampling fraction.
* **Uncertainty:** 300 draws from the Bayesian posterior covariance of all coefficients
  (`Vp`, conditional on the REML smoothing parameters; the EFS optimiser does not supply the
  smoothing-parameter correction), propagated into every derived quantity.

**Expected value and net expected value**

```
E[V_i]   = sum_k P_ik V_k
Net EV_i = E[V_i] - C_i
```

* `V_k` comes from an Analytic Hierarchy Process pairwise matrix in `config.yml`
  (principal eigenvector; Saaty consistency ratio reported), scaled so the top class equals
  a monetary anchor (default £50,000, a typical small research-excavation award).
* `C_i` is the cost of evaluating one cell: a base team-day, landowner consent, Tobler
  walk-in time from the nearest road or track, slope multipliers, and premiums for
  forestry clearance and peat overburden.
* `V_k` is the value of *discovering* a site, so a cell that already holds a recorded site
  carries none: its discovery is made. Recorded but unexcavated sites are listed inside
  each candidate area as anchors for a later research excavation, a different product at a
  different cost.

**Outputs**

* EV, net EV, per-type probability and confidence (P[value > cost]) surfaces.
* **Priority zones by EV capture:** zone A is the smallest area of open ground holding the
  first 25% of the landscape's expected value, then B, C and D.
* **Candidate dig areas:** 150 m blocks chosen greedily by net EV (≥300 m apart, ≥80%
  unprotected and not already investigated), each with full posterior draws so their
  value distribution can be re-evaluated in the browser under any value weights.
* **Budget planner:** a 0/1 knapsack over candidate blocks, with the portfolio's
  probability of repaying its cost; plus `outputs/test_pits_default_budget.csv`, a
  cell-level test-pit ranking by EV/cost under the default budget.
* Legal and practical masks: scheduled monuments (no excavation without Scheduled Monument
  Consent) and already-investigated locations (radiocarbon-dated sites, fieldwork events).

**Validation:** spatial block cross-validation (4 km blocks, 5 folds) reporting per-class
AUC, calibration of predicted against observed counts, type accuracy, and the Kvamme
gain / site-capture curve standard in archaeological predictive modelling.

## Data (all public, all openly licensed)

| Source | Used for | Licence |
|---|---|---|
| [Canmore](https://canmore.org.uk) points, Historic Environment Scotland | site labels | Open Government Licence v3 |
| Scottish Radiocarbon Index, HES | already-excavated mask | Open Government Licence v3 |
| Scheduled Monuments, HES | legal exclusion mask | Open Government Licence v3 |
| [Copernicus GLO-30 DEM](https://registry.opendata.aws/copernicus-dem/) | terrain, viewsheds, walking time, hillshade | Copernicus DEM licence (free) |
| [OpenStreetMap](https://www.openstreetmap.org/copyright) via Overpass | roads, tracks, streams, lochs, forestry, places | ODbL |
| [SoilGrids 2.0](https://soilgrids.org), ISRIC | topsoil organic carbon, pH | CC BY 4.0 |

Raw downloads are cached in `data/raw/` (not committed); everything is re-fetched by step 01.

## Run it

Requires R ≥ 4.3 with `sf`, `terra`, `mgcv`, `yaml`, `jsonlite`, `data.table`, `osmdata`,
`base64enc` (installed automatically if missing).

```sh
Rscript run_all.R        # fetch -> labels -> covariates -> fit -> CV -> predict -> web
Rscript run_all.R 4      # re-run from the model fit after editing config.yml
```

| Step | Script | What it does |
|---|---|---|
| 01 | `R/01_fetch.R` | downloads every input (cached) |
| 02 | `R/02_labels.R` | classifies Canmore records into the K classes; builds the investigated set |
| 03 | `R/03_covariates.R` | terrain, Tobler cost-distance, viewsheds, soils, effort; Web-Mercator-aligned 30 m model grid |
| 04 | `R/04_fit.R` | fits the spatial multinomial logit |
| 05 | `R/05_validate.R` | spatial block cross-validation (parallel) |
| 06 | `R/06_predict.R` | posterior simulation, EV, cost, zones, candidate blocks, test-pit ranking |
| 07 | `R/07_export_web.R` | writes `docs/data.js` and `docs/basemap.png`; copies `web/index.html` |

`R/model.R` holds the model, value-weight and cost definitions shared by steps 04–07.

## Limits to state in a proposal

* Value weights are elicited judgements; replace the defaults with your review panel's.
* "Already dug" is known only where radiocarbon dates or fieldwork events are published.
* The effort correction relies on two proxies (forestry, distance from tracks); where they
  also track genuine settlement choice, potential in remote ground is overstated.
* Points at 30 m: large monuments span several cells; records located only to 100 m add
  positional noise; records located to 1 km are excluded from training.
* Only site types present in Canmore for the study area can be predicted.

## Licence

Code: MIT. Data products inherit their sources' licences (see table above); attribution is
shown on the map.
