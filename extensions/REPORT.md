# Follow-up analyses

These analyses extend the main study (`report/report.pdf`). The code is in
`extensions/R/` and `extensions/sh/`, the outputs are in
`extensions/output/`, and [`README.md`](README.md) explains how to run
them. They read the processed data and tables of the main pipeline and do
not change them.

## Summary

- A separate optimum for flightless lineages is not preferred for any
  trait, and the estimated shifts are at most 0.33 SD (medians across
  trees; 1a, 1b, 4). The polar-asymmetry signal of the main analysis (a
  slower rate in flightless lineages, also seen as low terrestrial variance
  in 1c) does not survive an estimated tip variance (1d). When the tip
  variance may differ between groups (1e), flightless species have a much
  smaller one for polar asymmetry: they deviate less from their
  phylogenetic expectation, and their rate is not lower.
- The difference from volant relatives shows no trend with time since
  flight loss (2) and is not hidden by island endemism (3). With six
  lineages, a simple process model cannot clearly separate relaxed
  selection from an unchanged or shifted optimum (4).
- Measuring the 15 flightless rails that lack egg-shape data, with volant
  references, would give adequate power for pointedness and polar
  asymmetry but not for elongation. Only 5 of these rails have digitised
  museum eggs (5, 5b).
- The population genomic analyses (6, 8) do not test egg shape. They show
  that some species treated as single units in the egg analyses consist of
  strongly differentiated groups: the gentoo penguin (four groups), the
  rockhoppers (the eastern rockhopper, *E. filholi*, has no BirdTree tip of
  its own) and *Apteryx australis* (four regional groups). No penguin or
  kiwi egg in the egg data has a locality, so these groups cannot be linked
  to egg shape; museum egg records with localities exist for some of the
  penguin groups (7).

## Relation to the main analysis

- The Montgomerie data contain 5 terrestrial and 2 diving flightless
  origins. Paired comparisons use 6 of them (4 terrestrial, 2 diving);
  *Atlantisia rogersi* has no usable sister pair.
- OU models were already part of the main analysis (`R/16_ou_models.R`:
  BM1, OU1 and OUM on the MCC tree with fixed regime painting). Analysis 1
  extends that work with two further OU variants (OUMV, OUMA), a two-rate
  BM (BMS), stochastic maps of flight status, the 100 posterior trees and
  a bootstrap.
- In the main analysis (`equivalence_tests.csv`), model M1 excludes shifts
  above 0.61, 0.72 and 0.75 SD for the three Montgomerie traits.

## What was run

| Analysis | Script | Scope |
|---|---|---|
| 1a/1b OUwie models + bootstrap | `E1_ou_models.R` | 100 trees; 100 bootstrap replicates on tree 1 |
| 1c variance and extremes against a volant-only null | `E1b_variance_null.R` | MCC tree, 2,000 simulations |
| 1d OUwie models of 1a with tip error | `E7_tip_error.R` | 100 trees |
| 1e BM models with group-specific tip variance, plus bootstrap | `E8_group_tip_variance.R` | 100 trees; 100 bootstrap replicates on tree 1 |
| 2 difference vs time since flight loss | `E2_time_since_loss.R` | 100 trees for the time brackets |
| 3 insularity | `E3_insularity.R` | MCC tree + 100 trees |
| 4 process model | `E4_process_model.R` | 6 lineages, 4 scenarios |
| 5 rails: data gap and power (follow-up planning) | `E5_rail_gap_power.R` | 1,000 replicates per scenario |
| 5b rails: museum egg holdings in GBIF | `E6_rail_egg_holdings.R` | GBIF queried 2026-12-15 |
| 6 population structure in penguin RAD-seq data (PCA, FST, ADMIXTURE) | `E9_popgen.R` | 6 data sets, gentoo with both the total and the neutral SNP set; 999 permutations; 10 ADMIXTURE runs per K |
| 7 penguin egg localities in GBIF (could egg data be linked to the genomic groups?) | `E10_penguin_egg_localities.R` | GBIF queried 2026-12-16 |
| 8 population structure in kiwi from raw GBS reads (read processing, SNP calling, PCA, FST, ADMIXTURE, isolation by distance) | `sh/E11a`–`E11c`, `E11_kiwi_popgen.R` | 83 birds; 999 permutations; 10 ADMIXTURE runs per K |

## Results

### 1. Shifted or constrained?

**1a: OUwie models across 100 posterior trees** (`E1_ou_summary.csv`).

All 3,000 fits converged with a positive-definite Hessian. The brackets below
are 2.5–97.5 % ranges across trees (tree and map uncertainty), not sampling
confidence intervals; sampling uncertainty is what 1b addresses. The θ
difference is flightless minus volant, in SD units. The σ² ratio is
flightless / volant.

| Trait | Preferred model (median AICc weight; share of trees where best) | Runner-up | OUM θ difference | OUMV σ² ratio |
|---|---|---|---|---|
| Elongation | OU1 (0.47; 75 %) | OUMV (0.24; 25 %) | +0.13 (−0.12 to 0.49) | 1.52 (1.13 to 3.30) |
| Pointedness | OU1 (0.49; 66 %) | OUM (0.22; 0 %), OUMV (0.19; 34 %) | −0.30 (−0.49 to −0.04) | 1.40 (0.88 to 4.71) |
| Polar asymmetry | OUMV (0.45; 67 %) | OU1 (0.33; 33 %) | −0.22 (−0.42 to −0.05) | 0.52 (0.37 to 0.68) |
| Stoddard asymmetry | OU1 (0.44; 93 %) | OUM (0.23; 0 %) | −0.33 (−0.47 to −0.16) | 0.60 (0.39 to 0.75) |
| Stoddard ellipticity | OU1 (0.54; 98 %) | OUM (0.26; 0 %) | +0.22 (0.14 to 0.38) | 0.98 (0.82 to 1.10) |

- Both BM models are far worse than any OU model (ΔAICc 114–538).
- No model with a separate optimum alone (OUM) was best on any tree. Median
  optimum differences are within ±0.33 SD. Even the tree-to-tree extremes for
  the Montgomerie traits (up to 0.49 SD) stay below the main analysis's
  equivalence bounds (0.61–0.75 SD).
- A 4-tree pilot preferred OUMV for all three Montgomerie traits. Across
  100 trees that holds only for polar asymmetry; elongation and
  pointedness prefer OU1.
- In the OUMV fits, the flightless rate is lower for the two asymmetry
  traits (σ² ratio 0.52 and 0.60, both ranges below 1). This matches the main
  multi-rate BM results (`R/09`, `R/15`) and analysis 1c. For elongation the
  ratio is above 1 (1.13 to 3.30), but OUMV is not the preferred model for
  elongation, so this is not supported by model selection.
- These fits have no tip error. With it, the lower asymmetry rates
  disappear (1d).

**1b: can the models be told apart?** (`E1_ou_bootstrap_summary.csv`; tree 1,
100 replicates per generator.)

- Data simulated under OU1 (no flight effect): OU1 was chosen in 65–75 %
  of replicates. A model with a flight effect (OUM, OUMV or OUMA) was
  wrongly chosen in 25–35 %. Choosing OUMV specifically happened in 3–10 %.
  So a single tree preferring a flight-effect model is weak evidence; a
  preference that holds on most trees, as for polar asymmetry (OUMV on
  67 % of trees), is less likely to be a false positive, though the two
  shares are not directly comparable (trees versus replicates).
- Polar asymmetry simulated under its fitted OUMV (θ difference −0.27,
  σ² ratio 0.46): OUMV was recovered in 47 % of replicates, OUMA in 26 %,
  OU1 in 23 %. The re-estimated σ² ratio fell between 0.32 and 0.93 (95 %
  range), so a rate reduction of this size is detectable and the estimate
  stays below 1. The re-estimated θ difference ranged from −0.73 to +0.03,
  so an optimum shift of this size cannot be distinguished from none.
- For the other four traits the model with the highest median AICc
  weight was OU1 itself, so the second generator repeats the OU1 check
  (OU1 recovered in 68–79 %).

In short: without tip error, the OU comparison supports a lower
evolutionary rate of polar asymmetry in flightless lineages, and finds no
identifiable shift in any optimum. It cannot tell the elongation and
pointedness models apart beyond "no flight effect is needed". With tip
error (1d), the rate difference is gone. The bootstrap in 1b was run
without tip error, so it says nothing about the 1d models.

**1c: variance and extremes against a volant-only null.**

Method: a BM or OU model (OU was chosen by AIC in every case) was fitted
to volant species only, and data were simulated under it on the full MCC
tree 2,000 times. For flightless species, two quantities were compared
with this null: their variance relative to volant species, and the share
of them falling outside the central 90% of volant species.

Results (`E1b_variance_null.csv`):
- The variance of polar asymmetry among the 12 terrestrial flightless
  species was 0.14 of the volant variance. The null median was 0.84 (90%
  range 0.35–1.82), and only 0.05% of simulated data sets were as low.
  This is the one result of 30 that survives a Bonferroni correction
  (0.05/30 = 0.0017).
- The next lowest is Stoddard asymmetry in terrestrial species: 0.31, with
  6% of the null as low or lower.
- Every other variance ratio and every extreme-value share lay inside the
  null's 90% range.

Across ratites, kakapo, kagu and the rails, flightless
birds' eggs vary less in polar asymmetry than the phylogeny alone predicts.
There is no comparable sign for elongation or pointedness, and no sign that
flightless birds avoid extreme shapes. This is the same signal as the slow
polar-asymmetry rate in the main analysis, seen in a different statistic. It
is not independent confirmation.

**1c caveats.**
- The 12 terrestrial species come from 5 origins, 8 of them ratites. The
  low variance is largely the ratites being similar to each other.
- For Stoddard ellipticity, the volant OU fit sits at the upper bound of α
  (50), meaning essentially no phylogenetic signal. Its null is therefore
  close to independent tips.

**1d: the 1a models with tip error.** (`E7_tip_error.R`;
tables `E7_tip_error_summary.csv`, `E7_tip_error_vs_E1.csv`,
`E7_tip_error_fits.csv`; figure `E7_tip_error_rates.png`.)

Method:
- The six models of 1a, on the same 100 trees and the same stochastic
  maps, with one extra parameter: a tip variance shared by all species
  (OUwie `tip.fog = "estimate"`, added to each species' variance).
- No within-species SDs are available, so the tip variance is estimated.
  It absorbs measurement error, variation within species, and any other
  variance the tree does not explain.
- 3,000 fits, none failed, all Hessians positive definite (66 min on
  14 cores).

Results:
- The tip variance is large, and the fit is much better. It is 0.15–0.19
  of the trait variance (BM1 fits, medians across trees; traits are
  standardised). Adding it lowers the best model's AICc by 195–990 (median
  across trees) for every trait.
- The OU models collapse to Brownian motion. α goes to its lower bound:
  OU1 has the same log-likelihood as BM1 (median difference below 0.0001,
  largest 0.62). The volant half-life is longer than the tree in 1,999 of
  2,000 OU fits. Optima are therefore not identifiable, and the θ
  differences of 1a cannot be re-estimated.
- No rate difference is supported, and none is lower in flightless
  lineages.

| Trait | Best model with tip error (share of trees) | BMS − BM1 ΔAICc, median (95 % range) | BMS σ² ratio with tip error | BMS σ² ratio without (E1 fits) |
|---|---|---|---|---|
| Elongation | BMS (81 %) | −0.86 (−3.80 to 0.83) | 2.01 (1.62 to 2.68) | 1.62 (1.01 to 5.51) |
| Pointedness | BM1 (89 %) | +0.80 (−0.33 to 1.69) | 1.59 (1.27 to 1.92) | 1.63 (0.84 to 6.43) |
| Polar asymmetry | BM1 (100 %) | +1.86 (1.50 to 2.01) | 1.22 (1.01 to 1.44) | 0.47 (0.28 to 0.70) |
| Stoddard asymmetry | BM1 (100 %) | +1.97 (1.74 to 2.01) | 1.10 (0.88 to 1.34) | 0.34 (0.04 to 0.57) |
| Stoddard ellipticity | BM1 (98 %) | +1.43 (0.11 to 1.94) | 1.46 (1.14 to 1.97) | 0.36 (0.10 to 0.58) |

- A ΔAICc near +2 means the second rate adds almost no likelihood (one
  extra parameter costs about 2). For polar asymmetry and both Stoddard
  traits, a flightless-specific rate is not supported on any tree, and its
  estimate is now slightly above 1, not below.
- OUMV gives nearly the same σ² ratios as BMS with tip error (1.09–2.02).
- Elongation is the only trait where BMS is preferred (81 % of trees,
  ratio about 2), but it is better than BM1 by more than 2 AICc units on
  only 25 % of trees. This is weak. The main analysis (`R/15`) also found
  the faster elongation rate within its λ null.
- Optimiser check: in 40 of 2,500 nested model pairs, the larger model
  fitted worse than its sub-model by more than 0.5 log-likelihood units.
  All 40 involve OUMV or OUMA against OUM; the worst is 26.1 (Stoddard
  asymmetry, tree 32, OUMV). Giving each larger model at least its
  sub-model's likelihood changes the best model on none of the 500
  trait × tree combinations.

**How this relates to the main analysis.** `R/15` already asked whether
tip variance could produce the low polar-asymmetry ratio: it simulated
under a single-rate Pagel's λ model (BM plus tip variance) and refitted
the two-rate BM. The observed ratio (0.30, MCC tree) was lower than in
any of the 100 simulated data sets. 1d asks a different question: what
the ratio is when the fitted model itself includes a tip variance. Both
results can hold at once; why they do is not resolved here. Two points are
relevant but untested:
- Both `R/15` and 1d assume one tip variance for all species. If flightless
  and volant species differ in the variance that is not structured by the
  tree, neither analysis would detect it as such. Analysis 1e tests this.
- The 1b bootstrap (identifiability) and the 1c null (variance against a
  volant-only model) were both run without tip variance.

**1d caveats.**
- The tip variance is one number for all species. Real measurement error
  differs between species. Neither processed dataset has within-species
  SDs (the Stoddard data give only the number of eggs per species).
- Tree-to-tree ranges are not sampling intervals. No parametric bootstrap
  was run for the tip-error models.

**1e: does the tip variance differ between groups?**
(`E8_group_tip_variance.R`; tables `E8_group_tipvar_summary.csv`,
`E8_group_tipvar_bootstrap_summary.csv`, `E8_group_tipvar_check_vs_E7.csv`,
`E8_eggs_per_species.csv`.)

Method:
- Because the OU models reduced to Brownian motion in 1d, only BM models
  were fitted. Six models cross two rate options with three tip-variance
  options:

  | Model | Rate (σ²) | Tip variance (τ²) |
  |---|---|---|
  | S1 | one | one |
  | S2 | flightless / volant | one |
  | T1 | one | flightless / volant |
  | T2 | flightless / volant | flightless / volant |
  | L1 | one | volant / terrestrial / diving |
  | L2 | flightless / volant | volant / terrestrial / diving |

- Same 100 trees, stochastic maps and standardised traits as 1a and 1d.
  The likelihood was written for this analysis (phylolm's three-point
  algorithm). S1 and S2 are the BM1 and BMS models of 1d; they reproduce the
  OUwie log-likelihoods to within 0.006 on all 1,000 shared fits.
- Larger models start from the optima of the models they contain. None of
  the 3,500 nested pairs has the larger model fitting worse.
- Bootstrap on tree 1 (100 replicates), as in 1b: data simulated under the
  fitted S1 (no group difference), and under the model with the highest
  median weight where that is not S1.
- The flightless groups are small: 29 species in the Montgomerie data
  (12 terrestrial, 17 diving; 24 are penguins or ratites) and 17 in the
  Stoddard data.

Results for polar asymmetry:

| Model | Median AICc weight | Share of trees best | Flightless (or terrestrial) / volant τ² | Flightless / volant σ² |
|---|---|---|---|---|
| S1 | 0.04 | 0 % | – | – |
| S2 | 0.02 | 0 % | – | 1.22 (1.01 to 1.44) |
| T1 | 0.20 | 11 % | 0.21 (0.11 to 0.35) | – |
| T2 | 0.36 | 85 % | 0.080 (0.012 to 0.150) | 1.94 (1.48 to 2.51) |
| L1 | 0.19 | 4 % | terrestrial 0.039 (≈0 to 0.082); diving 0.42 | – |
| L2 | 0.17 | 0 % | terrestrial 0.008 (≈0 to 0.083); diving 0.16 | 1.77 (1.40 to 2.24) |

Brackets are 2.5–97.5 % ranges across trees.

- A model with a separate flightless tip variance is best on every tree.
  The shared-variance models S1 and S2 are worse by 4.1 and 6.0 AICc units
  (medians).
- In every model that allows it, the flightless tip variance is much
  smaller than the volant one: 0.08–0.21 of it in T1 and T2 (medians),
  and smallest for terrestrial species in L1 and L2. Flightless species lie
  much closer to their phylogenetic expectation than volant species do.
- The rate is not lower. In T2 it is about twice the volant rate, but
  the bootstrap (below) shows that this ratio is poorly determined.
- Terrestrial vs diving: the point estimates put the smallest tip
  variance in terrestrial species (about 0.04 of volant, against 0.42 for
  diving). The models that separate them (L1, L2) are not better than T1
  and T2, so the data cannot tell the two groups apart.

For the other four traits, S1 or S2 is best on every tree (elongation S2
on 81 %, pointedness S1 on 89 %, the two Stoddard traits S1 on 98–100 %).
A model with a group-specific tip variance is never best.

**Bootstrap (tree 1):**
- Under S1 (no group difference): S1 was chosen in 55–76 % of
  replicates. A model with a group-specific tip variance (T1, T2, L1 or L2)
  was wrongly chosen in 15–31 %, T2 specifically in 2–5 %.
- Polar asymmetry under its fitted T2 (σ² ratio 2.43, τ² ratio 0.094): a
  tip-variance difference was found in 94 % of replicates (T2 57 %, T1
  26 %, L1 7 %, L2 4 %). The re-estimated τ² ratio stayed between about 0
  and 0.46 (95 % range), and the re-estimated σ² ratio ranged from 0.68 to
  4.60. So a smaller tip variance of this size is detectable, but the
  rate ratio is not determined.

**Is it measurement precision?** A smaller tip variance could simply mean
more eggs per species (`E8_eggs_per_species.csv`; Montgomerie counts from
the egg-level file):

| Group | Montgomerie: eggs per species, median (IQR) | Stoddard: eggs per species, median (IQR) |
|---|---|---|
| Volant | 3 (2–5) | 8 (3–27.5) |
| Terrestrial flightless | 3.5 (2.75–4) | 2.5 (1.75–3) |
| Diving flightless | 10 (7–10) | 3 (1–5) |

- Terrestrial flightless species are measured from about as many eggs as
  volant species. So their small tip variance is not explained by larger
  samples.
- Diving flightless species (16 of 17 are penguins) have about three
  times as many eggs per species in the Montgomerie data, which could
  explain part of their smaller value.
- The number of eggs is not the whole story either: Montgomerie mixes
  photographed and real eggs, and variation between eggs of a species was
  not analysed.

**What 1e means.** The polar-asymmetry signal of the main analysis
(`R/09`, `R/15`), of 1a and of 1c is consistent with one pattern: flightless
species, mostly penguins and ratites, deviate less from their phylogenetic
expectation in polar asymmetry than volant species do. A two-rate BM
without tip variance reads this as a slower rate; once a group-specific tip
variance is allowed, the rate is not lower.

This pattern is not explained by sample size for the terrestrial species.
What causes it is not tested here; possibilities include closely related
flightless species having changed little since they split, stronger
constraint on polar asymmetry near the tips of these clades, and
systematic differences in how these eggs were measured. It rests on 29
species, 24 of them in two clades.

**1e caveats.**
- BM only; OU is not supported once tip variance is included (1d).
- One stochastic map per tree, irreversible model (see Limitations and further work).
- The tip-variance groups follow the species' current flight status. A
  flightless species' tip variance and the flightless rate are hard to
  separate with so few species; the bootstrap σ² range shows this.

### 2. Does the difference scale with time since flight loss?

Figure: `output/figures/E2_time_since_loss.png`. Tables:
`E2_time_brackets.csv`, `E2_lineage_differences.csv`.

Time brackets (crown to stem age, Myr; posterior medians over 100 trees):

| Lineage | Bracket (Myr) |
|---|---|
| Penguins | 25.9–63.1 |
| Ratites | 54.6–78.1 |
| Kakapo | 0–56.4 |
| Kagu | 0–35.8 |
| Tasmanian nativehen | 0–5.5 (literature) |
| Galápagos cormorant | 0–2.4 (literature) |

For single-species lineages, the lower bound is 0. The brackets are
therefore wide.

- The differences show no consistent change with time
  in any trait.
- Three of the 18 lineage-by-trait differences lie just outside the
  central 90% of age-matched differences between volant sister clades:
  - penguin elongation: −1.37 SD (within-lineage bootstrap 95% CI
    −1.83 to −0.93), against a null 90% bound of ±1.24;
  - ratite elongation: +1.30 SD (95% CI 0.19 to 2.26), against ±1.25;
  - Tasmanian nativehen pointedness: −0.93 SD (one species on each side,
    so no bootstrap), against ±0.87.

  Only the nativehen difference is in the direction predicted by
  reversion. The oldest terrestrial lineage, the ratites, is *more*
  elongated than its flying relatives, not less.
- With 6 points and brackets this wide, this is a
  description, not a test.

### 3. Is "flightless" confounded with "island"?

Insularity comes from Sayol et al. (2020), Data file S2, column
`IslandEndemic`. Coverage:
- Coded: 924 of 946 Montgomerie species and 1,357 of 1,388 Stoddard
  species. The rest map ambiguously to BirdTree names and were left out.

Island endemism by flight status (Montgomerie):

| Group | Island endemics |
|---|---|
| Volant | 35 of 895 (3.9%) |
| Terrestrial flightless | 5 of 12 |
| Diving flightless | 7 of 17 |

Tables: `E3_island_pgls.csv` and `E3_island_pgls_posterior.csv`. Figure:
`E3_island_effects.png`.

- Adding island endemism barely changes the flight effects. Terrestrial
  effects, MCC tree, before → after adding the island term:

  | Trait | Before (SD) | After (SD) |
  |---|---|---|
  | Elongation | −0.11 | −0.14 |
  | Pointedness | −0.18 | −0.17 |
  | Polar asymmetry | −0.21 | −0.22 |
  | Stoddard ellipticity | −1.72 | −1.72 |
  | Stoddard asymmetry | −0.97 | −0.90 |

  The confidence intervals barely change either.
- The island effect itself is small and tightly bounded. With all
  species and flight status in the model, the island effects range from
  −0.17 to +0.05 SD. Every 95% CI lies within −0.37 to +0.24 SD.
- Control contrast, flighted island vs mainland species:

  | Trait | Effect (SD) | 95% CI |
  |---|---|---|
  | Elongation | −0.01 | −0.20 to 0.19 |
  | Pointedness | −0.09 | −0.31 to 0.13 |
  | Polar asymmetry | −0.01 | −0.23 to 0.22 |
  | Stoddard ellipticity | −0.01 | −0.22 to 0.19 |
  | Stoddard asymmetry | −0.20 | −0.41 to −0.001 |

  The Stoddard asymmetry contrast has p = 0.049 on the MCC tree and
  p < 0.05 on 47% of posterior trees. As one of 5 contrasts, it is weak
  evidence.

So the absence of a flight effect is not hidden by insularity. Volant island
birds do not lay rounder eggs to any degree larger than about 0.2–0.4 SD.

**Coding caveat.** The paper's definition of "island endemic" was not
checked. Some codes look definition-dependent:
- The Tasmanian nativehen, endemic to Tasmania, is coded No.
- Emperor and Adélie penguins are coded No, while several subantarctic
  penguins are coded Yes.

### 4. Process model of relaxed selection

Figure: `output/figures/E4_process_model.png`. Tables: `E4_volant_ou.csv`,
`E4_predictions.csv` and `E4_support.csv`.

OU models fitted to volant species gave phylogenetic half-lives of 39, 38
and 17 Myr (elongation, pointedness, polar asymmetry). For each lineage, the
difference from its flying relative was predicted under four scenarios after
flight loss:

| Scenario | What happens after flight loss |
|---|---|
| S0 unchanged | The volant OU continues |
| S1 released | Brownian motion |
| S2 shifted | Optimum moves by the HWI benchmark (0.17 / 0.38 / 0.36 SD) |
| S3 large shift | Optimum moves by 0.75 SD |

The time of loss was integrated over each lineage's bracket from analysis 2.

- No observed difference is unusual. Under the unchanged model, the
  observed differences fall between the 6th and 93rd percentiles of their
  predictions.
- The scenarios cannot be told apart. Summed over the 6 lineages, the log
  predictive densities of S1–S3 are within 0.83 of S0 for elongation and
  pointedness, a likelihood ratio of at most about 2.3. The one partial
  exception: releasing selection on polar asymmetry fits worse than
  keeping it (Δ log density −1.74, ratio about 5.7). This is consistent
  with analysis 1c, but weak.
- The reason is the width of the predictions. The predicted 90% range of
  a difference after tens of Myr is about ±2.2–2.5 SD under any scenario,
  while the scenarios differ in their means by at most 0.75 SD.
- The model is also too wide. That predicted range is about twice the
  empirical range for volant sister clades of the same age (±0.9–1.3 SD,
  analysis 2). Probably the observed differences are between clade means
  while the model describes single lineages, and the model has no
  within-species or measurement noise (a Pagel's-λ model fits volant
  species far better than OU does, AIC lower by 150–700). The process
  model is therefore conservative and poorly calibrated in scale. Its job
  here is to show how weakly 6 lineages constrain the process.

### 5. Rails: data gap and power (preliminary for a follow-up)

This judges whether a rail-focused follow-up is feasible. It does not
test anything about egg shape.

**Gap** (`E5_rail_species.csv`, `E5_rail_origins.csv`).

- Sayol et al. list 17 extant flightless rails. R/03
  classes 9 as terrestrial. The other 8 are "review": either surface swimmers
  with no underwater mode, or species with no locomotion data.
- Only 2 of the 17 have egg-shape data (*Atlantisia
  rogersi* and *Gallinula mortierii*), both in Montgomerie only. Montgomerie
  has 16 rails in total, and Stoddard has 28 (none of them flightless).
  BirdTree has 134 rails.
- On BirdTree Stage 2 tree 1, every flightless rail is its own
  origin (17 origins). Across 100 trees there are 13–17 rail origins
  (median 16), of which 7–9 are terrestrial (median 9).
- Of the 17 flightless rails, 11 have no genetic data in BirdTree (they
  are absent from Stage 1); of all 134 rails, 92 have none.
  Their sister species are therefore taxonomic placements that change from
  tree to tree, and the sister groups listed in `E5_rail_origins.csv` are
  provisional. A rail study would need a phylogeny that places these
  species.
- For 10 of the 17 origins, the sister group on
  tree 1 already includes a species with egg data. For the other 7, a volant
  reference would also need measuring.
- Museum eggs: see 5b below.

**Power** (`E5_power.csv`, `E5_power_scenarios.csv`, figure `E5_rail_power`).

Simulated as in R/14, but the added species are the real unsampled
flightless species and their references, at their positions on the tree.
The target effect is the HWI-predicted reversion. "Exclude" is the
probability of ruling that effect out when it is absent. Monte Carlo SE
≤ 0.016.

| Scenario | Terrestrial origins | Species to measure | Power: elong. / point. / polar | Exclude: elong. / point. / polar |
|---|---|---|---|---|
| Now | 5 | 0 | 0.14 / 0.36 / 0.32 | 0.16 / 0.36 / 0.33 |
| + terrestrial rails | 12 | 11 | 0.27 / 0.66 / 0.60 | 0.28 / 0.67 / 0.61 |
| + all flightless rails | 20 | 22 | 0.38 / 0.83 / 0.73 | 0.38 / 0.81 / 0.76 |
| + all extant flightless (any family) | 25 | 34 | 0.46 / 0.94 / 0.87 | 0.49 / 0.93 / 0.87 |
| Rails only (flightless vs volant rails) | 17 | 22 | 0.48 / 0.91 / 0.85 | 0.52 / 0.93 / 0.86 |

What this shows:
- Measuring all 15 unsampled flightless rails plus 7 references would raise
  power for pointedness to about 0.8, and for polar asymmetry to about 0.75.
- If only the 7 rails classed terrestrial count, power stays at about
  0.6–0.7.
- Elongation cannot reach 0.8 even with every extant flightless species,
  because its HWI benchmark is small (0.17 SD).
- The "now" row is close to R/14 at 5 origins (0.16 / 0.30 / 0.30), which is
  a check on the method.

Caveats:
- One tree only.
- The rails-only row assumes rails share the all-bird residual variance and λ.
- The refit omits mass and egg size, which are unknown for unmeasured species.
- "Review" rails may not be terrestrial.

**5b. Museum egg holdings** (`E6_rail_egg_holdings.csv`,
`E6_rail_egg_records.csv`).

- GBIF preserved-specimen records for the 17 flightless rails and the 7
  proposed references were queried 2026-12-15 by GBIF species key, so
  synonyms are included.
- A record counts as an egg record if the preparations field names an egg,
  eggshell, clutch or oology, or the life stage is "Egg", or an NHMUK record
  gives collectionKind "Egg". Counts are records, often one clutch each, not
  eggs. Raw responses are kept in `extensions/data/raw/gbif/`.
- The text match uses whole words; a looser match picks up "Zoology" and
  empty `clutchSize` fields. A hand check of the matches found no false
  positives.

| Group | Species with egg records in GBIF | Species with none |
|---|---|---|
| Flightless, already have egg-shape data (2) | *Atlantisia rogersi* (2, NHMUK), *Gallinula mortierii* (103, 10 institutions) | none |
| Flightless, terrestrial, unsampled (7) | *Gallirallus australis* (20), *G. sylvestris* (7), *Dryolimnas cuvieri* (4) | *Aramidopsis plateni*, *Habroptila wallacii*, *Megacrex inepta*, *Nesoclopeus woodfordi* |
| Flightless, "review", unsampled (8) | *Fulica gigantea* (10), *Porphyrio hochstetteri* (9) | *Gallinula nesiotis*, *G. silvestris* (no specimen records at all), *Gallirallus calayanensis*, *G. insignis*, *G. rovianae*, *Porzana atra* |
| Volant references (7) | *Gallirallus owstoni* (10), *Gallinula melanops* (8), *Eulabeornis castaneoventris* (8), *Fulica ardesiaca* (3), *Micropygia schomburgkii* (2) | *Porzana paykullii*, *Aenigmatolimnas marginalis* |

What this means:
- Only 5 of the 15 unsampled flightless rails have digitised egg records.
  Three of them are terrestrial, adding 3 terrestrial origins (5 → 8). Two
  are "review" rails, which would add 2 more (→ 10) if they count as
  terrestrial.
- With 8–10 origins, R/14 gives power of about 0.20–0.23 for elongation,
  0.48–0.60 for pointedness and 0.44–0.55 for polar asymmetry. Those R/14
  values assume random tip positions, so they are an approximation here.
  This is well short of the 0.73–0.83 that all 15 rails would give.
- GBIF lists only digitised, published records, so a zero is not proof that
  no eggs exist. Large oology collections are only partly online.

### 6. Population structure in public penguin genomic data

**Question.** The egg data are species means of museum eggs, so genomic
data cannot test any egg-shape result. What they can show is whether a
species used as a unit in the comparative analyses is one population.
Two public RAD-seq data sets cover five flightless penguin species that
are in the egg data, plus one taxon, *Eudyptes filholi*, that BirdTree
does not separate.

**Data.** Downloaded from Dryad (CC0) on 2026-12-16; file sizes and
checksums match the Dryad listing (`extensions/data/raw/dryad_*/RETRIEVED.txt`).
These are the authors' processed SNP calls; no reads were reprocessed.
For the gentoo there are two files:

- the total SNP set (10,560 SNPs);
- the neutral set the paper analysed (10,108 SNPs). It is the total set
  without the 452 BayeScan outlier loci of Clucas et al. Table 1, and the
  same 69 individuals.

Both were analysed.

| Data set | Study | Individuals (colonies) | SNPs after QC |
|---|---|---|---|
| Rockhopper penguins: *E. moseleyi*, *E. chrysocome*, *E. filholi* | Frugone et al. 2021, ddRAD | 24 (2), 30 (3), 39 (4) | 3,198 |
| Gentoo (*P. papua*) | Clucas et al. 2018, RAD-seq | 69 (6) | 9,874 neutral; 10,326 total |
| Adélie (*P. adeliae*) | Clucas et al. 2018 | 87 (9) | 3,873 |
| Chinstrap (*P. antarcticus*) | Clucas et al. 2018 | 44 (5) | 12,878 |

**Method** (`E9_popgen.R`, about 13 min on 14 cores; reruns give identical tables):

- QC with plink2: biallelic SNPs; at most 20% missing per SNP (this removed
  none, as the files were already filtered); minor allele frequency ≥ 0.05
  for the rockhoppers (the authors' threshold) and ≥ 0.01 for *Pygoscelis*
  (as delivered); one random SNP per RAD locus. The rockhopper file has
  14,226 SNPs on 5,823 loci; the *Pygoscelis* files already have one SNP
  per locus.
- PCA with plink2, missing genotypes mean-imputed.
- Weir & Cockerham FST, written in R and checked against plink2 (136
  comparisons, largest difference 5 × 10⁻⁷). 95% CI from 1,000 bootstrap
  resamples of loci; p from 999 permutations of individuals, with
  Benjamini–Hochberg correction within each data set.
- ADMIXTURE 1.3.0, K = 1–6, 10 runs with different seeds per K, 5-fold
  cross-validation (CV).

**Results** (`E9_popgen_*.csv`; figures `E9_popgen_pca`, `E9_popgen_admixture`):

| | Rockhoppers (3 taxa) | Gentoo, neutral | Gentoo, total | Adélie | Chinstrap |
|---|---|---|---|---|---|
| PC1, PC2 (% of total variance) | 28.4, 9.1 | 16.9, 7.3 | 17.3, 7.1 | 1.7, 1.6 | 2.6, 2.6 |
| FST over all colonies (95% CI) | 0.320 (0.311–0.330) | 0.222 (0.217–0.226) | 0.216 (0.211–0.221) | 0.003 (0.001–0.004) | 0.002 (0.001–0.003) |
| Colony pairs with significant FST (BH 5%) | 35 of 36 | 15 of 15 | 15 of 15 | 4 of 36 | 4 of 10 |
| ADMIXTURE K with the lowest CV error | 3 | 3 (K = 4: 0.3120 vs 0.3047) | 3 (K = 4: 0.3207 vs 0.3175) | 1 | 1 |

- Rockhoppers: three groups, which are the three taxa. At K = 3,
  ADMIXTURE assigns every colony ≥ 0.994 to the cluster of its own taxon,
  with no sign of mixed ancestry. FST between taxa is 0.169 (0.160–0.179)
  for *chrysocome*–*filholi*, 0.497 for *moseleyi*–*chrysocome* and 0.470
  for *moseleyi*–*filholi*. Between colonies of the same taxon it is at
  most 0.051 (Nightingale vs Amsterdam). At K = 4 the Falklands separate
  from Staten and Terhalten, as in the paper's analysis within
  *E. chrysocome*.
- The 8 Macquarie birds: in the authors' popmaps their sample IDs read
  `ROY…_Eudyptes_schlegeli` (royal penguin), while the same popmaps assign
  them to *E. filholi*. In these data they cannot be told apart from the
  other *filholi* colonies (ADMIXTURE membership at K = 3 is 1.000; FST to
  the other *filholi* colonies 0.007–0.011). The label is reported as it
  appears in the files; what it means is not resolved here.
- Gentoo: four groups, with the neutral set the paper used and with the
  total set alike. Three colony codes (GPGP, GPJP, GPKG) form one group,
  with pairwise FST 0.009–0.017 (total set 0.007–0.015). Each of the other
  three codes (GPBI, GPCB, GPMO) is a group of its own, with FST
  0.128–0.298 to every other colony (total set 0.117–0.302).

  This is the structure the paper describes: four clades, one of which
  holds the South Shetland and western Antarctic Peninsula colonies. The
  paper lists its colonies in Supporting Table S1, which was not
  consulted. Whether that table gives these codes is unknown, so the
  groups are not named.

  The CV error is lowest at K = 3 with both sets, and there GPBI joins the
  three-colony group (membership 0.95). K = 4 is close: 0.3120 vs 0.3047
  with the neutral set, 0.3207 vs 0.3175 with the total set. At K = 4,
  every colony is assigned entirely to one cluster. All 10 runs reach that
  solution with the total set, and 9 of 10 with the neutral set.
- Adélie and chinstrap: no structure. FST over all colonies is 0.003 and
  0.002, and the few significant pairs have FST ≤ 0.0076. The CV error is
  lowest at K = 1 and rises with every K. At K ≥ 2 only 1 of 10 runs
  reaches the best likelihood, and runs disagree (mean |ΔQ| up to 0.48),
  so the bar plots for K ≥ 2 show no stable solution.

  A few individuals lie far out on PC1 or PC2 (two APBP, one CPBV, one
  CPOH). Their missing-data fractions are 0.1–12.7%, so missing data do
  not explain them. They were not examined further.

**Comparison with the papers** (`E9_popgen_vs_published.csv`):

- The Dryad files match the papers' sample sizes and SNP counts,
  except Adélie: 3,873 SNPs in the file, 3,872 in Clucas et al. Table 1.
- FST agrees closely within species, although the published overall
  values are AMOVA-based, not Weir & Cockerham. Between rockhopper taxa
  the values here are higher; the SNP filters differ (see Caveats), but
  the cause was not tested:

  | Comparison | Here | Published |
  |---|---|---|
  | Chinstrap, all colonies | 0.002 | 0.002 |
  | Adélie, all colonies | 0.003 | 0.002 |
  | Gentoo, all colonies | 0.222 neutral; 0.216 total | 0.217 |
  | Gentoo, between groups | 0.128–0.298 neutral; 0.117–0.302 total | 0.127–0.298 |
  | Rockhopper colonies, within taxa | 0.001–0.051 | 0.002–0.053 |
  | Rockhopper colonies, between taxa | 0.164–0.574 | 0.140–0.497 |
- The gentoo pairwise FST matches almost exactly with the neutral set.
  The published pairwise values are also Weir & Cockerham (GenoDive), so
  here the estimator and the SNP set are the same. The published range
  0.127–0.298 is reproduced to within 0.001 by the colony pairs that lie
  in different groups. The paper calls it the range "among the four
  clades". This match suggests that it is computed between colony pairs;
  the paper's tables were not checked.
- Significance agrees less well. Here 9 of 10 within-taxon rockhopper
  pairs are significant, whereas the paper says most were not. Adélie
  gives 4/36 here against 7/36, and chinstrap 4/10 against 3/10. The SNP
  sets, the number of permutations and the multiple-test corrections all
  differ, and FST values this small cross the threshold easily.
- Clustering agrees. The three rockhopper taxa show no shared
  ancestry; Adélie and chinstrap give K = 1; gentoo gives four groups,
  with ADMIXTURE's CV marginally preferring 3.
- PCA variance explained. The paper gives 45.45% and 22.19% (PC1, PC2)
  for the three taxa, and 43.34% and 7.8% for *chrysocome* + *filholi*.
  The same PCA on the authors' own filtered SNP sets from Dryad (2,301 and
  922 SNPs) reproduces these exactly, 45.45/22.20 and 43.34/7.80, if each
  eigenvalue is divided by the sum of the first 10 eigenvalues (the 10
  PCs that plink2 reports by default). As shares of the total variance
  they are 16.90/8.25 and 13.19/2.37. The paper does not say which
  denominator it used; the exact match points to the first 10. The three
  taxa separate clearly either way, but the published percentages are not
  shares of the total genetic variance.

**Link to the egg data** (`E9_popgen_egg_link.csv`):

| Species | BirdTree tip | Montgomerie eggs (with locality) | Stoddard eggs | Genotyped individuals (colonies) |
|---|---|---|---|---|
| *E. moseleyi* | yes | 10 (0) | 0 | 24 (2) |
| *E. chrysocome* | yes | 10 (0) | 5 | 30 (3) |
| *E. filholi* | no | 0 | 0 | 39 (4) |
| *P. papua* | yes | 10 (0) | 5 | 69 (6) |
| *P. adeliae* | yes | 10 (0) | 7 | 87 (9) |
| *P. antarcticus* | yes | 10 (0) | 1 | 44 (5) |

- BirdTree has no tip for *E. filholi*, so eastern rockhoppers have no unit
  of their own in the comparative analyses. BirdTree's taxonomy
  probably includes them in *E. chrysocome* (as a subspecies); this was
  not checked against a source.
- None of the Montgomerie penguin eggs (all NHM Tring) has a locality,
  and the Stoddard data used here give only a count of eggs per species.
  So it cannot be checked whether any "*E. chrysocome*" egg comes from a
  *filholi* colony, or which gentoo group any gentoo egg comes from.
  Analysis 7 checks which museum eggs do have localities.
- For rockhoppers and gentoos, the species mean may therefore mix
  genetically distinct groups in unknown proportions.
- For Adélie and chinstrap, the genomic data give no reason to doubt that
  one species is one unit.

**Caveats.**

- Colony codes in the Clucas et al. data are not translated (see Limitations and further work).
- Gentoo was analysed with both SNP sets; they agree. The paper reports
  the same.
- The rockhopper filters differ from the authors' (one SNP per RAD locus
  here, instead of their LD and HWE pruning).
- The bootstrap treats loci as independent; loci on the same scaffold may
  be linked.
- ADMIXTURE was used instead of the papers' STRUCTURE, and DAPC was not
  run.
- Relatedness was not checked.

### 7. Penguin egg localities: can egg data be linked to the genomic groups?

**Question.** A PST–FST comparison would set the differentiation of egg
shape between populations against the neutral genomic differentiation of
analysis 6:

- egg shape more differentiated than FST suggests divergent selection;
- about as differentiated suggests drift alone;
- less differentiated suggests stabilising selection or constraint.

That needs eggs whose collection locality falls in the populations of the
genomic data. The egg data of this project cannot be used (see the egg
link in 6), so this checks museum records. Nothing was measured.

**Method** (`E10_penguin_egg_localities.R`):

- GBIF preserved-specimen records of the six taxa of analysis 6, queried
  2026-12-16.
- Egg records identified as in 5b.
- Each record assigned to a region from its locality text by place-name
  patterns (listed in the script). Records whose text matches no pattern
  stay "unassigned". All of them, and the text behind every region, were
  checked by eye.
- Whether each species breeds in each region was not checked.

**Results** (`E10_penguin_egg_species.csv`, `E10_penguin_egg_regions.csv`;
every record in `E10_penguin_egg_records.csv`):

| Species (GBIF name) | Specimens | Egg records | With locality text | In a named region | In a region of the genomic data | With images |
|---|---|---|---|---|---|---|
| *E. moseleyi* | 71 | 30 | 30 | 30 | 21 | 28 |
| *E. chrysocome* | 738 | 144 | 142 | 124 | 62 | 12 |
| *E. filholi* | 198 | 33 | 33 | 21 | 15 | 8 |
| *P. papua* | 1,049 | 209 | 166 | 158 | 128 | 82 |
| *P. adeliae* | 1,394 | 222 | 198 | 180 | not linkable | 46 |
| *P. antarcticus* | 510 | 41 | 40 | 38 | not linkable | 16 |

Egg records in the populations of the genomic data:

| Genomic group | Egg records | Main holders |
|---|---|---|
| Gentoo clade Falklands | 70 | WFVZ 30, MCZ 16, NYSM 5 |
| Gentoo clade Kerguelen | 22 | USNM 16, WFVZ 5 |
| Gentoo clade South Georgia | 6 (+1 naming only the territory) | NHMO 3, WFVZ 2 |
| Gentoo clade South Shetlands + W Antarctic Peninsula | 30 | WFVZ 21, UWBM 4, NHMO 3 |
| Rockhopper colony Nightingale (*E. moseleyi*) | 21 | NHMO 21 (all from 1937, all with images) |
| Rockhopper colony Falklands (*E. chrysocome*) | 55 | WFVZ 25, NYSM 14 |
| Rockhopper colony Kerguelen (*E. filholi*) | 8 (5 filed as *E. chrysocome*) | WFVZ 4 |
| Rockhopper colony Macquarie (*E. filholi*) | 13 (2 filed as *E. chrysocome*) | ANWC 6, SAMA 6 |
| Rockhopper colony Crozet (*E. filholi*) | 1 | NHMO 1 |
| Rockhopper colonies Amsterdam, Staten, Terhalten, Marion | 0 | |

- Gentoo: all four published clades have egg records with a locality,
  from 6 (South Georgia) to 70 (Falklands).
- Rockhoppers: two of the nine colonies have 20 or more records,
  Nightingale and the Falklands. Many rockhopper eggs come from places
  outside the genomic data: Heard Island 31 (25 of them filed as
  *E. chrysocome*), southern Chile 10 (Noir Island, WFVZ, 1984), Gough and
  Tristan 11, and Antipodes 7. These could be assigned to a taxon only by
  its breeding range, which was not checked.
- Odd localities. Some rockhopper eggs are labelled South Georgia (8 name
  it, 6 more name only the territory), the South Shetlands (1) or the
  Antarctic Peninsula (1). Whether rockhoppers breed there was not
  checked; these records may be misidentified or mislabelled. Three of the
  records that give only the territory name Kidney Island. There may also
  be a Kidney Island in the Falklands; which is meant was not checked.
- Adélie and chinstrap eggs with localities exist: Adélie 117 from
  the Ross Sea (WFVZ 86) and 39 from the South Shetlands; chinstrap 24 from
  the South Shetlands. They cannot be linked to the genomic data, because
  its colony codes are not translated. With FST about 0.002 and no
  structure, there are no genomic groups to compare with.
- Records are not eggs. The egg count per record (`individualCount`)
  is missing or 0 for many records, so the number of eggs is unknown.
- The images are probably not egg photographs. 192 egg records have
  images. The image titles say they are pages of the USNM "Egg and Nest
  Catalog" and NHM London "Bird egg cardex" index cards; the NHMO (Oslo)
  images were not inspected. So no record is known to have a photograph
  of the egg itself. One record (WFVZ) gives egg dimensions in its
  remarks; none gives a shape measurement.
- The NHM London gentoo (42) and Adélie (24) egg
  records in GBIF also have no locality, like the Montgomerie eggs measured
  at NHM Tring. Whether they are the same eggs cannot be checked, because
  the Montgomerie data give no museum numbers.

**What this means for a PST–FST comparison.**

- The gentoo is the only species where it could be set up against
  published genomic groups. It would still have only four groups, so it
  would have little power. The South Georgia clade (6 records) would
  limit it.
- For rockhoppers, the two colonies with 20 or more records (Nightingale
  and the Falklands) belong to different taxa. Within one taxon, only
  *E. filholi* has two colonies with eggs (Macquarie 13, Kerguelen 8),
  and FST between them is only 0.011 (analysis 6).
- At the taxon level, only three taxa can be compared. Records from the
  colonies of the genomic data number 21 for *E. moseleyi* (Nightingale),
  55 for *E. chrysocome* (Falklands) and 22 for *E. filholi*. Adding the
  other localities by breeding range would give about 30, 65 and 60
  (breeding ranges not checked).
- Either way the eggs would have to be measured, from photographs taken
  or requested at the holding collections (mainly WFVZ, USNM, MCZ, NHMO).
- Egg shape is a maternal trait of unknown heritability, so PST is only a
  rough stand-in for QST.
- GBIF lists only digitised records, so more eggs may exist.

### 8. Population structure in kiwi: a terrestrial flightless lineage

**Why kiwi.** Analyses 6 and 7 used penguins. Penguins are the diving
flightless group (H2 of the main report), not the terrestrial one (H1)
that the reversion question is mainly about. A search of NCBI SRA,
BioSample and Dryad for the 12 terrestrial flightless species in the egg
data found public, georeferenced population genomic data for one genus
only: the kiwi (*Apteryx*), part of the ratite origin.

**Question.** As for the gentoo in 6: is a kiwi species, one tip in the
egg analyses, one population? Unlike 6, this analysis starts from raw
reads, so it also covers read processing and SNP calling.

**Data.**

- GBS reads of NCBI BioProject PRJNA338056 (single-end Illumina HiSeq
  2000; University of Toronto), downloaded from ENA on 2026-12-16 and
  checked against the ENA MD5s. All 83 runs that are not *A. rowi*
  (rowi has no egg data): *A. australis* 39, *A. mantelli* 31,
  *A. haastii* 10, *A. owenii* 3. 11.04 GB.
- Locality and coordinates of each bird from its BioSample record (81 of
  83 have coordinates).
- Reference genome: *A. mantelli* bAptMan1.hap1 (RefSeq GCF_036417845.1,
  chromosome level).
- The project is probably the data of Weir et al. (2016, *PNAS*,
  "Explosive ice age diversification of kiwi"), but the archive record
  does not say so. The results here were not compared with that paper.

**Method** (`sh/E11a`–`E11c`, `R/E11_kiwi_popgen.R`; reruns of the R
script give identical tables):

- Reads: trimmed with fastp (quality 20; reads under 50 bp dropped),
  aligned with minimap2 (`-ax sr`) and sorted with samtools. Duplicates
  were not marked, because GBS reads start at the same cut site by
  design. Reads per bird: 0.29–6.4 million (median 2.1 million). Reads
  aligned with mapping quality ≥ 20: 72–86% (median 82%).
- SNPs: called jointly with bcftools mpileup + call (base and mapping
  quality ≥ 20). Kept biallelic SNPs with QUAL ≥ 30, and set genotypes
  with depth < 5 to missing: 230,224 SNPs.
- QC with plink2, in this order:
  - SNPs missing in ≤ 20% of individuals;
  - individuals with ≤ 50% missing genotypes. This removed the two
    *A. australis* with the fewest reads (0.29 and 0.30 million);
  - minor allele frequency ≥ 0.05;
  - SNPs ≥ 1,000 bp apart, so that each GBS locus contributes about one.

  SNPs are filtered before individuals because in the raw calls each bird
  lacks about half of all SNPs (loci not sequenced in it). Filtering
  individuals first would have removed most of them.
- PCA, Weir & Cockerham FST (bootstrap CI, 999 permutations, BH) and
  ADMIXTURE (10 runs per K, 5-fold CV) with the code of analysis 6. K runs
  to 6 within a species and to 12 for all kiwi, because with K up to 8 the
  CV error for all kiwi was still falling at K = 8.
- FST between species, and within a species between its ADMIXTURE
  clusters at the lowest-CV K (each bird assigned to its largest cluster).
- Isolation by distance (IBD) within *A. australis* and *A. mantelli*: the
  genetic distance between two birds (mean allele difference) against the
  great-circle distance between their sites. Mantel test with 9,999
  permutations, for the whole species and within each ADMIXTURE cluster of
  ≥ 8 birds.
- The FST code agrees with plink2 (largest difference 4 × 10⁻⁷).

**Results** (`E11_kiwi_*.csv`; figures `E11_kiwi_structure`,
`E11_kiwi_admixture`):

| | All kiwi | *A. australis* | *A. mantelli* |
|---|---|---|---|
| Individuals, SNPs after QC | 81, 13,211 | 37, 6,892 | 31, 7,961 |
| PC1, PC2 (% of total variance) | 45.9, 22.2 | 25.5, 17.5 | 11.0, 8.1 |
| FST over all groups (95% CI) | 0.789 (0.784–0.794), between species | 0.462 (0.455–0.469), between clusters | – |
| ADMIXTURE K with the lowest CV error | 8 (CV 0.184; K = 5–9 all 0.184–0.191) | 4 (0.471; K = 3: 0.476) | 1 (0.627; rises with every K) |
| Runs that agree with the best run at that K | 2 of 10 | 9 of 10 | – |
| IBD, Mantel r (p), whole species | – | 0.915 (0.0001), up to 332 km | 0.503 (0.0001), up to 476 km |

- The four species are strongly differentiated (all pairs
  significant, BH 5%):

  | Pair | FST (95% CI) |
  |---|---|
  | *haastii*–*mantelli* | 0.878 (0.874–0.882) |
  | *mantelli*–*owenii* | 0.864 (0.859–0.869) |
  | *australis*–*haastii* | 0.840 (0.835–0.844) |
  | *australis*–*owenii* | 0.814 (0.808–0.820) |
  | *australis*–*mantelli* | 0.671 (0.663–0.679) |
  | *haastii*–*owenii* | 0.644 (0.630–0.658) |

  PC1 separates *haastii* and *owenii* from *australis* and *mantelli*;
  PC2 separates *australis* from *mantelli*. *A. owenii* has only 3
  birds, all from Kapiti Island.
- *A. australis*: four groups, matching the sampling regions. At
  K = 4, with the BioSample localities and coordinates:

  | Cluster | Birds | Localities | Latitude (°S) |
  |---|---|---|---|
  | 3 | 9 | Haast (8 sites) | 44.03–44.09 |
  | 1 | 10 | Fiordland: Clinton Valley, Lake Thomson, Te Anau Is (ex Murchison Mountains) | 44.87–45.19 |
  | 4 | 8 | Fiordland: Deep Cove, Dusky Track, Supper Cove, Resolution Is, Cavendish River | 45.48–46.16 |
  | 2 | 10 | Stewart Island (Mason Bay) | 46.92–46.93 |

  "North" and "south" Fiordland refer only to these latitudes. FST between
  clusters ranges from 0.237 (the two Fiordland groups) to 0.601 (Haast vs
  Stewart Island); all six pairs are significant. Four of the 8 southern
  Fiordland birds carry 0.13–0.24 northern Fiordland ancestry (a fifth
  0.04), and the Te Anau Island bird has 0.22 southern ancestry. In the
  all-kiwi analysis at K = 8 the same four groups appear as four of the
  eight clusters.
- *A. mantelli*: a gradient, not clear groups. The CV error is lowest at
  K = 1, yet the PCA and ADMIXTURE at K = 2–4 do separate sets of sites,
  and genetic distance rises with geographic distance (r = 0.50). In the
  all-kiwi analysis at K = 8 (best run), *mantelli* falls into two
  clusters. The northern sites (35.3–36.8°S: Waitangi Forest, Glenbervie,
  Waipoua, Purua, Trounson, Kuaotunu) are entirely in one, except one of
  the two Purua birds. The Urewera and Whirinaki sites (38.4–38.8°S) and
  that Purua bird are in the other. The 8 birds at about 39.0–39.4°S,
  175°E (Tongariro Forest, Aotuhia, Stratford, Waimarino Forest) are split
  between them, 0.35–0.52 in the northern cluster. With only 31 birds, the
  CV error does not support splitting them.
- All kiwi, K = 8, is weakly supported. The CV error is almost flat
  from K = 5 to 9, and only 2 of 10 runs reach the best solution at
  K = 8. The species-level picture (K = 3–4) is stable.
- IBD within the *A. australis* clusters is also positive:

  | Cluster | Birds | Span | Mantel r (p) |
  |---|---|---|---|
  | 1 north Fiordland | 10 | 40 km | 0.807 (0.0015) |
  | 4 south Fiordland | 8 | 78 km | 0.426 (0.0086) |
  | 3 Haast | 9 | 7.9 km | 0.558 (0.0113) |
  | 2 Stewart Island | 10 | 1.2 km | 0.439 (0.0025) |

  Two limits apply. The coordinates are per site, and many birds share
  them. Two clusters span only 1.2 km (Stewart Island) and 7.9 km (Haast);
  at that scale the test mostly compares birds from the same site with
  birds from neighbouring sites, where relatives may matter. The
  whole-species r of 0.915 mainly reflects the differences between
  clusters (figure panel g: between-cluster pairs in grey).

**Caveats.**

- All reads were aligned to an *A. mantelli* reference. The median share
  of reads aligned with mapping quality ≥ 20 is lower for the species
  further from it: *mantelli* 83.6%, *australis* 81.3%, *owenii* 76.4%,
  *haastii* 75.7%. Reference bias may therefore affect FST between
  species; this was not tested.
- The SNPs were called here with standard settings and have not been
  compared with the original study's results.
- Relatedness was not checked. Stewart Island (10 birds in 1.2 km) and
  Clinton Valley (6 birds at one site) may include relatives.
- Kiwi are a taonga species for Māori; data terms and consultation are
  discussed under Limitations and further work.

**What this means for the egg question.**

- It does not test egg shape. It shows the same thing as the gentoo:
  a species used as one unit in the egg analyses is not one population.
  *A. australis* consists of four regional groups (FST 0.24–0.60).
- The kiwi eggs in the egg data cannot be placed
  (`E11_kiwi_egg_link.csv`). Montgomerie has 4 *A. australis* and
  4 *A. mantelli* egg rows, none with a locality. Stoddard has
  3 *A. australis* eggs as a species mean (the file is by species and has
  no localities). Whether any of these are the same eggs cannot be
  checked, and which *australis* group they come from is unknown.
- A PST–FST comparison would need kiwi eggs with localities. GBIF has not
  been searched for them (analysis 7 did this for penguins).
- The main report already flags the kiwi for its very large eggs relative
  to body mass, and has a sensitivity analysis without it. Nothing here
  changes that.

## Implications for the main conclusions

- The main conclusion stands: there is still no sign of a reversion to
  rounder eggs. No shift in any optimum can be identified (analyses
  1a/1b, 4); with tip error (1d), the OU models reduce to Brownian motion
  and optima cannot be estimated at all. There is no trend with time
  since flight loss (analysis 2) and no hidden confounding by insularity
  (analysis 3).
- The polar-asymmetry signal remains, but it is not a slower rate.
  Without tip variance it showed up as a slower rate in the main rate
  models, in OUMV (1a/1b), as low terrestrial variance (1c) and as the
  poor fit of a released-selection model (4). With one tip variance for
  all species (1d), the flightless rate is no longer lower (σ² ratio
  1.22, 1.01–1.44). With a separate tip variance for flightless species
  (1e), that variance is 0.08–0.21 of the volant value (medians, T1 and
  T2); this model is preferred on every tree, and the bootstrap recovers
  it. The rate in that model is not lower, and its ratio is poorly
  determined.

  The data therefore do not support a slower rate of polar-asymmetry
  evolution in flightless lineages. They show that flightless species,
  mostly penguins and ratites, deviate less in polar asymmetry from their
  phylogenetic expectation than volant species do, and for terrestrial
  species this is not explained by the number of eggs measured. The main
  report's H3 result and its discussion of stabilising selection or
  constraint rest on the slower-rate reading; on this branch the main
  report's abstract, Discussion and Limitations refer to this result.
- Insularity can be ruled out as a confounder of the (null) flight
  effect, at least for island endemism as Sayol et al. code it.
- A rail follow-up is feasible on paper, not yet in practice. Measuring
  about 22 species (15 flightless rails plus references) would give
  adequate power for pointedness and polar asymmetry, but not for
  elongation. Only 5 of the 15 flightless rails have digitised egg records,
  which would take power to only about 0.5–0.6. The proposal therefore
  depends on undigitised collections, or on egg photographs and literature
  measurements, and needs a phylogeny for the 11 rails placed by taxonomy
  alone.
- Time since loss adds nothing. With brackets of 0 to 36–56 Myr for the
  single-species lineages, timing cannot be used to test reversion.
- The 4-tree pilot overstated OUMV: elongation and pointedness prefer OU1
  across 100 trees, so the OU models give no support for a higher
  flightless rate in these two traits.
- Population genomics (6) does not touch the egg results. The gentoo,
  one BirdTree tip, consists of four strongly differentiated groups.
  *E. filholi*, clearly distinct from *E. chrysocome*, has no tip of its
  own (it is probably included in *E. chrysocome*; not checked). Adélie
  and chinstrap behave as single populations. The egg data cannot be
  split by group, because no penguin egg has a locality.
- Kiwi (8) show the same for a terrestrial (H1) lineage: *A. australis*,
  one tip, consists of four regional groups. No kiwi egg in the egg data
  has a locality: the 8 Montgomerie egg rows leave it empty, and the
  Stoddard data are species means (3 *A. australis* eggs). Penguins (6, 7)
  belong to the diving group (H2); for H1 the kiwi analysis is the
  relevant one.

## Limitations and further work

Analyses 1–4 inherit the limits of the main study: 5 terrestrial and 2
diving origins, species means without within-species variances, and
BirdTree's taxonomic placement of several flightless species. Beyond these:

- **Tip variance.** The variance null of 1c and the process model of 4
  were run without tip variance, and the 1d OUwie models have no
  parametric bootstrap (1e has one for the Brownian-motion models). The
  egg-level Montgomerie file would allow a known measurement variance per
  species (within-species variance divided by the number of eggs), which
  would separate measurement error from the remaining tip variance.
- **Stochastic maps.** Flight status was mapped with an irreversible
  volant → flightless model and one map per tree. Reversals and several
  maps per tree were not tried.
- **Island coding.** Sayol et al.'s `IslandEndemic` codes were used as
  given; the definition has not been checked against their Methods, and
  the Tasmanian nativehen is coded as not island-endemic.
- **Rails.** Whether the 8 "review" rails count as terrestrial is
  unresolved. For the 10 flightless rails without digitised eggs, egg
  shape would have to come from undigitised collections, published
  measurements or photographs, and 11 rails are placed in BirdTree by
  taxonomy alone, so a rail study also needs a phylogeny for them.
- **Penguin genomics.** The colony codes of the Clucas et al. data are not
  translated; the paper's Supporting Table S1 may list them but was not
  consulted. The SNAPP input files on the same Dryad record, which may
  group the gentoo samples by clade, were not examined. Analyses within
  species and a relatedness check were not run.
- **Egg localities.** A PST–FST comparison would need egg shape measured
  on museum eggs from the genomic groups, most practically gentoo eggs
  from the four clades (mainly at WFVZ, USNM, MCZ and NHMO). The NHMO
  egg images were not inspected.
- **Kiwi.** The results were not compared with Weir et al. (2016), which
  would also confirm whether PRJNA338056 is that study's data. Relatedness
  was not checked (Stewart Island, Clinton Valley), and reference bias was
  not tested, for example by aligning to another kiwi assembly. GBIF has
  not been searched for kiwi eggs with localities. Kiwi are a taonga
  species for Māori; the reuse terms of these data have not been checked
  beyond the archive records, and neither the original authors nor iwi
  have been consulted. This should be done before the kiwi results are
  presented or published.
