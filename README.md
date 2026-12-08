# Soil food web + Millennial soil carbon model

A Millennial-type soil carbon model with plants (trees, herbs) and soil animals:
earthworms, detritivores (woodlice or microarthropods) and root herbivores
(herbivorous nematodes). Animals affect soil carbon in two ways:

- **trophic**: feeding, faeces and carcasses move carbon between pools;
- **non-trophic**: animal biomass changes a process rate,
  `rate = k × (1 + s × (D − f0 × R))`, with D the animal biomass, R its
  reference biomass (from `Data/state_variables_value.csv`) and f0 =
  `nontrophic_ref_frac` (0.5). Earthworms change aggregate breakdown (`k_b`),
  detritivores litter fragmentation (`k_frag_litter`), root herbivores herb
  root exudation.

Each scenario is one site with one animal group: **Earthworms**, **Woodlice**,
**Microarthropods** and **HerbivorousNematodes**.

## Running

Open R in the project root and run everything with

```r
source("Scripts/0_run_all.R")
```

or run the scripts one at a time, in order. Each script is self-contained:
it sources the `R/` files it needs and writes to `Results/`.

| Script | What it does | Main outputs |
|---|---|---|
| `1_fit_all_animals.R` | Fits each animal's feeding rate to its biomass and its non-trophic slope to the observed effect; ranges of the non-trophic intercepts and slopes across reference biomasses | `fitted_animal_params.csv`, `fitted_intercept_slope_*.csv` |
| `2_animal_equilibrium_effect.R` | Equilibrium effects of the animals (total, trophic, non-trophic) and carbon flux networks | `animal_eq_effect.csv`, `animal_effect_summary.csv`, `figures/flux_network_*` |
| `3_followup_analysis.R` | Seasonal spin-up of the soil without animals, then ~50-yr animal invasion runs | `Data/spinup/`, `Data/followup/`, `figures/followup_*` |
| `4_uncertainty_animal_effect.R` | Latin-hypercube uncertainty of the headline effect, with a baseline realism filter | `animal_effect_table.csv`, `animal_effect_uncertainty_*` |
| `5_parameter_identifiability.R` | Which parameters artificial data could identify (FME) | `identifiability_*` |
| `6_sobol_variance_partition.R` | Sobol' indices of every parameter | `sobol_*` |
| `7_multistability_test.R` | Diagnostic: alternative stable states (off by default in `0_run_all.R`) | `multistability_*` |
| `8_manuscript_parameter_tables.R` | Tables of the scenario inputs with values and sources | `tables/` |

Steps 1, 2 and 4–7 use the equilibrium under constant mean climate forcing;
only step 3 simulates the seasonal dynamics. Steps 4 and 6 are slow at their
default sizes (`up_n`, `sobol_N`); see each script's header.

## Inputs

- `config/millennial_parameters.csv`: model parameters shared by all scenarios.
- `Data/scenarios.xlsx`: the master spreadsheet of scenario inputs, with
  references. The three CSVs below are exported from it and are what the code reads:
  - `Data/scenario_parameters.csv`: per-scenario parameter values with SD, Min,
    Max and category (Environment, Productivity, Animal, Effect);
  - `Data/state_variables_value.csv`: initial / reference value of each pool;
  - `Data/state_variable_include.csv`: which pools each scenario includes.
- `Data/effect_targets.csv`: the observed non-trophic effect fitted in step 1
  (pool, % change, slope parameter) per scenario.
- `Data/baseline_targets.csv` (optional): ranges for the realism filter of step 4.

## Code (`R/`)

| File | Contents |
|---|---|
| `millennial_model.R` | The model equations (`millennial_model_wplant()`) and derived parameters |
| `climate_forcing.R` | Seasonal and constant-mean climate and litter forcing |
| `setup.R` | Reads the parameters and scenarios; builds model objects (`setup_scenario()`, `setup_scenario_pair()`) |
| `spinup.R` | Constant-forcing equilibrium (`spinup_equilibrium()`) and the seasonal limit cycle (`dynamic_spinup_newton()`) |
| `fit_animals.R` | Fitting of the animal parameters; reading and applying the fitted values |
| `reference_biomass.R` | Intercept and slope ranges of the non-trophic effects (step 1) |
| `compare_functions.R` | Comparing states; pool and scenario labels |
| `flux_network.R` | Carbon fluxes, mass-balance check and flux network figures (step 2) |
| `followup.R` | Invasion runs and their figures (step 3) |
| `sensitivity_settings.R` | Settings shared by steps 4–6: parameters, SD rule, bounds, realism filter |
| `scenario_uncertainty.R` | Reads the reported parameter uncertainty |
| `sensitivity_helpers.R` | Parameter sets, ranges and bounds (steps 4–6) |
| `sensitivity_uncertainty.R` | Latin-hypercube sampling and summaries (step 4) |
| `identifiability.R` | Identifiability analysis (step 5) |
| `sobol_variance.R` | Sobol' design and indices (step 6) |
| `multistability.R` | Multistability test (step 7) |
| `manuscript_tables.R` | Manuscript tables (step 8) |
| `parallel_cluster.R`, `run_utils.R` | Parallel workers; running and debugging the scripts |

## Parameter uncertainty (steps 4–6)

Each parameter gets an SD: the SD reported in `scenario_parameters.csv`, else a
CV of 0.25 (`cv_default`), reduced when a reported Min/Max implies less spread.
Values are sampled within ± 2 SD, cut at the reported Min/Max and at physical
bounds. For the non-trophic intercepts and slopes the SD is widened where
needed so the sampled range covers the range fitted in step 1.

## Debugging

Set `debug_functions <- TRUE` in `Scripts/0_run_all.R` (or run
`options(sfw.debugonce = TRUE)` before sourcing a script) to open the browser
the first time each project function is called. Parallel steps then run
serially.
