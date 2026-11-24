# [Carbon Intensity Output](@id manual-outputs-carbon_intensity)

The two files are written in each period's results directory whenever the system has a
[`CarbonIntensityConstraint`](@ref user_carbon_intensity). They follow `OutputFormat.Duals`, or a global
`OutputFormat`. They are written independently of `WriteOutputs` and `OutputLayout`. Monolithic and
Benders runs use the same columns.

## Contents

[Pools](@ref manual-outputs-carbon_intensity-pools) | [Producers](@ref manual-outputs-carbon_intensity-assets) | [See Also](@ref manual-outputs-carbon_intensity-see-also)

## [Pools](@id manual-outputs-carbon_intensity-pools)

**File:** `carbon_intensity.csv`, one row per standard and pool.

| Column | Type | Description |
|---|---|---|
| `scope` | String | `system`, or the location whose `locations.json` entry holds the standard |
| `standard` | String | Name of the standard |
| `commodity` | String | Commodity of the standard |
| `asset` | String | Producer id with `per_asset`; empty for a pooled standard |
| `intensity` | Float64 | The standard, in tonnes of CO₂ per unit of the commodity |
| `emissions` | Float64 | CO₂ charged to the pool over the period, in tonnes |
| `output` | Float64 | Output of the pool over the period |
| `realised_intensity` | Float64 | `emissions / output` |
| `slack` | Float64 | Emissions above the standard paid at `price_unmet_policy`; empty without a price |
| `price` | Float64 | Shadow price of the standard, in currency per tonne of CO₂, undiscounted like `co2_cap_duals.csv` |

Quantities are summed over the period with subperiod weights and restored from parameter scaling.

- `emissions − slack ≤ intensity × output` holds in every run, except where `IncludeSubproblemSlacksAutomatically`
  relaxed a Benders subproblem.
- Under Benders, the price comes from the planning problem's period row and the quantities from the
  subproblems. The slack is a flat direction of the objective, so Benders fixes it only to its
  convergence tolerance.

## [Producers](@id manual-outputs-carbon_intensity-assets)

**File:** `carbon_intensity_assets.csv`, one row per standard and producer.

| Column | Type | Description |
|---|---|---|
| `scope`, `standard`, `pool` | String | As above; `pool` is `pool` for a pooled standard, otherwise the producer id |
| `asset` | String | Producer id |
| `asset_type` | String | Asset type |
| `share_method` | String | `single` (all products are of the commodity), `energy` (derived from the balance equations) or `input` (an `allocation` entry) |
| `share` | Float64 | Share of the producer's emissions charged to the standard, averaged over the time steps |
| `emissions_total` | Float64 | Net direct emissions of the producer, in tonnes |
| `emissions_charged` | Float64 | `share × emissions_total`, summed by time step |
| `output` | Float64 | Output of the commodity |

## [See Also](@id manual-outputs-carbon_intensity-see-also)

- [Carbon Intensity Standards](@ref user_carbon_intensity): configuration, formulation and allocation.
- [Dual Values](@ref "manual-outputs-duals-co2"): the price convention shared with `co2_cap_duals.csv`.
