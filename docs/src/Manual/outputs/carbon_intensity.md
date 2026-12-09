# [Carbon Intensity Output](@id manual-outputs-carbon_intensity)

**File:** `carbon_intensity.csv`, one row per [carbon intensity standard](@ref user_carbon_intensity)
that selects assets.

The file is written in each period's results directory whenever the system has a
`CarbonIntensityConstraint`. It follows `OutputFormat.Duals`, or a global `OutputFormat`, and is
written independently of `WriteOutputs` and `OutputLayout`. Monolithic and Benders runs use the same
columns.

| Column | Type | Description |
|---|---|---|
| `standard` | String | Name of the standard |
| `commodity` | String | Commodity of the standard |
| `intensity` | Float64 | The standard, in tonnes of CO₂ per unit of the commodity |
| `emissions` | Float64 | CO₂ charged to the standard over the period, in tonnes |
| `output` | Float64 | Output of the commodity by the selected assets over the period |
| `realised_intensity` | Float64 | `emissions / output` |
| `slack` | Float64 | Emissions above the standard paid at `price_unmet_policy`; empty without a price |
| `price` | Float64 | Shadow price of the standard, in currency per tonne of CO₂, undiscounted like `co2_cap_duals.csv`; `NaN` when the model has no duals |

Quantities are summed over the period with the subperiod weights and restored from parameter scaling.

- `emissions − slack ≤ intensity × output` holds in every run, except where
  `IncludeSubproblemSlacksAutomatically` relaxed a Benders subproblem.
- Under Benders, the price comes from the planning problem's period row and the quantities from the
  subproblems. The slack is a flat direction of the objective, so Benders fixes it only to its
  convergence tolerance.

## See Also

- [Carbon Intensity Standards](@ref user_carbon_intensity): configuration and formulation.
- [Dual Values](@ref "manual-outputs-duals-co2"): the price convention shared with `co2_cap_duals.csv`.
