# [Carbon Intensity Standards](@id user_carbon_intensity)

A carbon intensity standard bounds the CO₂ that a group of assets emits per unit of a commodity they
produce, on average over the period. For example, the plants that receive a tax credit may emit at
most 0.35 t/MWh of electricity. The group is chosen with the same selector as the
[grouped capacity constraints](user_grouped_capacity_constraints.md): an asset type and tags. To hold
a standard by commodity, location or programme, tag the assets that the policy covers.

## Configuration

Standards go in a `CarbonIntensityConstraint` object in the `constraints` block of a period in
`system_data.json`. Each key names one standard:

```json
"constraints": {
  "CarbonIntensityConstraint": {
    "power_credit": {
      "select": { "asset_type": "ThermalPower", "all": ["tax_credit"] },
      "commodity": "Electricity",
      "intensity": 0.35,
      "price_unmet_policy": 200.0
    },
    "steel": {
      "select": { "all": ["steel_it"] },
      "commodity": "CrudeSteel",
      "intensity": 1.2
    }
  }
}
```

| Key | Required | Meaning |
|:--|:--|:--|
| `select` | yes | The assets held to the standard: `asset_type`, `all`, `any` and `exclude`, as in the grouped capacity constraints. At least one field is required. |
| `commodity` | yes | The commodity whose output is counted, sub-commodities included. CO₂ commodities are rejected. |
| `intensity` | yes | Tonnes of CO₂ per unit of the commodity, finite and non-negative. |
| `price_unmet_policy` | no | Cost per tonne of CO₂ above the standard. Without it, the standard is hard. |

Unknown keys, invalid values, an empty object and a Boolean payload raise. Standards are configured at
system scope only. Each period has its own `constraints` block, so a standard can change from period
to period.

## Selected assets, outputs and emissions

- **Selection.** `select` chooses the assets; `commodity` only chooses which of their outputs count.
  Every selected asset must produce the commodity, or the build raises. A standard whose selector
  matches no asset is skipped with a warning.
- **Outputs.** An output is a one-way edge from one of the asset's transformations to a node. The
  standard counts the flow on the outputs of its commodity or of a sub-commodity. CO₂ flows are never
  outputs.
- **Emissions.** The emissions of an asset are the flows on its `CO2` edges that touch a node,
  `CO2Captured` excluded. A flow into a node counts positive and a flow drawn from a node counts
  negative, so a BECCS plant counts its net emissions and can lower the average. Only direct
  emissions count: upstream emissions of the asset's inputs are not added.

## [Multi-product assets](@id user_carbon_intensity_shares)

The share ``\alpha`` of an asset's emissions charged to a standard is:

1. ``\alpha = 1`` when the asset has no intensity shares and all its outputs are of the standard's
   commodity;
2. the sum of the intensity shares on its outputs of the commodity, when shares are set. Every output
   then needs a share, and the shares must sum to at most 1.

A selected asset with outputs of several commodities and no shares raises. Shares are not derived from
the balance equations.

Shares are part of the asset input, next to its emission rate. They are written as
`<prefix>_intensity_share` keys in the `transforms` block, or at the top level of the asset like
`emission_rate`:

```json
"transforms": {
  "emission_rate": 0.2,
  "fuel_consumption": 1.8,
  "elec_cogen_rate": 0.1,
  "steam_intensity_share": 0.7,
  "elec_intensity_share": 0.3
}
```

| Asset | Prefixes |
|:--|:--|
| `ThermalSteam` | `steam`, `elec` |
| `BlastFurnaceBasicOxygenFurnace` | `crudesteel`, `elec` |
| `BECCSLiquidFuels` | `gasoline`, `jetfuel`, `diesel`, `elec_production` |
| `SyntheticLiquidFuels` | `gasoline`, `jetfuel`, `diesel` |
| `ConstrainedFossilLiquidFuels` | `gasoline`, `jetfuel`, `diesel` |

A prefix that names no output of the asset raises. On any other asset, a share is set in the
`constraints` block of the output edge:

```json
"constraints": { "CarbonIntensityConstraint": { "share": 0.3 } }
```

An edge with a share from both places raises.

## Formulation

For each standard and subperiod ``w``:

```math
\begin{aligned}
    \sum_{t \in w} W_w \sum_{a \in A} \Big( \alpha_a \sum_{e \in E_a} \sigma_e\, \text{flow}(e, t)
        - I \sum_{q \in Q_a} \text{flow}(q, t) \Big) - W_w s_w \leq B_w
\end{aligned}
```

and over the period

```math
\sum_w B_w - s = 0
```

``A`` are the selected assets, ``Q_a`` an asset's outputs of the commodity, ``E_a`` its CO₂ edges
(``\sigma_e = +1`` into a node, ``-1`` drawn from one), ``\alpha_a`` its share, ``I`` the standard and
``W_w`` the subperiod weight. The budgets ``B_w`` are free, so emissions above the standard in one
subperiod are offset in another.

With a `price_unmet_policy`, one slack of the pair exists and is charged at that price in the
objective. Outside Benders it is the period slack ``s \geq 0``. Under Benders the budgets are linking
variables, the period row is in the planning problem and the slack moves to the subperiod rows,
``s_w \geq 0``. A hard standard has no slack; under Benders,
`IncludeSubproblemSlacksAutomatically` relaxes its subperiod rows like those of the other policies.

The price of a standard is the dual of its period row, in currency per tonne of CO₂.

## Outputs

`carbon_intensity.csv` has one row per standard, with its emissions, output, realised intensity, slack
and price; see [Carbon Intensity Output](@ref manual-outputs-carbon_intensity). The slack cost is
reported in the cost breakdown as `UnmetPolicyPenalty` for zone `system` and type
`CarbonIntensityConstraint`.

## Reference

```@docs
MacroEnergy.CarbonIntensityConstraint
MacroEnergy.CarbonIntensityConstraintConfig
MacroEnergy.CarbonIntensityStandard
MacroEnergy.CarbonIntensityShare
MacroEnergy.add_intensity_shares!
MacroEnergy.carbon_intensity_members
MacroEnergy.carbon_intensity_share
MacroEnergy.add_linking_variables!(::MacroEnergy.CarbonIntensityConstraint, ::MacroEnergy.System, ::Model)
MacroEnergy.planning_model!(::MacroEnergy.CarbonIntensityConstraint, ::MacroEnergy.System, ::Model)
MacroEnergy.add_model_constraint!(::MacroEnergy.CarbonIntensityConstraint, ::MacroEnergy.System, ::Model)
MacroEnergy.carbon_intensity_results
MacroEnergy.write_carbon_intensity
```
