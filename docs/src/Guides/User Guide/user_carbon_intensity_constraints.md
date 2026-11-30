# [Carbon Intensity Standards](@id user_carbon_intensity)

A carbon intensity standard bounds the CO₂ emitted per unit of a commodity produced in a zone. For
example, the electricity produced in a location may emit at most 0.35 t/MWh on average over the
period, or the crude steel produced in the whole system at most 1.2 t/t. A standard is defined by a
commodity (or a sub-commodity) and a zone, not by asset type: every asset that produces the commodity
in the zone is counted. An asset that produces two commodities, such as a CHP plant, counts in both
standards, each with its share of the asset's emissions.

Standards are configured with a `CarbonIntensityConstraint` in a `constraints` block, and they only
exist when such a block configures them.

## Configuration

The same payload is accepted in the `constraints` block of a period in `system_data.json` and in an
entry of `locations.json`:

```json
"CarbonIntensityConstraint": {
  "standards": {
    "power": {
      "commodity": "Electricity",
      "intensity": 0.35,
      "locations": ["IT"],
      "per_asset": false,
      "price_unmet_policy": 200.0,
      "exclude_asset_types": ["DownstreamEmissions"]
    },
    "steel": { "commodity": "CrudeSteel", "intensity": 1.2 }
  },
  "allocation": {
    "BlastFurnaceBasicOxygenFurnace": { "CrudeSteel": 0.95, "Electricity": 0.05 }
  }
}
```

| Key | Required | Meaning |
|:--|:--|:--|
| `commodity` | yes | Commodity name, a sub-commodity included. A standard on a commodity also covers its sub-commodities. CO₂ commodities are rejected. |
| `intensity` | yes | Tonnes of CO₂ per unit of the commodity (MWh or t), finite and non-negative. |
| `locations` | no | System scope only: the locations pooled into the zone. Without it, the zone is the whole system. |
| `per_asset` | no | `false` (default): one row for all producers in the zone, which then trade inside the pool. `true`: every producer meets the standard on its own. |
| `price_unmet_policy` | no | Penalty in currency per tonne of CO₂ above the standard. Without it, the standard is hard. |
| `exclude_asset_types` | no | Asset types that never count as producers. |

`allocation` maps an asset type to the shares of its emissions charged to each of its products (see
[Allocation](@ref user_carbon_intensity_allocation)). Shares lie in [0, 1] and sum to at most 1.

At location scope (`locations.json`) the zone is that location, and `locations` raises. Unknown keys,
invalid values, an empty `standards` object or a Boolean payload raise. So does a
`CarbonIntensityConstraint` in a node's `constraints`, when the model is built.

Each period has its own `constraints` block, so intensities can change from period to period.

## Producers and emissions

- **Producers.** An asset produces commodity ``C`` in the zone when one of its one-way edges of
  ``C`` (or a sub-commodity) runs from one of its transformations to a node located in the zone.
  Its output is the flow on those edges. The location is that of the edge, or else of its end node.
  The following never count:
  - transmission (node-to-node edges);
  - storage-output assets: `Battery`, `GasStorage`, `HydroRes` and other assets whose output leaves a
    storage, so hydro output does not count;
  - assets that only consume ``C``.

  An asset whose ``C`` edges end both inside and outside the zone raises.
- **Emissions.** An asset's emissions are the flows on all its edges of `CO2` that touch a node,
  excluding `CO2Captured`. A flow into the node counts positive, a flow drawn from the node counts
  negative. The edge names do not matter (`co2_edge`, `co2_emission_edge`, `co2_emissions_edge`).
  A BECCS plant therefore counts its net emissions, `co2_emission_edge − co2_edge`, and can lower a
  pool's intensity. Startup fuel is already in the CO₂ edge flow.
- **Only direct emissions count.** CO₂ that an asset sends to another node for capture elsewhere is
  still its own emission, and upstream (life-cycle) emissions of its inputs are not added. The
  standard counts production in the zone, so imports over transmission are not counted.

## [Allocation](@id user_carbon_intensity_allocation)

The share ``\alpha`` of an asset's emissions charged to a standard on ``C`` is set as follows.

1. **An `allocation` entry matches the asset's type.** ``\alpha`` is the sum of the entry's shares
   whose commodity is ``C`` or a sub-commodity of ``C`` (method `input`). The entry overrides any
   other share. An entry that names a commodity the asset does not produce raises, as does one
   without a share for ``C``. Two entries matching one asset also raise.
2. **Every product of the asset is of commodity ``C``.** Then ``\alpha = 1`` (method `single`).
3. **Otherwise ``\alpha`` is the asset's energy share** (method `energy`):
   - The balance equations of the transformation that makes the products fix every flow up to a common
     factor, so they fix the ratio of the products.
   - ``\alpha`` is the share of ``C`` in the total output energy. For `ThermalSteam`, which makes
     1/`fuel_consumption` MWh of steam and `elec_cogen_rate` MWh of electricity per MWh of fuel:

     ```math
     \alpha_{\text{elec}} = \frac{\text{elec\_cogen\_rate}}{\text{elec\_cogen\_rate} + 1 / \text{fuel\_consumption}}
     ```
   - The shares are read from the equality balances of the built model, so startup fuel does not
     change them.

   The build raises and asks for an `allocation` entry when:
   - the products are not all measured in MWh, e.g. steel in tonnes and electricity in MWh;
   - the balances leave the product ratio free;
   - the products leave more than one transformation.

The shares used are written to `carbon_intensity_assets.csv`.

## Formulation

For each standard and pool (all producers in the zone, or each producer with `per_asset`) and each
subperiod ``w`` with weight ``W_w``:

```math
\begin{aligned}
    x_w = \sum_{t \in w} W_w \sum_{a} \Big( \alpha_a \sum_{e \in E_a} \sigma_e\, \text{flow}(e, t)
        - I \sum_{q \in Q_a} \text{flow}(q, t) \Big) &\leq B_w \\
    \sum_w B_w &\leq s
\end{aligned}
```

- ``Q_a`` are the producer's output edges of ``C``, ``E_a`` its CO₂ edges (``\sigma_e = \pm 1``) and
  ``I`` the standard.
- The budgets ``B_w`` are free. The standard holds over the period, so one subperiod may exceed it while
  another makes up for it.
- The slack ``s \geq 0`` costs `price_unmet_policy` per tonne, and is 0 without a price.
- Under Benders the budgets are planning variables summing to 0. Each subperiod row then carries its
  own priced slack ``W_w s_w``, so a subproblem stays feasible. Without a price, the rows are relaxed
  by `IncludeSubproblemSlacksAutomatically` like the node policy constraints.
- The price of the standard in currency per tonne is ``-S \cdot \text{dual} / (\text{df} \cdot
  \text{opexmult})`` of the period row, as for `co2_cap_duals.csv`.

## Outputs

`carbon_intensity.csv` reports each pool's charged emissions, output, realised intensity, slack and
price. `carbon_intensity_assets.csv` reports each producer's emissions, charged emissions, output and
share. See [Carbon Intensity Output](@ref manual-outputs-carbon_intensity). The slack penalty appears
in the cost breakdown as `UnmetPolicyPenalty` under the type `CarbonIntensityConstraint`.

## Reference

```@docs
MacroEnergy.CarbonIntensityConstraint
MacroEnergy.CarbonIntensityConstraintConfig
MacroEnergy.CarbonIntensityStandard
MacroEnergy.CarbonIntensityProducer
MacroEnergy.add_model_constraint!(ct::CarbonIntensityConstraint, system::MacroEnergy.System, model::Model)
MacroEnergy.add_model_constraint!(ct::CarbonIntensityConstraint, location::MacroEnergy.Location, model::Model)
MacroEnergy.carbon_intensity_constraints
MacroEnergy.carbon_intensity_zone
MacroEnergy.carbon_intensity_producers
MacroEnergy.carbon_intensity_pools
MacroEnergy.carbon_intensity_share
MacroEnergy.carbon_intensity_energy_share
MacroEnergy.fixed_product_ratio
MacroEnergy.add_carbon_intensity_budgets!
MacroEnergy.add_carbon_intensity_budget_rows!
MacroEnergy.prepare_carbon_intensity_for_benders!
MacroEnergy.carbon_intensity_rows_to_relax
MacroEnergy.carbon_intensity_result_rows
MacroEnergy.collect_carbon_intensity_rows
MacroEnergy.carbon_intensity_slack_costs
MacroEnergy.write_carbon_intensity
```
