module TestCarbonIntensity

using Test
using JuMP
using HiGHS
using JSON3
using CSV
using DataFrames
using OrderedCollections
using MacroEnergy

include("asset_tests/asset_test_utilities.jl")
using .AssetTestUtilities

import MacroEnergy:
    BECCSElectricity,
    BalanceConstraint,
    BalanceData,
    Battery,
    Biomass,
    BlastFurnaceBasicOxygenFurnace,
    CO2,
    CO2Captured,
    CarbonIntensityConstraint,
    Coal,
    CrudeSteel,
    Electricity,
    Electrolyzer,
    Hydrogen,
    IronOre,
    Location,
    NaturalGas,
    Node,
    SteelScrap,
    Steam,
    ThermalPower,
    ThermalSteam,
    TimeData,
    TransmissionLink,
    VRE,
    asset_emission_edges,
    carbon_intensity_constraints,
    carbon_intensity_producers,
    commodity_types,
    configure_constraint!,
    flow,
    id,
    load_commodities,
    make,
    validate_required_constraint_configs!,
    write_carbon_intensity

load_commodities(
    Any[Dict{Symbol,Any}(:name => "CITestElectricityGreen", :acts_like => "Electricity")],
    "";
    write_subcommodities = false,
)
const GREEN = commodity_types()[:CITestElectricityGreen]

# Two subperiods of two hours, weighted 1 and 3: 80 MWh a period at 10 MW.
const WEIGHTS = Dict(1 => 1.0, 2 => 3.0)
const DEMAND = fill(10.0, 4)
const Q = 80.0

timedata(::Type{C}) where {C} = TimeData{C}(;
    time_interval = 1:1:4, hours_per_timestep = 1, period_index = 1,
    subperiods = [1:1:2, 3:1:4], subperiod_indices = [1, 2], subperiod_weights = copy(WEIGHTS),
    subperiod_map = Dict(1 => 1, 2 => 2), total_hours_modeled = 8,
)

function make_system(commodities)
    system = MacroEnergy.empty_system(@__DIR__)
    system.settings = MacroEnergy.default_settings()
    for C in commodities
        system.time_data[Symbol(nameof(C))] = timedata(C)
    end
    return system
end

# `scale!` rescales node demand in place, so each node gets its own copy.
demand_node(::Type{C}, node_id, td; location = missing, demand = DEMAND) where {C} = Node{C}(;
    id = node_id, location, timedata = td, constraints = [BalanceConstraint()],
    balance_data = Dict(:demand => BalanceData()), demand = copy(demand),
)

free_node(::Type{C}, node_id, td; location = missing) where {C} =
    Node{C}(; id = node_id, location, timedata = td, balance_data = Dict(:exogenous => BalanceData()))

# Fuel costs 2 per MWh of electricity at fuel_consumption 2; intensity = 2 × emission_rate.
thermal(system, asset_id, emission_rate; vom = 0.0, availability = ones(4), node = :elec_A) = make(ThermalPower, Dict{Symbol,Any}(
    :id => asset_id, :timedata => "Electricity", :fuel_commodity => "NaturalGas", :co2_sink => :co2_sink,
    :can_expand => false, :can_retire => false, :existing_capacity => 100.0, :fuel_consumption => 2.0,
    :emission_rate => emission_rate, :elec_variable_om_cost => vom, :elec_availability => availability,
    :fuel_start_vertex => :gas, :elec_end_vertex => node,
), system)

# A clean but dearer plant at 0.3 t/MWh (cost 7) and a cheap one at 0.5 t/MWh (cost 2), both at location A.
function power_system(; low_availability = ones(4), locations = (:A,))
    system = make_system([Electricity, NaturalGas, CO2])
    td = system.time_data
    push_locations!(system,
        make_supply_node(NaturalGas, :gas, td[:NaturalGas], fill(1.0, 4)),
        free_node(CO2, :co2_sink, td[:CO2]),
        demand_node(Electricity, :elec_A, td[:Electricity]; location = :A),
    )
    push!(system.assets, thermal(system, :gas_low, 0.15; vom = 5.0, availability = low_availability))
    push!(system.assets, thermal(system, :gas_high, 0.25))
    append!(system.locations, [Location(; id = l, system) for l in locations])
    return system
end

standard(; commodity = "Electricity", intensity = 0.4, kwargs...) =
    Dict{Symbol,Any}(:commodity => commodity, :intensity => intensity, kwargs...)

function raw_config(standards...; allocation = nothing)
    raw = Dict{Symbol,Any}(:standards => Dict{Symbol,Any}(standards...))
    isnothing(allocation) || (raw[:allocation] = allocation)
    return raw
end

# `scope = :system` puts the constraint on the system; a location id attaches it to that `Location`.
function with_standards!(system, standards...; scope = :system, allocation = nothing)
    ct = CarbonIntensityConstraint()
    configure_constraint!(ct, raw_config(standards...; allocation))
    if scope === :system
        push!(system.constraints, ct)
    else
        location = only(l for l in system.locations if l isa Location && id(l) == scope)
        push!(location.constraints, ct)
    end
    return ct
end

asset(system, asset_id) = only(a for a in system.assets if id(a) == asset_id)
weighted(e) = sum(WEIGHTS[t <= 2 ? 1 : 2] * value(flow(e, t)) for t in 1:4)

function results(system; scaling = 1.0)
    mktempdir() do dir
        write_carbon_intensity(dir, system, scaling, 1.0)
        (pools = CSV.read(joinpath(dir, "carbon_intensity.csv"), DataFrame),
         assets = CSV.read(joinpath(dir, "carbon_intensity_assets.csv"), DataFrame))
    end
end

########################## Input ##########################

function test_parsing()
    @testset "parsing" begin
        bad(raw) = @test_throws ArgumentError configure_constraint!(CarbonIntensityConstraint(), raw)
        bad(Dict{Symbol,Any}(:standards => Dict{Symbol,Any}()))
        bad(Dict{Symbol,Any}(:standards => Dict{Symbol,Any}(:s => standard()), :extra => 1))
        bad(raw_config(:s => merge(standard(), Dict{Symbol,Any}(:unknown => 1))))
        bad(raw_config(:s => Dict{Symbol,Any}(:intensity => 0.4)))
        bad(raw_config(:s => standard(; commodity = "CO2")))
        bad(raw_config(:s => standard(; commodity = "CO2Captured")))
        bad(raw_config(:s => standard(; commodity = "NotACommodity")))
        for intensity in (-0.1, NaN, Inf, "0.4", true)
            bad(raw_config(:s => standard(; intensity)))
        end
        bad(raw_config(:s => standard(; per_asset = "yes")))
        bad(raw_config(:s => standard(; price_unmet_policy = -1.0)))
        bad(raw_config(:s => standard(; locations = String[])))
        bad(raw_config(:s => standard(; locations = ["A", "A"])))
        bad(raw_config(:s => standard(; exclude_asset_types = ["NotAnAsset"])))
        bad(raw_config(:s => standard(); allocation = Dict(:ThermalSteam => Dict(:Steam => 0.7, :Electricity => 0.4))))
        bad(raw_config(:s => standard(); allocation = Dict(:ThermalSteam => Dict(:Steam => 1.5))))
        bad(raw_config(:s => standard(); allocation = Dict(:NotAnAsset => Dict(:Steam => 0.5))))
        bad(raw_config(:s => standard(); allocation = Dict(:ThermalSteam => Dict(:CO2 => 0.5))))

        ct = CarbonIntensityConstraint()
        configure_constraint!(ct, raw_config(:power => standard(; locations = ["A"], per_asset = true, price_unmet_policy = 10),
            :heat => standard(; commodity = "Heat", intensity = 0.2); allocation = Dict(:ThermalSteam => Dict(:Steam => 0.9))))
        power = only(s for s in ct.config.standards if s.name == :power)
        @test power.locations == [:A] && power.per_asset && power.price_unmet_policy == 10.0
        @test only(s for s in ct.config.standards if s.name == :heat).price_unmet_policy === nothing
        @test ct.config.allocation[:ThermalSteam][:Steam] == 0.9

        # A Boolean payload carries no standard.
        @test_throws ArgumentError validate_required_constraint_configs!([CarbonIntensityConstraint()], "system scope")

        # A standard at location scope has its zone already.
        system = power_system()
        with_standards!(system, :s => standard(; locations = ["A"]); scope = :A)
        @test_throws ErrorException build_test_model(system)
    end
    return nothing
end

########################## Producers ##########################

function test_producers()
    @testset "producers" begin
        system = power_system(; locations = (:A, :B))
        td = system.time_data
        system.time_data[:Hydrogen] = timedata(Hydrogen)
        system.time_data[:CITestElectricityGreen] = timedata(GREEN)
        push_locations!(system,
            demand_node(Electricity, :elec_B, td[:Electricity]; location = :B),
            demand_node(Hydrogen, :h2_A, td[:Hydrogen]; location = :A),
            demand_node(GREEN, :green_A, td[:CITestElectricityGreen]; location = :A),
        )
        push!(system.assets, make(VRE, Dict{Symbol,Any}(:id => :solar_B, :can_expand => false, :can_retire => false,
            :existing_capacity => 10.0, :availability => ones(4), :end_vertex => :elec_B), system))
        push!(system.assets, make(VRE, Dict{Symbol,Any}(:id => :green_solar, :can_expand => false, :can_retire => false,
            :existing_capacity => 10.0, :availability => ones(4), :end_vertex => :green_A, :elec_commodity => "CITestElectricityGreen"), system))
        push!(system.assets, make(Electrolyzer, Dict{Symbol,Any}(:id => :elz, :can_expand => false, :can_retire => false,
            :existing_capacity => 10.0, :efficiency_rate => 0.5, :elec_start_vertex => :elec_A, :h2_end_vertex => :h2_A), system))
        push!(system.assets, make(Battery, Dict{Symbol,Any}(:id => :bat_A, :location => :A,
            :storage_can_expand => false, :storage_can_retire => false, :discharge_can_expand => false,
            :discharge_can_retire => false, :charge_can_expand => false, :charge_can_retire => false,
            :storage_existing_capacity => 10.0, :discharge_existing_capacity => 10.0, :charge_existing_capacity => 10.0,
            :charge_efficiency => 1.0, :discharge_efficiency => 1.0, :charge_start_vertex => :elec_A, :discharge_end_vertex => :elec_A), system))
        push!(system.assets, make(TransmissionLink, Dict{Symbol,Any}(:id => :link_BA, :commodity => "Electricity",
            :transmission_origin => "elec_B", :transmission_dest => "elec_A", :can_expand => false, :can_retire => false,
            :existing_capacity => 10.0), system))

        ct = with_standards!(system,
            :all => standard(), :located => standard(; locations = ["A"]), :no_vre => standard(; exclude_asset_types = ["VRE"]),
            :green => standard(; commodity = "CITestElectricityGreen"), :h2 => standard(; commodity = "Hydrogen", intensity = 0.0))
        producers(name) = [id(p.asset) for p in carbon_intensity_producers(system, only(s for s in ct.config.standards if s.name == name), nothing)]
        # Batteries, links and consumers of electricity never produce it; a parent commodity covers its sub-commodities.
        @test producers(:all) == [:gas_low, :gas_high, :solar_B, :green_solar]
        @test producers(:located) == [:gas_low, :gas_high, :green_solar]
        @test producers(:no_vre) == [:gas_low, :gas_high]
        @test producers(:green) == [:green_solar]
        @test producers(:h2) == [:elz]

        # The CO2 sink has no location, yet a located standard still counts the emissions.
        low = only(p for p in carbon_intensity_producers(system, only(s for s in ct.config.standards if s.name == :located), nothing) if id(p.asset) == :gas_low)
        @test [(id(e), s) for (e, s) in low.emission_edges] == [(id(asset(system, :gas_low).co2_edge), 1.0)]
    end
    return nothing
end

########################## Formulation ##########################

function test_annual_netting()
    @testset "annual netting and price" begin
        # Without the clean plant in subperiod 1, that subperiod runs at 0.5 t/MWh; subperiod 2 makes up for it.
        solve(intensity; price = nothing) = begin
            system = power_system(; low_availability = [0.0, 0.0, 1.0, 1.0])
            s = isnothing(price) ? standard(; intensity) : standard(; intensity, price_unmet_policy = price)
            with_standards!(system, :power => s)
            model = build_test_model(system)
            (; system, model, low = asset(system, :gas_low), high = asset(system, :gas_high))
        end

        r = solve(0.4)
        E = weighted(r.low.co2_edge) + weighted(r.high.co2_edge)
        @test weighted(r.low.elec_edge) + weighted(r.high.elec_edge) ≈ Q
        @test E ≈ 0.4 * Q atol = 1e-6
        @test value(flow(r.high.co2_edge, 1)) / value(flow(r.high.elec_edge, 1)) ≈ 0.5
        @test weighted(r.low.elec_edge) ≈ 40.0 atol = 1e-6
        out = results(r.system)
        row = only(eachrow(out.pools))
        @test row.scope == "system" && row.standard == "power" && row.commodity == "Electricity" && ismissing(row.asset)
        @test row.emissions ≈ E atol = 1e-6
        @test row.output ≈ Q atol = 1e-6
        @test row.realised_intensity ≈ 0.4 atol = 1e-8
        @test ismissing(row.slack)
        # A tonne more allowance moves 5 MWh from the clean plant (cost 7) to the cheap one (cost 2).
        @test row.price ≈ 25.0 rtol = 1e-6
        relaxed = solve(0.4 + 1e-3)
        @test (objective_value(r.model) - objective_value(relaxed.model)) / (1e-3 * Q) ≈ row.price rtol = 1e-4

        loose = results(solve(0.6).system)
        @test only(loose.pools.price) ≈ 0.0 atol = 1e-9
        @test only(loose.pools.realised_intensity) ≈ 0.5 atol = 1e-8

        # A price below the abatement cost buys slack instead; above it, nothing changes.
        cheap = solve(0.4; price = 10.0)
        row = only(eachrow(results(cheap.system).pools))
        @test row.slack ≈ 0.5 * Q - 0.4 * Q atol = 1e-6
        @test row.price ≈ 10.0 rtol = 1e-6
        @test objective_value(cheap.model) ≈ 2.0 * Q + 10.0 * row.slack rtol = 1e-8
        dear = results(solve(0.4; price = 40.0).system)
        @test only(dear.pools.slack) ≈ 0.0 atol = 1e-6
        @test only(dear.pools.price) ≈ 25.0 rtol = 1e-6
    end
    return nothing
end

function test_pooling_and_scope()
    @testset "pooled, per asset, location scope" begin
        system = power_system()
        with_standards!(system, :power => standard())
        build_test_model(system)
        low, high = asset(system, :gas_low), asset(system, :gas_high)
        @test weighted(low.elec_edge) ≈ 40.0 atol = 1e-6
        @test weighted(high.elec_edge) ≈ 40.0 atol = 1e-6

        system = power_system()
        with_standards!(system, :power => standard(; per_asset = true))
        build_test_model(system)
        @test weighted(asset(system, :gas_high).elec_edge) ≈ 0.0 atol = 1e-6
        out = results(system)
        @test Set(out.pools.asset) == Set(["gas_low", "gas_high"])
        @test only(out.pools.price[out.pools.asset .== "gas_low"]) ≈ 0.0 atol = 1e-9
        # Running the 0.5 t/MWh plant needs 0.1 t of allowance per MWh to save 5.
        @test only(out.pools.price[out.pools.asset .== "gas_high"]) ≈ 50.0 rtol = 1e-6

        # Location scope and `locations` at system scope are the same pool; a standard elsewhere binds nothing.
        objective(scope, s) = (system = power_system(; locations = (:A, :B)); with_standards!(system, :power => s; scope); objective_value(build_test_model(system)))
        at_location = objective(:A, standard())
        @test at_location ≈ objective(:system, standard(; locations = ["A"])) rtol = 1e-9
        @test at_location > objective(:B, standard()) + 1.0
        @test_throws ErrorException objective(:system, standard(; locations = ["C"]))

        # Budgets are linking variables named by scope, standard and pool.
        system = power_system()
        ct = with_standards!(system, :power => standard(; per_asset = true))
        model = build_test_model(system)
        @test name(ct.budgets[(:power, :gas_high)][2]) == "vCarbonIntensity_Budget_system_power_gas_high_period1[2]"

        # On a node it raises before the node's policy budgets are built.
        system = power_system()
        ct = CarbonIntensityConstraint()
        configure_constraint!(ct, raw_config(:power => standard()))
        push!(only(n for n in system.locations if n isa Node && id(n) == :elec_A).constraints, ct)
        @test_throws "cannot be attached to node elec_A" build_test_model(system)
    end
    return nothing
end

function test_beccs()
    @testset "net emissions of a removal" begin
        system = power_system()
        td = system.time_data
        for C in (Biomass, CO2Captured)
            system.time_data[Symbol(nameof(C))] = timedata(C)
        end
        push_locations!(system,
            make_supply_node(Biomass, :biomass, td[:Biomass], fill(1.0, 4)),
            make_supply_node(CO2, :atmosphere, td[:CO2], fill(0.0, 4)),
            free_node(CO2Captured, :co2_stored, td[:CO2Captured]),
        )
        # Per MWh: 2 t biomass at cost 2, 0.2 t drawn from the atmosphere, 0.1 t emitted, 0.1 t captured: net -0.1 t.
        beccs = make(BECCSElectricity, Dict{Symbol,Any}(
            :id => :beccs, :timedata => "Biomass", :can_expand => false, :can_retire => false, :existing_capacity => 2.0,
            :electricity_production => 0.5, :co2_content => 0.1, :emission_rate => 0.05, :capture_rate => 0.05,
            :biomass_start_vertex => :biomass, :co2_start_vertex => :atmosphere, :elec_end_vertex => :elec_A,
            :co2_emission_end_vertex => :co2_sink, :co2_captured_end_vertex => :co2_stored,
        ), system)
        push!(system.assets, beccs)
        @test Dict(id(e) => s for (e, s) in asset_emission_edges(beccs)) ==
              Dict(id(beccs.co2_edge) => -1.0, id(beccs.co2_emission_edge) => 1.0)

        with_standards!(system, :power => standard(; intensity = 0.3))
        build_test_model(system)
        B = weighted(beccs.elec_edge)
        E = weighted(beccs.co2_emission_edge) - weighted(beccs.co2_edge) +
            weighted(asset(system, :gas_low).co2_edge) + weighted(asset(system, :gas_high).co2_edge)
        @test B > 1.0
        @test E ≈ 0.3 * Q atol = 1e-6
        row = only(eachrow(results(system).pools))
        @test row.emissions ≈ E atol = 1e-6
    end
    return nothing
end

########################## Allocation ##########################

function steam_system(; elec_standard = true, allocation = nothing)
    system = make_system([Steam, NaturalGas, Electricity, CO2])
    td = system.time_data
    push_locations!(system,
        make_supply_node(NaturalGas, :gas, td[:NaturalGas], fill(2.0, 4)),
        demand_node(Steam, :steam_sink, td[:Steam]),
        free_node(Electricity, :elec_sink, td[:Electricity]),
        free_node(CO2, :co2_sink, td[:CO2]),
    )
    push!(system.assets, make(ThermalSteam, Dict{Symbol,Any}(
        :id => :steam, :timedata => "Steam", :fuel_commodity => "NaturalGas", :co2_sink => :co2_sink,
        :can_expand => false, :can_retire => false, :existing_capacity => 100.0,
        :fuel_consumption => 2.0, :emission_rate => 0.1, :elec_cogen_rate => 0.05,
        :fuel_start_vertex => :gas, :steam_end_vertex => :steam_sink, :elec_end_vertex => :elec_sink,
    ), system))
    standards = Any[:steam => standard(; commodity = "Steam", intensity = 1.0)]
    elec_standard && push!(standards, :power => standard(; intensity = 10.0))
    ct = with_standards!(system, standards...; allocation)
    return system, ct
end

function test_allocation()
    @testset "allocation" begin
        # Per unit of fuel: 0.5 steam and 0.05 electricity, so electricity takes 0.05 / 0.55 of the emissions.
        system, ct = steam_system()
        build_test_model(system)
        elec_share = 0.05 / (0.05 + 1 / 2.0)
        @test ct.shares[(:power, :steam)] == (:energy, elec_share)
        @test ct.shares[(:steam, :steam)] == (:energy, 1 - elec_share)
        assets = results(system).assets
        @test sum(assets.emissions_charged) ≈ only(unique(assets.emissions_total)) rtol = 1e-9
        @test all(assets.emissions_total .≈ 0.1 * 2.0 * Q)

        system, ct = steam_system(; allocation = Dict(:ThermalSteam => Dict(:Steam => 0.7, :Electricity => 0.3)))
        build_test_model(system)
        @test ct.shares[(:power, :steam)] == (:input, 0.3)
        @test ct.shares[(:steam, :steam)] == (:input, 0.7)

        # An entry that skips the standard's commodity, or names a product the asset lacks, is an error.
        system, _ = steam_system(; allocation = Dict(:ThermalSteam => Dict(:Steam => 0.7)))
        @test_throws ErrorException build_test_model(system)
        system, _ = steam_system(; allocation = Dict(:ThermalSteam => Dict(:Steam => 0.7, :Heat => 0.3)))
        @test_throws ErrorException build_test_model(system)

        # Steel in tonnes and electricity in MWh have no energy shares.
        bfbof(allocation) = begin
            system = make_system([IronOre, SteelScrap, Coal, NaturalGas, CrudeSteel, Electricity, CO2])
            td = system.time_data
            push_locations!(system,
                make_supply_node(IronOre, :ore, td[:IronOre], fill(1.0, 4)),
                make_supply_node(SteelScrap, :scrap, td[:SteelScrap], fill(1.0, 4)),
                make_supply_node(Coal, :metcoal, td[:Coal], fill(1.0, 4)),
                make_supply_node(Coal, :thermalcoal, td[:Coal], fill(1.0, 4)),
                make_supply_node(NaturalGas, :gas, td[:NaturalGas], fill(1.0, 4)),
                demand_node(CrudeSteel, :steel_sink, td[:CrudeSteel]; demand = fill(1.0, 4)),
                free_node(Electricity, :elec_sink, td[:Electricity]),
                free_node(CO2, :co2_sink, td[:CO2]),
            )
            push!(system.assets, make(BlastFurnaceBasicOxygenFurnace, Dict{Symbol,Any}(
                :id => :bfbof, :timedata => "CrudeSteel", :can_expand => false, :can_retire => false, :existing_capacity => 10.0,
                :ironore_consumption => 1.0, :steelscrap_consumption => 0.2, :metcoal_consumption => 0.3,
                :thermalcoal_consumption => 0.4, :natgas_consumption => 0.5, :electricity_production => 0.1,
                :emission_rate => 0.6, :co2_sink => :co2_sink, :ironore_start_vertex => :ore, :steelscrap_start_vertex => :scrap,
                :metcoal_start_vertex => :metcoal, :thermalcoal_start_vertex => :thermalcoal, :natgas_start_vertex => :gas,
                :crudesteel_end_vertex => :steel_sink, :elec_end_vertex => :elec_sink,
            ), system))
            ct = with_standards!(system, :steel => standard(; commodity = "CrudeSteel", intensity = 2.0); allocation)
            (system, ct)
        end
        system, _ = bfbof(nothing)
        err = try
            build_test_model(system)
            nothing
        catch e
            e
        end
        @test err isa ErrorException && occursin("allocation", err.msg) && occursin("MWh", err.msg)
        system, ct = bfbof(Dict(:BlastFurnaceBasicOxygenFurnace => Dict(:CrudeSteel => 0.95, :Electricity => 0.05)))
        build_test_model(system)
        @test ct.shares[(:steel, :bfbof)] == (:input, 0.95)
    end
    return nothing
end

########################## Scaling and Benders pieces ##########################

function test_scaling_and_benders_rows()
    @testset "parameter scaling and the Benders form" begin
        solve(S; price = nothing) = begin
            system = power_system(; low_availability = [0.0, 0.0, 1.0, 1.0])
            s = isnothing(price) ? standard() : standard(; price_unmet_policy = price)
            with_standards!(system, :power => s)
            S == 1.0 || MacroEnergy.scale!(system, S)
            model = build_test_model(system)
            (; model, out = results(system; scaling = S))
        end
        for price in (nothing, 10.0)
            a, b = solve(1.0; price), solve(100.0; price)
            @test objective_value(a.model) ≈ objective_value(b.model) * 100.0^2 rtol = 1e-8
            for col in (:emissions, :output, :price)
                @test a.out.pools[!, col] ≈ b.out.pools[!, col] rtol = 1e-6
            end
            @test isequal(ismissing.(a.out.pools.slack), ismissing.(b.out.pools.slack))
        end

        # Outside Benders the priced slack is one variable on the period row.
        system = power_system(; low_availability = [0.0, 0.0, 1.0, 1.0])
        ct = with_standards!(system, :power => standard(; price_unmet_policy = 10.0))
        build_test_model(system)
        @test ct.slacks[(:power, :pool)] isa VariableRef
        @test name(ct.slacks[(:power, :pool)]) == "vCarbonIntensity_Slack_system_power_period1"

        # The Benders form puts the priced slack on each subperiod row; the optimum is the same.
        system = power_system(; low_availability = [0.0, 0.0, 1.0, 1.0])
        ct = with_standards!(system, :power => standard(; price_unmet_policy = 10.0))
        model = build_test_model(system; subperiod_policy_slacks = true)
        @test length(ct.slacks[(:power, :pool)]) == 2
        @test objective_value(model) ≈ objective_value(solve(1.0; price = 10.0).model) rtol = 1e-8
        @test only(results(system).pools.slack) ≈ 0.1 * Q atol = 1e-6

        # Unpriced rows are handed to the Benders subproblem slacks; priced ones are not.
        system = power_system()
        with_standards!(system, :priced => standard(; price_unmet_policy = 10.0), :hard => standard(; intensity = 0.45))
        build_test_model(system)
        @test length(MacroEnergy.carbon_intensity_rows_to_relax(system)) == 2

        # The pool warnings come once per period from the planning problem's period row, not from each subproblem's build.
        system = power_system(; locations = (:A, :B))
        with_standards!(system, :power => standard(); scope = :B)
        model = Model()
        @test_logs MacroEnergy.add_carbon_intensity_budgets!(system, model)
        @test_logs (:warn, r"no producer of Electricity in B") MacroEnergy.add_carbon_intensity_budget_rows!(system, model)

        # Releasing a solved system drops every model reference.
        MacroEnergy.release_model_references!(system)
        ct = only(first.(carbon_intensity_constraints(system)))
        @test ismissing(ct.constraint_ref) && isempty(ct.budgets) && isempty(ct.budget_ref) && isempty(ct.slacks)
    end
    return nothing
end

########################## End-to-end runs on test_small_case ##########################

const SMALL_CASE = joinpath(@__DIR__, "test_small_case")
const BENDERS_SETTINGS = joinpath(@__DIR__, "test_benders", "settings", "benders_settings.json")
const SIMPLEX = ("solver" => "simplex",)
# HiGHS ipx for the Benders runs: with the `run_case` default ipm they are far slower.
const IPX_PLANNING = ("solver" => "ipx", "run_crossover" => "off", "ipm_optimality_tolerance" => 1e-3)
const IPX_SUBPROBLEM = ("solver" => "ipx", "run_crossover" => "on", "ipm_optimality_tolerance" => 1e-3)

function edit_json(f, file::AbstractString)
    data = JSON3.read(read(file, String), Dict{String,Any}; allow_inf = true)
    f(data)
    write_json(file, data)
end

write_json(file::AbstractString, data) = open(io -> JSON3.write(io, data; allow_inf = true), file, "w")

function write_case!(dir; payload = nothing, periods = 1, settings = Dict{String,Any}(), subproblem_slacks = false)
    mkpath(joinpath(dir, "settings"))
    cp(joinpath(SMALL_CASE, "assets"), joinpath(dir, "assets"))
    cp(joinpath(SMALL_CASE, "system"), joinpath(dir, "system"))
    cp(BENDERS_SETTINGS, joinpath(dir, "settings", "benders_settings.json"))
    edit_json(data -> data["IncludeSubproblemSlacksAutomatically"] = subproblem_slacks, joinpath(dir, "settings", "benders_settings.json"))
    write_json(joinpath(dir, "settings", "macro_settings.json"), Dict("ConstraintScaling" => true, "OutputLayout" => "long"))
    write_json(joinpath(dir, "settings", "case_settings.json"), merge(Dict{String,Any}("SolutionAlgorithm" => "Monolithic"), settings))
    system_data = JSON3.read(read(joinpath(SMALL_CASE, "system_data.json"), String), Dict{String,Any})
    period = only(system_data["case"])
    system_data["case"] = [deepcopy(period) for _ in 1:periods]
    for (i, p) in enumerate(system_data["case"])
        isnothing(payload) || (p["constraints"] = Dict("CarbonIntensityConstraint" => payload(i)))
    end
    write_json(joinpath(dir, "system_data.json"), system_data)
    return dir
end

electricity_standard(intensity; price = nothing) = Dict("standards" => Dict("power" => merge(
    Dict{String,Any}("commodity" => "Electricity", "intensity" => intensity),
    isnothing(price) ? Dict{String,Any}() : Dict{String,Any}("price_unmet_policy" => price),
)))

run_quiet(dir; kwargs...) = run_case(dir; log_to_console = false, log_to_file = false, kwargs...)

function find_files(dir, file_name)
    found = String[]
    for (root, _, files) in walkdir(dir), file in files
        file == file_name && push!(found, joinpath(root, file))
    end
    return sort(found)
end

read_csv(file) = CSV.read(file, DataFrame)
results_dir(dir) = dirname(only(find_files(dir, "costs.csv")))
cost_value(df, variable) = only(df.value[df.variable .== variable])
discounted_total(results) = cost_value(read_csv(joinpath(results, "costs.csv")), "DiscountedTotalCost")
by_type(results) = read_csv(joinpath(results, "costs_by_type.csv"))
penalty(results) = (df = by_type(results); sum(df.value[(df.type .== "Total") .& (df.category .== "UnmetPolicyPenalty")]; init = 0.0))

function check_costs(results; rtol = 1e-6)
    df = by_type(results)
    @test only(df.value[(df.type .== "Total") .& (df.category .== "Total")]) ≈ discounted_total(results) rtol = rtol
end

function test_end_to_end()
    @testset "end-to-end" begin
        mktempdir() do tmp
            # A standard far above any plant measures the intensity without binding.
            loose = write_case!(joinpath(tmp, "loose"); payload = _ -> electricity_standard(10.0))
            run_quiet(loose; optimizer_attributes = SIMPLEX)
            pool = read_csv(only(find_files(loose, "carbon_intensity.csv")))
            r0 = only(pool.realised_intensity)
            @test 0 < r0 < 1
            @test only(pool.price) ≈ 0.0 atol = 1e-6
            assets = read_csv(only(find_files(loose, "carbon_intensity_assets.csv")))
            @test all(assets.share_method .== "single")
            loose_cost = discounted_total(results_dir(loose))

            target = 0.8 * r0
            mono = write_case!(joinpath(tmp, "mono"); payload = _ -> electricity_standard(target))
            run_quiet(mono; optimizer_attributes = SIMPLEX)
            pool = read_csv(only(find_files(mono, "carbon_intensity.csv")))
            @test only(pool.realised_intensity) ≈ target rtol = 1e-5
            @test only(pool.price) > 0
            mono_cost = discounted_total(results_dir(mono))
            @test mono_cost > loose_cost * (1 + 1e-6)
            check_costs(results_dir(mono))

            # A penalty below the price buys slack, which the cost breakdown reports.
            price = only(pool.price) / 2
            priced = write_case!(joinpath(tmp, "priced"); payload = _ -> electricity_standard(target; price))
            run_quiet(priced; optimizer_attributes = SIMPLEX)
            ppool = read_csv(only(find_files(priced, "carbon_intensity.csv")))
            @test only(ppool.slack) > 0
            @test only(ppool.price) ≈ price rtol = 1e-5
            @test penalty(results_dir(priced)) ≈ price * only(ppool.slack) rtol = 1e-5
            check_costs(results_dir(priced))
            priced_cost = discounted_total(results_dir(priced))

            benders_settings = Dict{String,Any}("SolutionAlgorithm" => "Benders")
            benders = write_case!(joinpath(tmp, "benders"); payload = _ -> electricity_standard(target; price), settings = benders_settings)
            run_quiet(benders; planning_optimizer_attributes = IPX_PLANNING, subproblem_optimizer_attributes = IPX_SUBPROBLEM)
            @test discounted_total(results_dir(benders)) ≈ priced_cost rtol = 2e-3
            bpool = read_csv(only(find_files(benders, "carbon_intensity.csv")))
            # The slack quantity is a flat direction of the objective, so Benders pins it only to its tolerance.
            @test only(bpool.slack) > 0
            @test only(bpool.emissions) - only(bpool.slack) <= target * only(bpool.output) * (1 + 1e-6)
            @test only(bpool.output) ≈ only(ppool.output) rtol = 1e-2
            check_costs(results_dir(benders); rtol = 1e-4)

            # Without a price, the subproblem slacks relax the subperiod rows.
            hard = write_case!(joinpath(tmp, "benders_hard"); payload = _ -> electricity_standard(target), settings = benders_settings,
                subproblem_slacks = true)
            run_quiet(hard; planning_optimizer_attributes = IPX_PLANNING, subproblem_optimizer_attributes = IPX_SUBPROBLEM)
            @test discounted_total(results_dir(hard)) ≈ mono_cost rtol = 2e-3
            hpool = read_csv(only(find_files(hard, "carbon_intensity.csv")))
            @test only(hpool.realised_intensity) <= target * (1 + 1e-3)

            # Each period of a myopic run has its own standard.
            myopic = write_case!(joinpath(tmp, "myopic"); periods = 2,
                payload = i -> electricity_standard(i == 1 ? 10.0 : target), settings = Dict{String,Any}(
                    "ExpansionHorizon" => "Myopic", "PeriodLengths" => [5, 5], "DiscountRate" => 0.05, "ParameterScaling" => true,
                    "MyopicSettings" => Dict("ReturnModels" => false, "WriteModelLP" => false),
                ))
            case, _ = run_quiet(myopic; optimizer_attributes = SIMPLEX)
            files = find_files(myopic, "carbon_intensity.csv")
            @test length(files) == 2
            first_period, second_period = read_csv(first(files)), read_csv(last(files))
            @test only(first_period.intensity) == 10.0
            @test only(first_period.price) ≈ 0.0 atol = 1e-6
            @test only(second_period.intensity) ≈ target
            @test only(second_period.realised_intensity) <= target * (1 + 1e-6)
            for system in case.systems, (ct, _) in carbon_intensity_constraints(system)
                @test ismissing(ct.constraint_ref) && isempty(ct.budgets)
            end
        end
    end
    return nothing
end

function test_tdr_names()
    @testset "time-domain reduction treats it as a policy" begin
        @test "CarbonIntensityConstraint" in MacroEnergy.tdr_policy_constraint_names()
        @test MacroEnergy.tdr_policy_constraint_names(["CarbonIntensityConstraint"]) == Set(["CarbonIntensityConstraint"])
    end
    return nothing
end

@testset "Carbon intensity standard" begin
    test_parsing()
    test_producers()
    test_annual_netting()
    test_pooling_and_scope()
    test_beccs()
    test_allocation()
    test_scaling_and_benders_rows()
    test_tdr_names()
    test_end_to_end()
end

end # module TestCarbonIntensity
