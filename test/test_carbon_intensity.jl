module TestCarbonIntensity

using Test
using JuMP
using HiGHS
using JSON3
using CSV
using DataFrames
using MacroEnergy

include("asset_tests/asset_test_utilities.jl")
using .AssetTestUtilities

import MacroEnergy:
    BECCSElectricity,
    BalanceConstraint,
    BalanceData,
    BlastFurnaceBasicOxygenFurnace,
    CO2,
    CO2Captured,
    Biomass,
    CarbonIntensityConstraint,
    CarbonIntensityShare,
    Coal,
    CrudeSteel,
    Electricity,
    IronOre,
    NaturalGas,
    Node,
    SteelScrap,
    Steam,
    ThermalPower,
    ThermalSteam,
    TimeData,
    carbon_intensity_results,
    configure_constraint!,
    edge_intensity_share,
    flow,
    id,
    make,
    validate_required_constraint_configs!,
    write_carbon_intensity

# Two subperiods of two hours, weighted 1 and 3: 80 units a period at 10 per hour.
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
demand_node(::Type{C}, node_id, td; demand = DEMAND) where {C} = Node{C}(;
    id = node_id, timedata = td, constraints = [BalanceConstraint()],
    balance_data = Dict(:demand => BalanceData()), demand = copy(demand),
)

free_node(::Type{C}, node_id, td) where {C} =
    Node{C}(; id = node_id, timedata = td, balance_data = Dict(:exogenous => BalanceData()))

# Fuel costs 2 per MWh of electricity at fuel_consumption 2; intensity = 2 × emission_rate.
function thermal(system, asset_id, emission_rate; vom = 0.0, availability = ones(4), tags = nothing)
    data = Dict{Symbol,Any}(
        :id => asset_id, :timedata => "Electricity", :fuel_commodity => "NaturalGas", :co2_sink => :co2_sink,
        :can_expand => false, :can_retire => false, :existing_capacity => 100.0, :fuel_consumption => 2.0,
        :emission_rate => emission_rate, :elec_variable_om_cost => vom, :elec_availability => availability,
        :fuel_start_vertex => :gas, :elec_end_vertex => :elec,
    )
    isnothing(tags) || (data[:tags] = tags)
    return make(ThermalPower, data, system)
end

# A clean but dearer plant at 0.3 t/MWh (cost 7) and a cheap one at 0.5 t/MWh (cost 2).
function power_system(; low_availability = ones(4), low_tags = nothing, high_tags = nothing)
    system = make_system([Electricity, NaturalGas, CO2])
    td = system.time_data
    push_locations!(system,
        make_supply_node(NaturalGas, :gas, td[:NaturalGas], fill(1.0, 4)),
        free_node(CO2, :co2_sink, td[:CO2]),
        demand_node(Electricity, :elec, td[:Electricity]),
    )
    push!(system.assets, thermal(system, :gas_low, 0.15; vom = 5.0, availability = low_availability, tags = low_tags))
    push!(system.assets, thermal(system, :gas_high, 0.25; tags = high_tags))
    return system
end

standard(; select = Dict{Symbol,Any}(:asset_type => "ThermalPower"), commodity = "Electricity", intensity = 0.4, kwargs...) =
    Dict{Symbol,Any}(:select => select, :commodity => commodity, :intensity => intensity, kwargs...)

function with_standards!(system, standards...)
    ct = CarbonIntensityConstraint()
    configure_constraint!(ct, Dict{Symbol,Any}(standards...))
    push!(system.constraints, ct)
    return ct
end

asset(system, asset_id) = only(a for a in system.assets if id(a) == asset_id)
weighted(e) = sum(WEIGHTS[t <= 2 ? 1 : 2] * value(flow(e, t)) for t in 1:4)

function results(system; scaling = 1.0)
    mktempdir() do dir
        file = joinpath(dir, "carbon_intensity.csv")
        write_carbon_intensity(file, system, [carbon_intensity_results(system, scaling)], scaling, 1.0)
        CSV.read(file, DataFrame)
    end
end

caught(f) = try
    f()
    nothing
catch e
    e
end

########################## Input ##########################

function test_parsing()
    @testset "parsing" begin
        bad(raw) = @test_throws ArgumentError configure_constraint!(CarbonIntensityConstraint(), raw)
        bad(Dict{Symbol,Any}())
        bad(Dict{Symbol,Any}(:s => 1.0))
        bad(Dict{Symbol,Any}(:s => merge(standard(), Dict{Symbol,Any}(:per_asset => true))))
        for key in (:select, :commodity, :intensity)
            bad(Dict{Symbol,Any}(:s => delete!(standard(), key)))
        end
        bad(Dict{Symbol,Any}(:s => standard(; select = "ThermalPower")))
        bad(Dict{Symbol,Any}(:s => standard(; select = Dict{Symbol,Any}())))
        bad(Dict{Symbol,Any}(:s => standard(; select = Dict{Symbol,Any}(:locations => ["A"]))))
        bad(Dict{Symbol,Any}(:s => standard(; select = Dict{Symbol,Any}(:asset_type => "NotAnAsset"))))
        for commodity in ("CO2", "CO2Captured", "NotACommodity")
            bad(Dict{Symbol,Any}(:s => standard(; commodity)))
        end
        for intensity in (-0.1, NaN, Inf, "0.4", true)
            bad(Dict{Symbol,Any}(:s => standard(; intensity)))
        end
        for price_unmet_policy in (-1.0, Inf, "10")
            bad(Dict{Symbol,Any}(:s => standard(; price_unmet_policy)))
        end
        for share in (-0.1, 1.5, true, "0.3")
            bad(Dict{Symbol,Any}(:share => share))
        end
        bad(Dict{Symbol,Any}(:share => 0.3, :s => standard()))

        ct = CarbonIntensityConstraint()
        configure_constraint!(ct, Dict{Symbol,Any}(
            :power => standard(; select = Dict{Symbol,Any}(:asset_type => "ThermalPower", :all => ["Credit"]), price_unmet_policy = 10),
            :heat => standard(; select = Dict{Symbol,Any}(:any => ["a", "b"], :exclude => ["c"]), commodity = "Steam", intensity = 0),
        ))
        power = only(s for s in ct.config.standards if s.name == :power)
        @test power.selector.asset_type == :ThermalPower && power.selector.all == [:credit]
        @test power.commodity == :Electricity && power.intensity == 0.4 && power.price_unmet_policy === 10.0
        heat = only(s for s in ct.config.standards if s.name == :heat)
        @test heat.selector.any == [:a, :b] && heat.selector.exclude == [:c] && heat.intensity === 0.0
        @test heat.price_unmet_policy === nothing

        # A standard may be named `share`: its payload is an object.
        ct = CarbonIntensityConstraint()
        configure_constraint!(ct, Dict{Symbol,Any}(:share => standard()))
        @test only(ct.config.standards).name == :share

        ct = CarbonIntensityConstraint()
        configure_constraint!(ct, Dict{Symbol,Any}(:share => 0.3))
        @test ct.config == CarbonIntensityShare(0.3)

        # A Boolean payload carries no standard.
        @test_throws ArgumentError validate_required_constraint_configs!([CarbonIntensityConstraint()], "system scope")

        # A share at system scope has no standard to enforce.
        system = power_system()
        push!(system.constraints, ct)
        @test_throws "needs standards" build_test_model(system)
    end
    return nothing
end

########################## Shares in the asset input ##########################

function steam_system(; data = Dict{Symbol,Any}(), standards = Any[:steam => steam_standard()])
    system = make_system([Steam, NaturalGas, Electricity, CO2])
    td = system.time_data
    push_locations!(system,
        make_supply_node(NaturalGas, :gas, td[:NaturalGas], fill(2.0, 4)),
        demand_node(Steam, :steam_sink, td[:Steam]),
        free_node(Electricity, :elec_sink, td[:Electricity]),
        free_node(CO2, :co2_sink, td[:CO2]),
    )
    push!(system.assets, make(ThermalSteam, merge(Dict{Symbol,Any}(
        :id => :steam, :timedata => "Steam", :fuel_commodity => "NaturalGas", :co2_sink => :co2_sink,
        :can_expand => false, :can_retire => false, :existing_capacity => 100.0,
        :fuel_consumption => 2.0, :emission_rate => 0.1, :elec_cogen_rate => 0.05,
        :fuel_start_vertex => :gas, :steam_end_vertex => :steam_sink, :elec_end_vertex => :elec_sink,
    ), data), system))
    isempty(standards) || with_standards!(system, standards...)
    return system
end

steam_standard(; kwargs...) =
    standard(; select = Dict{Symbol,Any}(:asset_type => "ThermalSteam"), commodity = "Steam", intensity = 1.0, kwargs...)
cogen_standard(; kwargs...) =
    standard(; select = Dict{Symbol,Any}(:asset_type => "ThermalSteam"), intensity = 10.0, kwargs...)
transforms(shares...) = Dict{Symbol,Any}(:transforms => Dict{Symbol,Any}(shares...))
shares(system) = (s = asset(system, :steam); (edge_intensity_share(s.steam_edge), edge_intensity_share(s.elec_edge)))

function test_share_input()
    @testset "intensity shares in the asset input" begin
        @test shares(steam_system(; standards = [])) == (nothing, nothing)
        both = (:steam_intensity_share => 0.7, :elec_intensity_share => 0.3)
        @test shares(steam_system(; data = transforms(both...), standards = [])) == (0.7, 0.3)
        @test shares(steam_system(; data = Dict{Symbol,Any}(both...), standards = [])) == (0.7, 0.3)
        # The edge constraints block takes the same share.
        edges = Dict{Symbol,Any}(:edges => Dict{Symbol,Any}(
            :steam_edge => Dict{Symbol,Any}(:constraints => Dict{Symbol,Any}(:CarbonIntensityConstraint => Dict{Symbol,Any}(:share => 0.6))),
        ))
        @test shares(steam_system(; data = merge(edges, Dict{Symbol,Any}(:elec_intensity_share => 0.4)), standards = [])) == (0.6, 0.4)

        @test_throws "names no output; use elec_intensity_share, steam_intensity_share" steam_system(;
            data = transforms(:heat_intensity_share => 0.5), standards = [])
        @test_throws ArgumentError steam_system(; data = transforms(:steam_intensity_share => 1.2), standards = [])
        @test_throws "already has an intensity share" steam_system(;
            data = merge(transforms(:steam_intensity_share => 0.7), Dict{Symbol,Any}(:steam_intensity_share => 0.7)), standards = [])
        @test_throws "already has an intensity share" steam_system(;
            data = merge(edges, Dict{Symbol,Any}(:steam_intensity_share => 0.7)), standards = [])
    end
    return nothing
end

########################## Charged emissions ##########################

function test_shares()
    @testset "shares of a multi-product asset" begin
        # Per unit of fuel: 0.5 steam, 0.05 electricity and 0.1 t of CO2. Steam demand 80 burns 160 fuel.
        E = 0.1 * 2.0 * Q
        system = steam_system(; data = transforms(:steam_intensity_share => 0.7, :elec_intensity_share => 0.3),
            standards = Any[:steam => steam_standard(), :power => cogen_standard()])
        build_test_model(system)
        out = results(system)
        steam = only(eachrow(out[out.standard .== "steam", :]))
        @test steam.commodity == "Steam" && steam.intensity == 1.0
        @test steam.emissions ≈ 0.7 * E rtol = 1e-8
        @test steam.output ≈ Q rtol = 1e-8
        @test steam.realised_intensity ≈ 0.7 * E / Q rtol = 1e-8
        power = only(eachrow(out[out.standard .== "power", :]))
        @test power.emissions ≈ 0.3 * E rtol = 1e-8
        @test power.output ≈ 0.05 * 2.0 * Q rtol = 1e-8

        # Shares may leave part of the emissions to no standard.
        system = steam_system(; data = transforms(:steam_intensity_share => 0.5, :elec_intensity_share => 0.3))
        build_test_model(system)
        @test only(results(system).emissions) ≈ 0.5 * E rtol = 1e-8

        # A multi-product asset needs a share on each output, summing to at most 1.
        @test_throws "needs an intensity share on each output" build_test_model(steam_system())
        @test_throws "has no intensity share on steam_elec_edge" build_test_model(
            steam_system(; data = transforms(:steam_intensity_share => 0.7)))
        @test_throws "above 1" build_test_model(
            steam_system(; data = transforms(:steam_intensity_share => 0.7, :elec_intensity_share => 0.4)))

        # A selected asset must make the standard's commodity.
        system = steam_system(; standards = Any[:steam => steam_standard(; commodity = "CrudeSteel")])
        @test_throws "has no output of CrudeSteel" build_test_model(system)
    end
    @testset "steel with electricity on the side" begin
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
            :transforms => Dict{Symbol,Any}(:crudesteel_intensity_share => 0.95, :elec_intensity_share => 0.05),
        ), system))
        with_standards!(system, :steel => standard(; select = Dict{Symbol,Any}(:asset_type => "BlastFurnaceBasicOxygenFurnace"),
            commodity = "CrudeSteel", intensity = 2.0))
        build_test_model(system)
        row = only(eachrow(results(system)))
        steel = 1.0 * 2 * (WEIGHTS[1] + WEIGHTS[2])
        @test row.output ≈ steel rtol = 1e-8
        @test row.emissions ≈ 0.95 * 0.6 * steel rtol = 1e-8
    end
    return nothing
end

function test_net_emissions()
    @testset "net emissions of a removal" begin
        system = power_system(; low_tags = ["grid"], high_tags = ["grid"])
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
            :id => :beccs, :tags => ["grid"], :timedata => "Biomass", :can_expand => false, :can_retire => false,
            :existing_capacity => 2.0, :electricity_production => 0.5, :co2_content => 0.1, :emission_rate => 0.05,
            :capture_rate => 0.05, :biomass_start_vertex => :biomass, :co2_start_vertex => :atmosphere, :elec_end_vertex => :elec,
            :co2_emission_end_vertex => :co2_sink, :co2_captured_end_vertex => :co2_stored,
        ), system)
        push!(system.assets, beccs)
        @test Dict(id(e) => s for (e, s) in MacroEnergy.emission_edges(beccs)) ==
              Dict(id(beccs.co2_edge) => -1.0, id(beccs.co2_emission_edge) => 1.0)
        @test MacroEnergy.output_edges(beccs) == [beccs.elec_edge]

        with_standards!(system, :power => standard(; select = Dict{Symbol,Any}(:all => ["grid"]), intensity = 0.3))
        build_test_model(system)
        E = weighted(beccs.co2_emission_edge) - weighted(beccs.co2_edge) +
            weighted(asset(system, :gas_low).co2_edge) + weighted(asset(system, :gas_high).co2_edge)
        @test weighted(beccs.elec_edge) > 1.0
        @test E ≈ 0.3 * Q atol = 1e-6
        row = only(eachrow(results(system)))
        @test row.emissions ≈ E atol = 1e-6
        @test row.output ≈ Q atol = 1e-6
    end
    return nothing
end

########################## The standard ##########################

function test_standard()
    @testset "pooled standard and its price" begin
        # Without the clean plant in subperiod 1, that subperiod runs at 0.5 t/MWh; subperiod 2 makes up for it.
        solve(intensity; price = nothing) = begin
            system = power_system(; low_availability = [0.0, 0.0, 1.0, 1.0])
            with_standards!(system, :power => standard(; intensity, (isnothing(price) ? () : (:price_unmet_policy => price,))...))
            model = build_test_model(system)
            (; system, model, low = asset(system, :gas_low), high = asset(system, :gas_high))
        end

        r = solve(0.4)
        E = weighted(r.low.co2_edge) + weighted(r.high.co2_edge)
        @test weighted(r.low.elec_edge) + weighted(r.high.elec_edge) ≈ Q
        @test E ≈ 0.4 * Q atol = 1e-6
        @test value(flow(r.high.co2_edge, 1)) / value(flow(r.high.elec_edge, 1)) ≈ 0.5
        @test weighted(r.low.elec_edge) ≈ 40.0 atol = 1e-6
        row = only(eachrow(results(r.system)))
        @test row.standard == "power" && row.commodity == "Electricity" && row.intensity == 0.4
        @test row.emissions ≈ E atol = 1e-6
        @test row.output ≈ Q atol = 1e-6
        @test row.realised_intensity ≈ 0.4 atol = 1e-8
        @test ismissing(row.slack)
        # A tonne more allowance moves 5 MWh from the clean plant (cost 7) to the cheap one (cost 2).
        @test row.price ≈ 25.0 rtol = 1e-6
        relaxed = solve(0.4 + 1e-3)
        @test (objective_value(r.model) - objective_value(relaxed.model)) / (1e-3 * Q) ≈ row.price rtol = 1e-4

        loose = results(solve(0.6).system)
        @test only(loose.price) ≈ 0.0 atol = 1e-9
        @test only(loose.realised_intensity) ≈ 0.5 atol = 1e-8

        # A price below the abatement cost buys slack instead; above it, nothing changes.
        cheap = solve(0.4; price = 10.0)
        row = only(eachrow(results(cheap.system)))
        @test row.slack ≈ 0.5 * Q - 0.4 * Q atol = 1e-6
        @test row.price ≈ 10.0 rtol = 1e-6
        @test objective_value(cheap.model) ≈ 2.0 * Q + 10.0 * row.slack rtol = 1e-8
        @test MacroEnergy.policy_slack_cost(only(cheap.system.constraints)) ≈ 10.0 * row.slack rtol = 1e-8
        dear = results(solve(0.4; price = 40.0).system)
        @test only(dear.slack) ≈ 0.0 atol = 1e-6
        @test only(dear.price) ≈ 25.0 rtol = 1e-6
    end
    @testset "selection by tags" begin
        solve(select) = begin
            system = power_system(; high_tags = ["Credit"])
            with_standards!(system, :power => standard(; select))
            build_test_model(system)
            system
        end
        # Only the 0.5 t/MWh plant is held to 0.4 t/MWh, so it cannot run.
        system = solve(Dict{Symbol,Any}(:all => ["credit"]))
        @test weighted(asset(system, :gas_high).elec_edge) ≈ 0.0 atol = 1e-6
        @test only(results(system).output) ≈ 0.0 atol = 1e-6
        # Only the 0.3 t/MWh plant is held to it, which binds nothing.
        system = solve(Dict{Symbol,Any}(:asset_type => "ThermalPower", :exclude => ["credit"]))
        @test weighted(asset(system, :gas_high).elec_edge) ≈ Q atol = 1e-6
        @test only(results(system).price) ≈ 0.0 atol = 1e-9

        # A standard that selects nothing is skipped with a warning from the planning problem.
        system = power_system()
        ct = with_standards!(system, :power => standard(; select = Dict{Symbol,Any}(:all => ["none"])))
        model = Model()
        model[:eVariableCost] = AffExpr(0.0)
        @test_logs MacroEnergy.add_linking_variables!(ct, system, model)
        @test_logs (:warn, r"`power` selects no assets in period 1") MacroEnergy.planning_model!(ct, system, model)
        @test isempty(ct.budgets) && isempty(ct.period_ref)
        system = power_system()
        ct = with_standards!(system, :power => standard(; select = Dict{Symbol,Any}(:all => ["none"])))
        @test_logs (:warn, r"selects no assets") match_mode = :any build_test_model(system)
        @test isempty(carbon_intensity_results(system, 1.0)) && isempty(ct.period_ref)
    end
    return nothing
end

########################## Scaling and Benders pieces ##########################

function test_scaling_and_benders_rows()
    @testset "parameter scaling and the Benders form" begin
        solve(S; price = nothing) = begin
            system = power_system(; low_availability = [0.0, 0.0, 1.0, 1.0])
            with_standards!(system, :power => standard(; (isnothing(price) ? () : (:price_unmet_policy => price,))...))
            S == 1.0 || MacroEnergy.scale!(system, S)
            model = build_test_model(system)
            (; model, out = results(system; scaling = S))
        end
        for price in (nothing, 10.0)
            a, b = solve(1.0; price), solve(100.0; price)
            @test objective_value(a.model) ≈ objective_value(b.model) * 100.0^2 rtol = 1e-8
            for col in (:emissions, :output, :price)
                @test a.out[!, col] ≈ b.out[!, col] rtol = 1e-6
            end
            @test isequal(ismissing.(a.out.slack), ismissing.(b.out.slack))
        end

        # Outside Benders the priced slack is one variable on the period row.
        system = power_system(; low_availability = [0.0, 0.0, 1.0, 1.0])
        ct = with_standards!(system, :power => standard(; price_unmet_policy = 10.0))
        build_test_model(system)
        @test ct.slack[:power] isa VariableRef
        @test name(ct.slack[:power]) == "vCarbonIntensity_Slack_power_period1"
        @test name(ct.budgets[:power][2]) == "vCarbonIntensity_Budget_power_period1[2]"

        # The Benders form puts the priced slack on each subperiod row; the optimum is the same.
        system = power_system(; low_availability = [0.0, 0.0, 1.0, 1.0])
        ct = with_standards!(system, :power => standard(; price_unmet_policy = 10.0))
        model = build_test_model(system; subperiod_policy_slacks = true)
        @test ct.slack[:power] isa AffExpr
        @test objective_value(model) ≈ objective_value(solve(1.0; price = 10.0).model) rtol = 1e-8
        @test only(results(system).slack) ≈ 0.1 * Q atol = 1e-6

        # Unpriced rows are handed to the Benders subproblem slacks; priced ones are not.
        system = power_system()
        ct = with_standards!(system, :priced => standard(; price_unmet_policy = 10.0), :hard => standard(; intensity = 0.45))
        build_test_model(system)
        @test MacroEnergy.policy_rows_to_relax(ct) == [ct.constraint_ref[:hard][w] for w in 1:2]
        @test length(MacroEnergy.get_policy_constraints_to_relax(system)) == 2

        # Releasing a solved system drops every model reference.
        MacroEnergy.release_model_references!(system)
        @test all(isempty, (ct.budgets, ct.period_ref, ct.constraint_ref, ct.emissions, ct.output, ct.slack))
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
    # Thermal and VRE plants form the group held to the standard.
    for (file, key) in (("thermal.json", "ThermalPower"), ("vre.json", "VRE"))
        edit_json(data -> data[key]["global_data"]["tags"] = ["clean_power"], joinpath(dir, "assets", file))
    end
    system_data = JSON3.read(read(joinpath(SMALL_CASE, "system_data.json"), String), Dict{String,Any})
    period = only(system_data["case"])
    system_data["case"] = [deepcopy(period) for _ in 1:periods]
    for (i, p) in enumerate(system_data["case"])
        isnothing(payload) || (p["constraints"] = Dict("CarbonIntensityConstraint" => payload(i)))
    end
    write_json(joinpath(dir, "system_data.json"), system_data)
    return dir
end

electricity_standard(intensity; price = nothing) = Dict("power" => merge(
    Dict{String,Any}("select" => Dict("all" => ["Clean Power"]), "commodity" => "Electricity", "intensity" => intensity),
    isnothing(price) ? Dict{String,Any}() : Dict{String,Any}("price_unmet_policy" => price),
))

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
penalty(results) = (df = by_type(results);
    sum(df.value[(df.type .== "CarbonIntensityConstraint") .& (df.category .== "UnmetPolicyPenalty")]; init = 0.0))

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
            row = only(eachrow(read_csv(only(find_files(loose, "carbon_intensity.csv")))))
            r0 = row.realised_intensity
            @test 0 < r0 < 1
            @test row.price ≈ 0.0 atol = 1e-6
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
            @test penalty(results_dir(benders)) ≈ price * only(bpool.slack) rtol = 1e-4
            check_costs(results_dir(benders); rtol = 1e-4)

            # Without a price, the subproblem slacks relax the subperiod rows.
            hard = write_case!(joinpath(tmp, "benders_hard"); payload = _ -> electricity_standard(target), settings = benders_settings,
                subproblem_slacks = true)
            run_quiet(hard; planning_optimizer_attributes = IPX_PLANNING, subproblem_optimizer_attributes = IPX_SUBPROBLEM)
            @test discounted_total(results_dir(hard)) ≈ mono_cost rtol = 2e-3
            hpool = read_csv(only(find_files(hard, "carbon_intensity.csv")))
            @test only(hpool.realised_intensity) <= target * (1 + 1e-3)
            @test only(hpool.price) > 0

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
            for system in case.systems, ct in system.constraints
                ct isa CarbonIntensityConstraint || continue
                @test isempty(ct.budgets) && isempty(ct.period_ref) && isempty(ct.constraint_ref)
            end
        end
    end
    return nothing
end

@testset "Carbon intensity standard" begin
    test_parsing()
    test_share_input()
    test_shares()
    test_net_emissions()
    test_standard()
    test_scaling_and_benders_rows()
    test_tdr_names()
    test_end_to_end()
end

end # module TestCarbonIntensity
