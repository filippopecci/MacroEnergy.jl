module TestSubproblemPolicySlacks

using Test
using JuMP
using HiGHS
using OrderedCollections
using MacroEnergy

include("asset_tests/asset_test_utilities.jl")
using .AssetTestUtilities

import MacroEnergy:
    AggregatedDemandConstraint,
    BalanceData,
    CO2,
    CO2CapConstraint,
    Electricity,
    NaturalGas,
    Node,
    ThermalPower,
    VRE,
    generate_operation_subproblem,
    make

const T = 3

# A `>=` policy row (aggregated demand served by a 5 MW VRE) and a `<=` one (a CO2 cap on a thermal plant
# emitting 2 t/h), each with a budget no operation can meet, as a Benders planning problem may propose.
function subproblem_with_unmeetable_budgets()
    system = make_test_system([Electricity, NaturalGas, CO2]; num_steps = T)
    td = system.time_data
    tracked = Node{Electricity}(;
        id = :tracked, timedata = td[:Electricity], constraints = [AggregatedDemandConstraint()],
        balance_data = Dict(:demand_flow => BalanceData()),
    )
    co2_sink = Node{CO2}(;
        id = :co2_sink, timedata = td[:CO2], constraints = [CO2CapConstraint()],
        balance_data = Dict(:emissions => BalanceData()),
    )
    push_locations!(system, tracked, co2_sink,
        make_supply_node(NaturalGas, :gas, td[:NaturalGas], fill(1.0, T)),
        make_demand_node(Electricity, :elec, td[:Electricity], fill(10.0, T)))
    push!(system.assets, make(VRE, Dict{Symbol,Any}(:id => :solar, :can_expand => false, :can_retire => false,
        :existing_capacity => 5.0, :availability => ones(T), :variable_om_cost => 1.0, :end_vertex => :tracked), system))
    push!(system.assets, make(ThermalPower, Dict{Symbol,Any}(:id => :gas_plant, :timedata => "Electricity",
        :fuel_commodity => "NaturalGas", :co2_sink => :co2_sink, :can_expand => false, :can_retire => false,
        :existing_capacity => 100.0, :fuel_consumption => 2.0, :emission_rate => 0.1,
        :fuel_start_vertex => :gas, :elec_end_vertex => :elec), system))

    settings = (PeriodLengths = [1], DiscountRate = 0.0)
    model, _ = generate_operation_subproblem(system, settings, true)
    # The planning problem fixes the linking variables: the capacities as built, and budgets out of reach
    # (at most 15 MWh served, 6 t emitted).
    solar, gas_plant = system.assets
    fix(solar.edge.capacity, 5.0; force = true)
    fix(gas_plant.elec_edge.capacity, 100.0; force = true)
    demand_budget = only(values(tracked.policy_budgeting_vars))
    cap_budget = only(values(co2_sink.policy_budgeting_vars))
    fix(only(demand_budget), 20.0; force = true)
    fix(only(cap_budget), 0.0; force = true)
    set_optimizer(model, HiGHS.Optimizer)
    set_silent(model)
    optimize!(model)
    demand_row = only(only(tracked.constraints).constraint_ref)
    cap_row = only(only(co2_sink.constraints).constraint_ref)
    return (; model, demand_row, cap_row)
end

@testset "Benders subproblem slacks relax policy rows of both senses" begin
    r = subproblem_with_unmeetable_budgets()
    slack = r.model[:myslack_max]
    @test normalized_coefficient(r.demand_row, slack) == 1.0
    @test normalized_coefficient(r.cap_row, slack) == -1.0
    @test termination_status(r.model) == MOI.OPTIMAL
    # One slack covers the larger shortfall: 6 t over the cap, against 5 MWh of unserved aggregated demand.
    @test value(slack) ≈ 6.0 atol = 1e-6
end

end # module TestSubproblemPolicySlacks
