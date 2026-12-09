module TestPolicyBudgets

using Test
using HiGHS
using JuMP
import MacroEnergy
import MacroEnergy:
    CO2CapConstraint,
    Node,
    add_period_to_model!,
    compute_slack_cost,
    create_optimizer,
    finalize_model_objective!,
    generate_model,
    get_edges,
    get_nodes,
    get_settings,
    id,
    load_case,
    policy_slack_quantity,
    policy_slack_vars,
    receives_only,
    solution_algorithm,
    subperiod_indices,
    use_subperiod_policy_slacks!

const test_path = joinpath(@__DIR__, "test_small_case")

# Stand-in edges: `receives_only` reads only the endpoints and the direction.
struct TopologyEdge
    from::Any
    to::Any
    one_way::Bool
end
MacroEnergy.start_vertex(e::TopologyEdge) = e.from
MacroEnergy.end_vertex(e::TopologyEdge) = e.to
MacroEnergy.unidirectional(e::TopologyEdge) = e.one_way

function test_receives_only_topology()
    @testset "receives_only reads the edges touching the node" begin
        case = load_case(test_path)
        sink = only(n for n in get_nodes(case.systems[1]) if id(n) == :co2_sink_1)
        other = :somewhere_else

        @test receives_only(sink, [TopologyEdge(other, sink, true), TopologyEdge(other, sink, true)])
        @test !receives_only(sink, [TopologyEdge(other, sink, true), TopologyEdge(sink, other, true)])
        @test !receives_only(sink, [TopologyEdge(other, sink, false)])
        # A node no edge touches is left alone.
        @test !receives_only(sink, TopologyEdge[])
        @test !receives_only(sink, [TopologyEdge(other, other, true)])
    end
end

function test_receive_only_budgets_are_nonnegative()
    @testset "Policy budgets are bounded at zero exactly on receive-only nodes" begin
        case = load_case(test_path)
        system = case.systems[1]
        model = generate_model(case, create_optimizer(HiGHS.Optimizer), solution_algorithm(case))
        edges = get_edges(system)

        budget_nodes = [n for n in get_nodes(system) if !isempty(n.policy_budgeting_vars)]
        @test !isempty(budget_nodes)
        bounded = 0
        for n in budget_nodes, budget in values(n.policy_budgeting_vars)
            if receives_only(n, edges)
                @test all(v -> has_lower_bound(v) && lower_bound(v) == 0.0, budget)
                bounded += 1
            else
                @test !any(has_lower_bound, budget)
            end
        end
        # The CO2 sinks of the small case only receive emissions.
        @test bounded > 0

        # Every feasible solution already satisfies the bound, so removing it leaves the optimum unchanged.
        set_silent(model)
        optimize!(model)
        @test termination_status(model) == MOI.OPTIMAL
        bounded_objective = objective_value(model)
        for n in budget_nodes, budget in values(n.policy_budgeting_vars)
            foreach(v -> has_lower_bound(v) && delete_lower_bound(v), budget)
        end
        optimize!(model)
        @test termination_status(model) == MOI.OPTIMAL
        @test objective_value(model) ≈ bounded_objective rtol = 1e-6
    end
end

# co2_sink_1 gets a penalty far below its cap's shadow price, so exceeding the cap is cheaper than abating.
function test_priced_cap_slack_forms()
    @testset "A priced CO2 cap has one period slack, or one per subperiod in the Benders form" begin
        function build(subperiod_slacks::Bool)
            case = load_case(test_path)
            system = case.systems[1]
            sink = only(n for n in get_nodes(system) if id(n) == :co2_sink_1)
            sink.price_unmet_policy[CO2CapConstraint] = 1.0
            model = if subperiod_slacks
                # The Monolithic build of `generate_model` in a model marked as Benders.
                m = Model(HiGHS.Optimizer)
                use_subperiod_policy_slacks!(m)
                @variable(m, vREF == 1)
                costs = (Dict(), Dict(), Dict(), Dict())
                add_period_to_model!(m, system, nothing, costs...)
                finalize_model_objective!(m, get_settings(case), costs...)
                m
            else
                generate_model(case, create_optimizer(HiGHS.Optimizer), solution_algorithm(case))
            end
            set_silent(model)
            optimize!(model)
            @test termination_status(model) == MOI.OPTIMAL
            return (; model, sink, slack = policy_slack_vars(sink)[:CO2CapConstraint_Slack])
        end

        period, subperiod = build(false), build(true)
        @test period.slack isa VariableRef
        @test length(subperiod.slack) == length(subperiod_indices(subperiod.sink)) == 3
        @test objective_value(period.model) ≈ objective_value(subperiod.model) rtol = 1e-6
        quantity = policy_slack_quantity(period.slack, period.sink)
        @test quantity > 1.0
        @test quantity ≈ policy_slack_quantity(subperiod.slack, subperiod.sink) rtol = 1e-6
        @test compute_slack_cost(period.sink) ≈ quantity rtol = 1e-12
        @test compute_slack_cost(period.sink) ≈ compute_slack_cost(subperiod.sink) rtol = 1e-6
    end
end

test_receives_only_topology()
test_receive_only_budgets_are_nonnegative()
test_priced_cap_slack_forms()

end # module TestPolicyBudgets
