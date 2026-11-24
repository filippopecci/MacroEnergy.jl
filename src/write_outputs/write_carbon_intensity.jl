# Carbon intensity outputs: one row per pool of every CarbonIntensityConstraint with its price, and one row
# per producer and standard with the share of its emissions charged to the standard.

const CarbonIntensityPoolKey = NTuple{3,Symbol}    # (scope, standard, pool)
const CarbonIntensityAssetKey = NTuple{4,Symbol}   # (scope, standard, pool, asset)

# Period-weighted slack of a pool in model units, or `missing` without a price.
function carbon_intensity_slack(ct::CarbonIntensityConstraint, key::CarbonIntensityKey, reference::AbstractEdge)
    haskey(ct.slacks, key) || return missing
    slack = ct.slacks[key]
    ct.decomposed || return value(slack)
    return sum(subperiod_weight(reference, w) * value(slack[w]) for w in subperiod_indices(reference))
end

"""
    carbon_intensity_result_rows(system, scaling)

Quantities read from a solved `system` (a period, or a Benders subproblem), period-weighted and
multiplied by `scaling`: per pool the charged emissions, output and slack; per producer its total and
charged emissions, output, share method and the sum of its shares over the time steps.
"""
function carbon_intensity_result_rows(system::System, scaling::Float64)
    pools = OrderedDict{CarbonIntensityPoolKey,Any}()
    assets = OrderedDict{CarbonIntensityAssetKey,Any}()
    for (ct, scope) in carbon_intensity_constraints(system)
        ismissing(ct.constraint_ref) && continue
        sname = scope_name(scope)
        for standard in ct.config.standards, (pool, producers) in carbon_intensity_pools(system, standard, scope; warn=false)
            key = (standard.name, pool)
            haskey(ct.constraint_ref, key) || continue
            reference = reference_edge(producers)
            emissions, output = 0.0, 0.0
            for p in producers
                method, share = ct.shares[(standard.name, asset_key(p))]
                emitted = charged = produced = share_sum = 0.0
                steps = 0
                for (sp, w) in zip(subperiods(reference), subperiod_indices(reference))
                    weight = subperiod_weight(reference, w)
                    for t in sp
                        alpha = share_at(share, t)
                        e_t = sum((sign * value(flow(e, t)) for (e, sign) in p.emission_edges); init=0.0)
                        emitted += weight * e_t
                        charged += weight * alpha * e_t
                        produced += weight * sum(value(flow(q, t)) for q in p.output_edges)
                        share_sum += alpha
                        steps += 1
                    end
                end
                assets[(sname, standard.name, pool, asset_key(p))] = (
                    asset_type = get_type(p.asset), share_method = method, share_sum = share_sum, steps = steps,
                    emissions_total = scaling * emitted, emissions_charged = scaling * charged, output = scaling * produced,
                )
                emissions += scaling * charged
                output += scaling * produced
            end
            slack = carbon_intensity_slack(ct, key, reference)
            pools[(sname, standard.name, pool)] = (emissions = emissions, output = output, slack = scaling * slack)
        end
    end
    return (; pools, assets)
end

_add_or_missing(a, b) = ismissing(a) || ismissing(b) ? missing : a + b

function merge_carbon_intensity_rows(parts)
    pools = OrderedDict{CarbonIntensityPoolKey,Any}()
    assets = OrderedDict{CarbonIntensityAssetKey,Any}()
    for part in parts
        for (k, r) in part.pools
            pools[k] = haskey(pools, k) ?
                (emissions = pools[k].emissions + r.emissions, output = pools[k].output + r.output, slack = _add_or_missing(pools[k].slack, r.slack)) : r
        end
        for (k, r) in part.assets
            if haskey(assets, k)
                a = assets[k]
                assets[k] = (asset_type = a.asset_type, share_method = a.share_method,
                    share_sum = a.share_sum + r.share_sum, steps = a.steps + r.steps,
                    emissions_total = a.emissions_total + r.emissions_total,
                    emissions_charged = a.emissions_charged + r.emissions_charged, output = a.output + r.output)
            else
                assets[k] = r
            end
        end
    end
    return (; pools, assets)
end

function collect_local_carbon_intensity_rows(subproblems_local::Vector{<:AbstractDict}, period_idx::Int, scaling::Float64)
    parts = []
    for sub in subproblems_local
        system = sub[:system_local]
        period_index(system) == period_idx || continue
        push!(parts, carbon_intensity_result_rows(system, scaling))
    end
    return merge_carbon_intensity_rows(parts)
end

"""
    collect_carbon_intensity_rows(subproblems, period_idx, scaling)

[`carbon_intensity_result_rows`](@ref) of every Benders subproblem of period `period_idx`, merged.
"""
function collect_carbon_intensity_rows(subproblems::Union{Vector{Dict{Any,Any}},DistributedArrays.DArray}, period_idx::Int, scaling::Float64)
    p_id = workers()
    parts = Vector{Any}(undef, length(p_id))
    @sync for i in eachindex(p_id)
        @async parts[i] = @fetchfrom p_id[i] collect_local_carbon_intensity_rows(DistributedArrays.localpart(subproblems), period_idx, scaling)
    end
    return merge_carbon_intensity_rows(parts)
end

"""
    carbon_intensity_slack_costs(system)

`(zone, cost)` of every priced pool of `system`, in model units before discounting: the period slack
times its price, or under Benders the subperiod slacks times weight and price.
"""
function carbon_intensity_slack_costs(system::System)
    costs = Tuple{String,Float64}[]
    for (ct, scope) in carbon_intensity_constraints(system)
        isempty(ct.slacks) && continue
        for standard in ct.config.standards, (pool, producers) in carbon_intensity_pools(system, standard, scope; warn=false)
            key = (standard.name, pool)
            haskey(ct.slacks, key) || continue
            slack = carbon_intensity_slack(ct, key, reference_edge(producers))
            push!(costs, (string(scope_name(scope)), standard.price_unmet_policy * slack))
        end
    end
    return costs
end

"""
    write_carbon_intensity(results_dir, system, rows, scaling, var_cost_discount)

Write `carbon_intensity` (one row per pool: charged emissions, output, realised intensity, slack and
price in currency per tonne, undiscounted like `co2_cap_duals`) and `carbon_intensity_assets` (one
row per producer and standard: total and charged emissions, output, share method and mean share),
in the `Duals` output format. The price is read from the period row of `system`; `rows` come from
[`carbon_intensity_result_rows`](@ref) or, under Benders, [`collect_carbon_intensity_rows`](@ref).
Nothing is written without a [`CarbonIntensityConstraint`](@ref).
"""
function write_carbon_intensity(results_dir::AbstractString, system::System, rows, scaling::Float64, var_cost_discount::Float64)
    has_carbon_intensity(system) || return nothing
    @info "Writing carbon intensity results to $results_dir"
    pools = DataFrame(scope = String[], standard = String[], commodity = String[], asset = Union{Missing,String}[],
        intensity = Float64[], emissions = Float64[], output = Float64[], realised_intensity = Float64[],
        slack = Union{Missing,Float64}[], price = Float64[])
    duals_available = nothing
    for (ct, scope) in carbon_intensity_constraints(system), (key, ref) in ct.budget_ref
        standard_name, pool = key
        standard = standard_by_name(ct, standard_name)
        sname = scope_name(scope)
        r = get(rows.pools, (sname, standard_name, pool), (emissions = NaN, output = NaN, slack = missing))
        isnothing(duals_available) && (duals_available = has_usable_duals(owner_model(ref)))
        price = -scaling * dual_or_nan(ref; duals_available) / var_cost_discount
        push!(pools, (String(sname), String(standard_name), String(standard.commodity), pool === :pool ? missing : String(pool), standard.intensity,
            r.emissions, r.output, r.emissions / r.output, r.slack, price))
    end
    write_dataframe(output_file(results_dir, "carbon_intensity", system, :Duals), pools)

    assets = DataFrame(scope = String[], standard = String[], pool = String[], asset = String[], asset_type = String[],
        share_method = String[], share = Float64[], emissions_total = Float64[], emissions_charged = Float64[], output = Float64[])
    for ((sname, standard_name, pool, asset_id), r) in rows.assets
        push!(assets, (String(sname), String(standard_name), String(pool), String(asset_id), r.asset_type, String(r.share_method), r.share_sum / r.steps,
            r.emissions_total, r.emissions_charged, r.output))
    end
    write_dataframe(output_file(results_dir, "carbon_intensity_assets", system, :Duals), assets)
    return nothing
end

write_carbon_intensity(results_dir::AbstractString, system::System, scaling::Float64, var_cost_discount::Float64) =
    has_carbon_intensity(system) ?
    write_carbon_intensity(results_dir, system, carbon_intensity_result_rows(system, scaling), scaling, var_cost_discount) : nothing
