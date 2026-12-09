"""
    CarbonIntensityStandard(name, selector, commodity, intensity, price_unmet_policy)

One carbon intensity standard: the assets matching `selector` may emit at most `intensity` tonnes of
CO2 per unit of `commodity` they produce over the period. `price_unmet_policy` is the cost per tonne
above the standard; without one the standard is hard.
"""
struct CarbonIntensityStandard
    name::Symbol
    selector::GroupSelector
    commodity::Symbol
    intensity::Float64
    price_unmet_policy::Union{Nothing,Float64}
end

"""
    CarbonIntensityConstraintConfig(standards)

The system-scope payload of a [`CarbonIntensityConstraint`](@ref): its standards.
"""
struct CarbonIntensityConstraintConfig <: AbstractConstraintConfig
    standards::Vector{CarbonIntensityStandard}
end

"""
    CarbonIntensityShare(share)

The payload of a [`CarbonIntensityConstraint`](@ref) on an output edge: the share of its asset's
emissions charged to that output.
"""
struct CarbonIntensityShare <: AbstractConstraintConfig
    share::Float64
end

"""
    CarbonIntensityConstraint

Carbon intensity standards, configured at system scope with a [`CarbonIntensityConstraintConfig`](@ref).
On an output edge it only carries that output's [`CarbonIntensityShare`](@ref).
"""
Base.@kwdef mutable struct CarbonIntensityConstraint <: PolicyConstraint
    config::Union{Missing,CarbonIntensityConstraintConfig,CarbonIntensityShare} = missing
    # By standard: budgets (linking variables by subperiod), period row, subperiod rows.
    budgets::Dict{Symbol,Any} = Dict{Symbol,Any}()
    period_ref::Dict{Symbol,Any} = Dict{Symbol,Any}()
    constraint_ref::Dict{Symbol,Any} = Dict{Symbol,Any}()
    # By standard: charged emissions, output and slack, weighted over the subperiods of the model.
    emissions::Dict{Symbol,Any} = Dict{Symbol,Any}()
    output::Dict{Symbol,Any} = Dict{Symbol,Any}()
    slack::Dict{Symbol,Any} = Dict{Symbol,Any}()
end

requires_constraint_config(::CarbonIntensityConstraint) = true
required_constraint_config_type(::CarbonIntensityConstraint) = CarbonIntensityConstraintConfig
constraint_config_is_missing(ct::CarbonIntensityConstraint) = ismissing(ct.config)

########################## Input ##########################

function configure_constraint!(ct::CarbonIntensityConstraint, raw::AbstractDict)
    if haskey(raw, :share) && !(raw[:share] isa AbstractDict)
        length(raw) == 1 || throw(ArgumentError("CarbonIntensityConstraint on an edge takes only `share`."))
        ct.config = parse_intensity_share(raw[:share], "CarbonIntensityConstraint `share`")
    else
        isempty(raw) && throw(ArgumentError("CarbonIntensityConstraint needs at least one standard."))
        ct.config = CarbonIntensityConstraintConfig([parse_carbon_intensity_standard(name, s) for (name, s) in raw])
    end
    return nothing
end

function parse_intensity_share(value, context::AbstractString)
    (value isa Real && !(value isa Bool) && 0 <= value <= 1) ||
        throw(ArgumentError("$context must be a number in [0, 1]."))
    return CarbonIntensityShare(Float64(value))
end

is_nonnegative_number(x) = x isa Real && !(x isa Bool) && isfinite(x) && x >= 0

function parse_carbon_intensity_standard(name, raw)
    context = "CarbonIntensityConstraint standard `$name`"
    raw isa AbstractDict || throw(ArgumentError("$context must be an object."))
    unknown = setdiff([Symbol(k) for k in keys(raw)], (:select, :commodity, :intensity, :price_unmet_policy))
    isempty(unknown) || throw(ArgumentError("$context has unknown key(s): $(join(unknown, ", "))."))
    for key in (:select, :commodity, :intensity)
        haskey(raw, key) || throw(ArgumentError("$context requires `$key`."))
    end
    raw[:select] isa AbstractDict || throw(ArgumentError("$context `select` must be an object."))
    selector = parse_group_selector(raw[:select], "CarbonIntensityConstraint", Symbol(name))
    commodity = get(commodity_types(), Symbol(raw[:commodity]), nothing)
    (isnothing(commodity) || commodity <: CO2) &&
        throw(ArgumentError("$context `commodity` must name a commodity other than CO2, not `$(raw[:commodity])`."))
    is_nonnegative_number(raw[:intensity]) || throw(ArgumentError("$context `intensity` must be a non-negative number."))
    price = get(raw, :price_unmet_policy, nothing)
    isnothing(price) || is_nonnegative_number(price) ||
        throw(ArgumentError("$context `price_unmet_policy` must be a non-negative number."))
    return CarbonIntensityStandard(Symbol(name), selector, Symbol(raw[:commodity]), Float64(raw[:intensity]),
        isnothing(price) ? nothing : Float64(price))
end

"""
    add_intensity_shares!(data, outputs...)

Attach the `<prefix>_intensity_share` values of an asset's input `data`, given in its `transforms`
block or at the top level like `emission_rate`, to its output edges, passed as `prefix => edge`.
Each becomes a [`CarbonIntensityConstraint`](@ref) on its edge. Called by `make` of the assets with
several outputs.
"""
function add_intensity_shares!(data::AbstractDict{Symbol,Any}, outputs::Pair{Symbol,<:AbstractEdge}...)
    edges = Dict(Symbol(prefix, "_intensity_share") => edge for (prefix, edge) in outputs)
    for source in (get(data, :transforms, Dict{Symbol,Any}()), data), (key, value) in source
        endswith(String(key), "_intensity_share") || continue
        context = "Asset $(data[:id]) `$key`"
        haskey(edges, key) ||
            throw(ArgumentError("$context names no output; use $(join(sort!(collect(keys(edges))), ", "))."))
        edge = edges[key]
        isnothing(edge_intensity_share(edge)) ||
            throw(ArgumentError("$context: edge $(id(edge)) already has an intensity share."))
        push!(all_constraints(edge), CarbonIntensityConstraint(config = parse_intensity_share(value, context)))
    end
    return nothing
end

# The price is per tonne, so it carries 1/S like the node `price_unmet_policy`; intensities are ratios of scaled quantities.
function _scale_constraint_config!(ct::CarbonIntensityConstraint, factor::Float64, visited::Set{UInt64})
    (ct.config isa CarbonIntensityConstraintConfig && !(objectid(ct) in visited)) || return nothing
    push!(visited, objectid(ct))
    ct.config = CarbonIntensityConstraintConfig([
        CarbonIntensityStandard(s.name, s.selector, s.commodity, s.intensity,
            isnothing(s.price_unmet_policy) ? nothing : s.price_unmet_policy * factor)
        for s in ct.config.standards
    ])
    return nothing
end

########################## Members ##########################

function carbon_intensity_standards(ct::CarbonIntensityConstraint)
    ct.config isa CarbonIntensityConstraintConfig ||
        error("CarbonIntensityConstraint at system scope needs standards, not a `share`.")
    return ct.config.standards
end

has_carbon_intensity(system::System) = any(ct -> ct isa CarbonIntensityConstraint, system.constraints)

# An output leaves one of the asset's transformations for a node; CO2 flows are emissions, not outputs.
output_edges(asset::AbstractAsset) = AbstractEdge[e for e in get_edges(asset) if unidirectional(e) &&
    start_vertex(e) isa Transformation && end_vertex(e) isa Node && !(commodity_type(e) <: CO2)]

# The asset's CO2 edges with the sign of the CO2 they add to nodes: +1 into a node, -1 drawn from one.
function emission_edges(asset::AbstractAsset)
    edges = Tuple{AbstractEdge,Float64}[]
    for e in get_edges(asset)
        commodity_type(e) <: CO2 && !(commodity_type(e) <: CO2Captured) || continue
        sign = Float64(end_vertex(e) isa Node) - Float64(start_vertex(e) isa Node)
        iszero(sign) || push!(edges, (e, sign))
    end
    return edges
end

# The intensity share set on an edge, or `nothing`.
function edge_intensity_share(e::AbstractEdge)
    i = findfirst(c -> c isa CarbonIntensityConstraint, all_constraints(e))
    isnothing(i) && return nothing
    config = all_constraints(e)[i].config
    config isa CarbonIntensityShare ||
        error("CarbonIntensityConstraint on edge $(id(e)) must carry a share, e.g. {\"share\": 0.3}.")
    return config.share
end

"""
    carbon_intensity_share(asset, standard)

The share of `asset`'s emissions charged to `standard`: the sum of the intensity shares on its
outputs of the standard's commodity, or 1 when it has none and makes only that commodity.
"""
function carbon_intensity_share(asset::AbstractAsset, standard::CarbonIntensityStandard)
    C = commodity_types()[standard.commodity]
    outputs = output_edges(asset)
    shares = edge_intensity_share.(outputs)
    context = "CarbonIntensityConstraint `$(standard.name)`: asset $(id(asset))"
    if all(isnothing, shares)
        all(e -> commodity_type(e) <: C, outputs) && return 1.0
        error("$context makes $(join(unique(typesymbol.(commodity_type.(outputs))), ", ")) and needs an intensity " *
              "share on each output, e.g. `<prefix>_intensity_share` in its `transforms` block.")
    end
    unset = [id(e) for (e, s) in zip(outputs, shares) if isnothing(s)]
    isempty(unset) || error("$context has no intensity share on $(join(unset, ", ")).")
    sum(shares) <= 1 + 1e-9 || error("$context has intensity shares summing to $(sum(shares)), above 1.")
    return sum((s for (e, s) in zip(outputs, shares) if commodity_type(e) <: C); init = 0.0)
end

same_time_domain(e, reference) =
    time_interval(e) == time_interval(reference) && subperiods(e) == subperiods(reference) &&
    subperiod_indices(e) == subperiod_indices(reference) &&
    all(subperiod_weight(e, w) == subperiod_weight(reference, w) for w in subperiod_indices(e))

"""
    carbon_intensity_members(system, standard)

The assets `standard` selects, each with its outputs of the standard's commodity (or a
sub-commodity), its signed CO2 edges and the share of its emissions charged to the standard.
"""
function carbon_intensity_members(system::System, standard::CarbonIntensityStandard)
    C = commodity_types()[standard.commodity]
    members = []
    for asset in select_assets(system, standard.selector)
        outputs = filter(e -> commodity_type(e) <: C, output_edges(asset))
        isempty(outputs) && error(
            "CarbonIntensityConstraint `$(standard.name)`: selected asset $(id(asset)) has no output of $(standard.commodity).",
        )
        push!(members, (; outputs, emissions = emission_edges(asset), share = carbon_intensity_share(asset, standard)))
    end
    isempty(members) && return members
    reference = first(first(members).outputs)
    for m in members, e in vcat(m.outputs, first.(m.emissions))
        same_time_domain(e, reference) || error(
            "CarbonIntensityConstraint `$(standard.name)`: edge $(id(e)) has another time domain than $(id(reference)).",
        )
    end
    return members
end

########################## Model ##########################

carbon_intensity_variable_name(kind::Symbol, standard::CarbonIntensityStandard, system::System) =
    "vCarbonIntensity_$(kind)_$(standard.name)_period$(period_index(system))"

"""
    add_linking_variables!(ct::CarbonIntensityConstraint, system, model)

One free budget ``B_w`` per subperiod for each standard that selects assets. Like the node policy
budgets, they link the planning problem to the Benders subproblems.
"""
function add_linking_variables!(ct::CarbonIntensityConstraint, system::System, model::Model)
    release_model_references!(ct)
    for standard in carbon_intensity_standards(ct)
        members = carbon_intensity_members(system, standard)
        isempty(members) && continue
        ct.budgets[standard.name] = @variable(model, [w in subperiod_indices(first(first(members).outputs))],
            base_name = carbon_intensity_variable_name(:Budget, standard, system))
    end
    return nothing
end

"""
    planning_model!(ct::CarbonIntensityConstraint, system, model)

The period row ``\\sum_w B_w - s = 0`` of each standard. The slack ``s \\geq 0``, priced at
`price_unmet_policy` per tonne, exists only with a price and outside Benders; under Benders it moves
to the subperiod rows (see [`use_subperiod_policy_slacks!`](@ref)).
"""
function planning_model!(ct::CarbonIntensityConstraint, system::System, model::Model)
    for standard in carbon_intensity_standards(ct)
        if !haskey(ct.budgets, standard.name)
            @warn "CarbonIntensityConstraint `$(standard.name)` selects no assets in period $(period_index(system)); skipping"
            continue
        end
        total = AffExpr(0.0)
        foreach(b -> add_to_expression!(total, b), ct.budgets[standard.name])
        price = standard.price_unmet_policy
        if !isnothing(price) && !subperiod_policy_slacks(model)
            slack = @variable(model, lower_bound = 0.0, base_name = carbon_intensity_variable_name(:Slack, standard, system))
            add_to_expression!(model[:eVariableCost]::AffExpr, price, slack)
            add_to_expression!(total, -1.0, slack)
            ct.slack[standard.name] = slack
        end
        ct.period_ref[standard.name] = @constraint(model, total == 0)
    end
    return nothing
end

@doc raw"""
    add_model_constraint!(ct::CarbonIntensityConstraint, system::System, model::Model)

For each standard and subperiod ``w``:

```math
\begin{aligned}
    \sum_{t \in w} W_w \sum_{a \in A} \Big( \alpha_a \sum_{e \in E_a} \sigma_e\, \text{flow}(e, t)
        - I \sum_{q \in Q_a} \text{flow}(q, t) \Big) - W_w s_w \leq B_w
\end{aligned}
```

with ``\sum_w B_w - s = 0`` in the planning problem. ``A`` are the assets the standard selects,
``Q_a`` an asset's outputs of the standard's commodity, ``E_a`` its CO2 edges (``\sigma_e = +1`` into
a node, ``-1`` drawn from one), ``\alpha_a`` the share of its emissions charged to the standard
([`carbon_intensity_share`](@ref)), ``I`` the standard and ``W_w`` the subperiod weight. Only one of
the slacks ``s`` and ``s_w`` exists, and only with a `price_unmet_policy`: ``s_w`` under Benders,
``s`` otherwise.
"""
function add_model_constraint!(ct::CarbonIntensityConstraint, system::System, model::Model)
    for standard in carbon_intensity_standards(ct)
        haskey(ct.budgets, standard.name) || continue
        members = carbon_intensity_members(system, standard)
        reference = first(first(members).outputs)
        W = subperiod_indices(reference)
        emissions = Dict(w => AffExpr(0.0) for w in W)
        output = Dict(w => AffExpr(0.0) for w in W)
        for m in members, (steps, w) in zip(subperiods(reference), W), t in steps
            weight = subperiod_weight(reference, w)
            for (e, sign) in m.emissions
                add_to_expression!(emissions[w], m.share * sign * weight, flow(e, t))
            end
            for q in m.outputs
                add_to_expression!(output[w], weight, flow(q, t))
            end
        end
        excess = Dict(w => emissions[w] - standard.intensity * output[w] for w in W)
        price = standard.price_unmet_policy
        if !isnothing(price) && subperiod_policy_slacks(model)
            slack = @variable(model, [w in W], lower_bound = 0.0, base_name = carbon_intensity_variable_name(:Slack, standard, system))
            quantity = AffExpr(0.0)
            for w in W
                add_to_expression!(quantity, subperiod_weight(reference, w), slack[w])
                add_to_expression!(excess[w], -subperiod_weight(reference, w), slack[w])
            end
            add_to_expression!(model[:eVariableCost]::AffExpr, price, quantity)
            ct.slack[standard.name] = quantity
        end
        ct.emissions[standard.name] = sum(values(emissions))
        ct.output[standard.name] = sum(values(output))
        budgets = ct.budgets[standard.name]
        ct.constraint_ref[standard.name] = @constraint(model, [w in W], excess[w] <= budgets[w])
    end
    return nothing
end

# On an output edge the constraint only carries the share that the standards read.
function add_model_constraint!(::CarbonIntensityConstraint, e::AbstractEdge, ::Model)
    edge_intensity_share(e)
    return nothing
end

add_model_constraint!(::CarbonIntensityConstraint, y::Union{AbstractVertex,Location}, ::Model) = error(
    "CarbonIntensityConstraint belongs in the system `constraints` block or on an output edge, not on $(id(y)).",
)

policy_rows_to_relax(ct::CarbonIntensityConstraint) = JuMPConstraint[
    row for standard in carbon_intensity_standards(ct)
    if isnothing(standard.price_unmet_policy) && haskey(ct.constraint_ref, standard.name)
    for row in ct.constraint_ref[standard.name]
]

policy_slack_cost(ct::CarbonIntensityConstraint) = sum(
    (s.price_unmet_policy * value(ct.slack[s.name]) for s in carbon_intensity_standards(ct) if haskey(ct.slack, s.name));
    init = 0.0,
)

function release_model_references!(ct::CarbonIntensityConstraint)
    foreach(empty!, (ct.budgets, ct.period_ref, ct.constraint_ref, ct.emissions, ct.output, ct.slack))
    return nothing
end
