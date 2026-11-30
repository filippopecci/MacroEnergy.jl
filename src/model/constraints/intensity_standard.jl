export CarbonIntensityConstraint, CarbonIntensityConstraintConfig, CarbonIntensityStandard

# Formulation, producer rule and energy-share derivation: docs/pensieve/formulation-and-numerics.md,
# "Carbon intensity standard". The file name sorts after constraints_utils.jl, which defines the config supertype.

"""
    CarbonIntensityStandard(name, commodity, intensity, locations, per_asset, price_unmet_policy, exclude_asset_types)

One standard of a [`CarbonIntensityConstraint`](@ref): over the period, the CO2 charged to the
producers of `commodity` (or of a sub-commodity) in the zone may not exceed `intensity` times their
output. `locations` (system scope only) pools those locations into the zone; empty means the whole
system, or the location at location scope. With `per_asset`, every producer meets the standard on its
own. `price_unmet_policy` (currency per tonne, or `nothing`) prices the excess, and
`exclude_asset_types` names asset types that never count as producers.
"""
struct CarbonIntensityStandard
    name::Symbol
    commodity::Symbol
    intensity::Float64
    locations::Vector{Symbol}
    per_asset::Bool
    price_unmet_policy::Union{Nothing,Float64}
    exclude_asset_types::Vector{Symbol}
end

"""
    CarbonIntensityConstraintConfig(standards, allocation)

Typed payload of a [`CarbonIntensityConstraint`](@ref). `allocation` maps an asset type name to the
share of the asset's emissions charged to each of its product commodities; it replaces the energy
shares derived from the asset's balance equations (see [`carbon_intensity_share`](@ref)).
"""
struct CarbonIntensityConstraintConfig <: AbstractConstraintConfig
    standards::Vector{CarbonIntensityStandard}
    allocation::OrderedDict{Symbol,OrderedDict{Symbol,Float64}}
end

# A pool is identified by its standard and either `:pool` or, with `per_asset`, the producer's id.
const CarbonIntensityKey = Tuple{Symbol,Symbol}

"""
    CarbonIntensityConstraint

Carbon intensity standards by commodity and zone. For each standard and pool (all producers in the
zone, or each producer with `per_asset`), the CO2 charged to the pool may not exceed the standard
times the pool's output over the period. Configured with a [`CarbonIntensityConstraintConfig`](@ref)
in `system_data.json` or in a `locations.json` entry; see [`add_model_constraint!`](@ref) for its form.
"""
Base.@kwdef mutable struct CarbonIntensityConstraint <: PolicyConstraint
    value::Union{Missing,Vector{Float64}} = missing
    constraint_dual::Union{Missing,Vector{Float64}} = missing
    # Per-subperiod rows of each pool.
    constraint_ref::Union{Missing,OrderedDict{CarbonIntensityKey,Any}} = missing
    config::Union{Missing,CarbonIntensityConstraintConfig} = missing
    # Set before a Benders decomposition: the priced slack moves from the period row to each subperiod row.
    decomposed::Bool = false
    budgets::OrderedDict{CarbonIntensityKey,Any} = OrderedDict{CarbonIntensityKey,Any}()
    # The period row `sum(budgets) - slack <= 0` of each pool, in the planning problem.
    budget_ref::OrderedDict{CarbonIntensityKey,Any} = OrderedDict{CarbonIntensityKey,Any}()
    # One slack per pool (Monolithic) or one per subperiod (Benders subproblem).
    slacks::OrderedDict{CarbonIntensityKey,Any} = OrderedDict{CarbonIntensityKey,Any}()
    # Share of each producer's emissions charged to each standard, keyed by (standard, asset id).
    shares::OrderedDict{CarbonIntensityKey,Any} = OrderedDict{CarbonIntensityKey,Any}()
end

requires_constraint_config(::CarbonIntensityConstraint) = true
required_constraint_config_type(::CarbonIntensityConstraint) = CarbonIntensityConstraintConfig
constraint_config_is_missing(ct::CarbonIntensityConstraint) = ismissing(ct.config)

function configure_constraint!(ct::CarbonIntensityConstraint, raw::AbstractDict)
    ct.config = parse_carbon_intensity_config(raw)
    return nothing
end

########################## Input parsing ##########################

const CARBON_INTENSITY_NAME = "CarbonIntensityConstraint"

function _check_keys(raw::AbstractDict, allowed, context::AbstractString)
    unknown = setdiff(Set(Symbol(k) for k in keys(raw)), Set(allowed))
    isempty(unknown) || throw(ArgumentError("$context has unknown key(s): $(collect(unknown))."))
    return nothing
end

_is_number(x) = x isa Real && !(x isa Bool)

function _parse_commodity_name(raw, context::AbstractString)
    raw isa Union{Symbol,AbstractString} || throw(ArgumentError("$context must be a commodity name."))
    name = Symbol(raw)
    commodities = commodity_types()
    haskey(commodities, name) || throw(ArgumentError("$context: unknown commodity `$name`."))
    commodities[name] <: CO2 && throw(ArgumentError("$context: `$name` is a CO2 commodity, not a product."))
    return name
end

function _parse_asset_type_names(raw, context::AbstractString)
    (raw isa AbstractVector && all(x -> x isa Union{Symbol,AbstractString}, raw)) ||
        throw(ArgumentError("$context must be an array of asset type names."))
    names = Symbol.(raw)
    allunique(names) || throw(ArgumentError("$context contains duplicates."))
    foreach(get_asset_type, names)
    return names
end

function parse_carbon_intensity_config(raw::AbstractDict)
    _check_keys(raw, (:standards, :allocation), CARBON_INTENSITY_NAME)
    raw_standards = get(raw, :standards, nothing)
    (raw_standards isa AbstractDict && !isempty(raw_standards)) ||
        throw(ArgumentError("$CARBON_INTENSITY_NAME requires a non-empty `standards` object."))
    standards = [parse_carbon_intensity_standard(name, s) for (name, s) in raw_standards]
    allocation = parse_carbon_intensity_allocation(get(raw, :allocation, Dict{Symbol,Any}()))
    return CarbonIntensityConstraintConfig(standards, allocation)
end

function parse_carbon_intensity_standard(raw_name, raw::AbstractDict)
    name = Symbol(raw_name)
    context = "$CARBON_INTENSITY_NAME standard `$name`"
    _check_keys(raw, (:commodity, :intensity, :locations, :per_asset, :price_unmet_policy, :exclude_asset_types), context)
    haskey(raw, :commodity) || throw(ArgumentError("$context requires a `commodity`."))
    commodity = _parse_commodity_name(raw[:commodity], "$context `commodity`")
    intensity = get(raw, :intensity, nothing)
    (_is_number(intensity) && isfinite(intensity) && intensity >= 0) ||
        throw(ArgumentError("$context requires a finite, non-negative `intensity` (tonnes of CO2 per unit of $commodity)."))
    locations = Symbol[]
    if haskey(raw, :locations)
        ids = raw[:locations]
        (ids isa AbstractVector && !isempty(ids) && all(x -> x isa Union{Symbol,AbstractString}, ids)) ||
            throw(ArgumentError("$context `locations` must be a non-empty array of location ids."))
        locations = Symbol.(ids)
        allunique(locations) || throw(ArgumentError("$context `locations` contains duplicates."))
    end
    per_asset = get(raw, :per_asset, false)
    per_asset isa Bool || throw(ArgumentError("$context `per_asset` must be true or false."))
    price = get(raw, :price_unmet_policy, nothing)
    isnothing(price) || (_is_number(price) && isfinite(price) && price >= 0) ||
        throw(ArgumentError("$context `price_unmet_policy` must be a finite, non-negative number."))
    excluded = _parse_asset_type_names(get(raw, :exclude_asset_types, Any[]), "$context `exclude_asset_types`")
    return CarbonIntensityStandard(name, commodity, Float64(intensity), locations, per_asset,
                                   isnothing(price) ? nothing : Float64(price), excluded)
end
parse_carbon_intensity_standard(raw_name, raw) =
    throw(ArgumentError("$CARBON_INTENSITY_NAME standard `$raw_name` must be an object."))

function parse_carbon_intensity_allocation(raw)
    raw isa AbstractDict || throw(ArgumentError("$CARBON_INTENSITY_NAME `allocation` must be an object."))
    allocation = OrderedDict{Symbol,OrderedDict{Symbol,Float64}}()
    for (raw_type, raw_shares) in raw
        asset_type = Symbol(raw_type)
        context = "$CARBON_INTENSITY_NAME `allocation` of `$asset_type`"
        get_asset_type(asset_type)
        (raw_shares isa AbstractDict && !isempty(raw_shares)) ||
            throw(ArgumentError("$context must be a non-empty object of commodity shares."))
        shares = OrderedDict{Symbol,Float64}()
        for (raw_commodity, share) in raw_shares
            commodity = _parse_commodity_name(raw_commodity, context)
            (_is_number(share) && isfinite(share) && 0 <= share <= 1) ||
                throw(ArgumentError("$context: the share of `$commodity` must be in [0, 1]."))
            shares[commodity] = Float64(share)
        end
        sum(values(shares)) <= 1 + 1e-9 || throw(ArgumentError("$context: the shares sum to more than 1."))
        allocation[asset_type] = shares
    end
    return allocation
end

# The prices carry 1/S like the node `price_unmet_policy`; intensities and shares are ratios of quantities that both carry 1/S.
function _scale_constraint_config!(ct::CarbonIntensityConstraint, factor::Float64, visited::Set{UInt64})
    (ismissing(ct.config) || objectid(ct) in visited) && return nothing
    push!(visited, objectid(ct))
    standards = map(ct.config.standards) do s
        price = isnothing(s.price_unmet_policy) ? nothing : s.price_unmet_policy * factor
        CarbonIntensityStandard(s.name, s.commodity, s.intensity, s.locations, s.per_asset, price, s.exclude_asset_types)
    end
    ct.config = CarbonIntensityConstraintConfig(standards, ct.config.allocation)
    return nothing
end

########################## Producers and pools ##########################

"""
    CarbonIntensityProducer

An asset counted by a standard: its output edges of the standard's commodity, and its CO2 edges with
their sign in the emissions (+1 into a node, -1 drawn from a node).
"""
struct CarbonIntensityProducer
    asset::AbstractAsset
    output_edges::Vector{AbstractEdge}
    emission_edges::Vector{Tuple{AbstractEdge,Float64}}
end

asset_key(p::CarbonIntensityProducer) = Symbol(id(p.asset))

"""
    carbon_intensity_constraints(system)

Each [`CarbonIntensityConstraint`](@ref) of `system` with its scope: the location id, or `nothing` for the system.
"""
carbon_intensity_constraints(system::System) = vcat(
    Tuple{CarbonIntensityConstraint,Union{Nothing,Symbol}}[(ct, nothing) for ct in system.constraints if ct isa CarbonIntensityConstraint],
    Tuple{CarbonIntensityConstraint,Union{Nothing,Symbol}}[(ct, id(loc)) for loc in system.locations if loc isa Location for ct in loc.constraints if ct isa CarbonIntensityConstraint],
)

has_carbon_intensity(system::System) = !isempty(carbon_intensity_constraints(system))

scope_name(scope::Union{Nothing,Symbol}) = isnothing(scope) ? :system : scope

standard_commodity(s::CarbonIntensityStandard) = commodity_types()[s.commodity]

# A product leaves one of the asset's transformations for a node; CO2 flows are never products.
is_product_edge(e::AbstractEdge) =
    unidirectional(e) && start_vertex(e) isa Transformation && end_vertex(e) isa Node && !(commodity_type(e) <: CO2)

# Emitted CO2: the CO2 family without captured CO2, on an edge with a node at one end.
is_emission_edge(e::AbstractEdge) =
    commodity_type(e) <: CO2 && !(commodity_type(e) <: CO2Captured) &&
    (start_vertex(e) isa Node || end_vertex(e) isa Node)

product_edges(asset::AbstractAsset) = [e for e in get_macro_objs(asset, AbstractEdge) if is_product_edge(e)]

function asset_emission_edges(asset::AbstractAsset)
    edges = Tuple{AbstractEdge,Float64}[]
    for e in get_macro_objs(asset, AbstractEdge)
        is_emission_edge(e) || continue
        context = "$CARBON_INTENSITY_NAME: CO2 edge $(id(e)) of asset $(id(asset))"
        unidirectional(e) || error("$context is bidirectional, so its emissions have no sign")
        (start_vertex(e) isa Node && end_vertex(e) isa Node) && error("$context joins two nodes")
        push!(edges, (e, end_vertex(e) isa Node ? 1.0 : -1.0))
    end
    return edges
end

"""
    carbon_intensity_zone(system, standard, scope)

The locations of `standard`'s zone: the location at location scope, its `locations` at system
scope, or `nothing` for the whole system.
"""
function carbon_intensity_zone(system::System, standard::CarbonIntensityStandard, scope::Union{Nothing,Symbol})
    if !isnothing(scope)
        isempty(standard.locations) || error(
            "$CARBON_INTENSITY_NAME standard `$(standard.name)` at location $scope has `locations`, which are for system scope",
        )
        return Set([scope])
    end
    isempty(standard.locations) && return nothing
    validate_location_ids(system, standard.locations, "$CARBON_INTENSITY_NAME standard `$(standard.name)` `locations`")
    return Set(standard.locations)
end

"""
    carbon_intensity_producers(system, standard, scope; warn = true)

The assets that send the standard's commodity (or a sub-commodity) from a transformation to a node in
the zone, in system order. Errors if an asset's outputs end both inside and outside the zone.
"""
function carbon_intensity_producers(system::System, standard::CarbonIntensityStandard, scope::Union{Nothing,Symbol}; warn::Bool=true)
    C = standard_commodity(standard)
    zone = carbon_intensity_zone(system, standard, scope)
    excluded = [get_asset_type(name) for name in standard.exclude_asset_types]
    producers = CarbonIntensityProducer[]
    unlocated = 0
    for asset in system.assets
        any(T -> asset isa T, excluded) && continue
        outputs = [e for e in product_edges(asset) if commodity_type(e) <: C]
        isempty(outputs) && continue
        if !isnothing(zone)
            locations = [capped_edge_location(e) for e in outputs]
            inside = [!ismissing(l) && l in zone for l in locations]
            if !any(inside)
                unlocated += any(ismissing, locations)
                continue
            end
            all(inside) || error(
                "$CARBON_INTENSITY_NAME standard `$(standard.name)`: asset $(id(asset)) sends $(standard.commodity) both inside and outside the zone",
            )
        end
        push!(producers, CarbonIntensityProducer(asset, outputs, asset_emission_edges(asset)))
    end
    warn && unlocated > 0 && @warn "$CARBON_INTENSITY_NAME standard `$(standard.name)`: $unlocated producer(s) have no location and are not counted"
    return producers
end

function check_carbon_intensity_time_domain(producers::Vector{CarbonIntensityProducer}, standard::CarbonIntensityStandard)
    reference = first(first(producers).output_edges)
    for p in producers, e in vcat(p.output_edges, first.(p.emission_edges))
        (time_interval(e) == time_interval(reference) && subperiods(e) == subperiods(reference) &&
         subperiod_indices(e) == subperiod_indices(reference) &&
         all(subperiod_weight(e, w) == subperiod_weight(reference, w) for w in subperiod_indices(e))) || error(
            "$CARBON_INTENSITY_NAME standard `$(standard.name)` mixes time domains ($(id(e)) vs $(id(reference)))",
        )
    end
    return nothing
end

"""
    carbon_intensity_pools(system, standard, scope; warn = true)

`pool => producers` of `standard`: one pool `:pool` with every producer, or one pool per producer
(keyed by its id) with `per_asset`. Empty when the zone has no producer.
"""
function carbon_intensity_pools(system::System, standard::CarbonIntensityStandard, scope::Union{Nothing,Symbol}; warn::Bool=true)
    producers = carbon_intensity_producers(system, standard, scope; warn)
    pools = OrderedDict{Symbol,Vector{CarbonIntensityProducer}}()
    if isempty(producers)
        warn && @warn "$CARBON_INTENSITY_NAME standard `$(standard.name)` has no producer of $(standard.commodity) in $(scope_name(scope)) in period $(period_index(system)); skipping"
        return pools
    end
    check_carbon_intensity_time_domain(producers, standard)
    if standard.per_asset
        for p in producers
            pools[asset_key(p)] = [p]
        end
    else
        pools[:pool] = producers
    end
    return pools
end

reference_edge(producers::Vector{CarbonIntensityProducer}) = first(first(producers).output_edges)

########################## Allocation shares ##########################

# Commodities measured in MWh (`MacroEnergy.jl` commodity definitions); sub-commodities inherit through `<:`.
const ENERGY_COMMODITIES = (Electricity, Hydrogen, NaturalGas, Coal, Uranium, LiquidFuels, Ammonia, Methanol, Heat, Steam)
is_energy_commodity(C::Type) = any(E -> C <: E, ENERGY_COMMODITIES)

function allocation_entry(asset::AbstractAsset, allocation)
    matches = [(name, shares) for (name, shares) in allocation if asset isa get_asset_type(name)]
    length(matches) > 1 && error(
        "$CARBON_INTENSITY_NAME: asset $(id(asset)) matches several `allocation` entries ($(join(first.(matches), ", ")))",
    )
    return isempty(matches) ? nothing : only(matches)
end

allocation_needed(asset, reason) = error(
    "$CARBON_INTENSITY_NAME: cannot derive energy shares for asset $(id(asset)) (`$(get_type(asset))`), whose products are " *
    "$(join(unique(typesymbol.(commodity_type.(product_edges(asset)))), ", ")): $reason. " *
    "Add an `allocation` entry for `$(get_type(asset))`.",
)

"""
    carbon_intensity_share(producer, standard, allocation)

`(method, share)`: the share of the producer's emissions charged to `standard`, a number or a
`Dict` by time step. `:single` (1) when every product of the asset is of the standard's commodity;
`:input` when an `allocation` entry matches the asset; otherwise `:energy`, from
[`carbon_intensity_energy_share`](@ref).
"""
function carbon_intensity_share(p::CarbonIntensityProducer, standard::CarbonIntensityStandard, allocation)
    C = standard_commodity(standard)
    products = unique(commodity_type.(product_edges(p.asset)))
    entry = allocation_entry(p.asset, allocation)
    if !isnothing(entry)
        type_name, shares = entry
        for k in keys(shares)
            any(P -> P <: commodity_types()[k], products) || error(
                "$CARBON_INTENSITY_NAME: `allocation` of `$type_name` names $k, which asset $(id(p.asset)) does not produce",
            )
        end
        charged = [k for k in keys(shares) if commodity_types()[k] <: C]
        isempty(charged) && error(
            "$CARBON_INTENSITY_NAME: `allocation` of `$type_name` has no share for $(standard.commodity), which asset $(id(p.asset)) produces",
        )
        return (:input, sum(shares[k] for k in charged))
    end
    all(P -> P <: C, products) && return (:single, 1.0)
    return (:energy, carbon_intensity_energy_share(p.asset, C))
end

share_at(share::Real, ::Int) = Float64(share)
share_at(share::AbstractDict, t::Int) = share[t]

"""
    carbon_intensity_energy_share(asset, C)

The share of the asset's output energy that is of commodity `C`, from its balance equations. The
coefficients of the product transformation's equality balances in the built model fix the flows up to
a common factor; the products' part of that ratio vector gives the shares. Errors when the products'
ratio is not fixed, when they leave several transformations, or when they are not all in MWh.
"""
function carbon_intensity_energy_share(asset::AbstractAsset, C::Type)
    products = product_edges(asset)
    all(e -> is_energy_commodity(commodity_type(e)), products) || allocation_needed(asset, "its products are not all measured in MWh")
    transforms = unique(start_vertex.(products))
    length(transforms) == 1 || allocation_needed(asset, "its products leave $(length(transforms)) transformations")
    T = only(transforms)
    time_interval(T) == time_interval(first(products)) || allocation_needed(asset, "its transformation has another time domain")
    edges = [e for e in get_macro_objs(asset, AbstractEdge) if start_vertex(e) === T || end_vertex(e) === T]
    all(unidirectional, edges) || allocation_needed(asset, "a bidirectional edge touches its transformation")
    balances = [i for i in balance_ids(T) if balance_sense(T, i) == :eq]
    product_columns = [findfirst(e -> e === q, edges) for q in products]
    in_commodity = [commodity_type(q) <: C for q in products]
    cache = Dict{Matrix{Float64},Float64}()
    shares = Dict{Int,Float64}()
    for t in time_interval(first(products))
        A = Float64[JuMP.coefficient(get_balance(T, i, t), flow(e, t)) for i in balances, e in edges]
        shares[t] = get!(cache, A) do
            ratio = fixed_product_ratio(A, product_columns)
            isnothing(ratio) && allocation_needed(asset, "its balances do not fix the ratio of its products")
            sum(ratio[in_commodity]) / sum(ratio)
        end
    end
    values_seen = unique(values(shares))
    return length(values_seen) == 1 ? only(values_seen) : shares
end

# Reduced row echelon form of `A` in place, returning the pivot columns.
function _rref!(A::Matrix{Float64}; rtol::Float64=1e-9)
    m, n = size(A)
    tol = rtol * max(1.0, maximum(abs, A; init=0.0))
    pivots = Int[]
    r = 1
    for c in 1:n
        r > m && break
        p = r - 1 + argmax(abs.(A[r:m, c]))
        abs(A[p, c]) <= tol && continue
        A[[r, p], :] = A[[p, r], :]
        A[r, :] ./= A[r, c]
        for i in 1:m
            i == r || (A[i, :] .-= A[i, c] .* A[r, :])
        end
        push!(pivots, c)
        r += 1
    end
    return pivots
end

function _nullspace(A::Matrix{Float64})
    R = copy(A)
    pivots = _rref!(R)
    free = setdiff(1:size(A, 2), pivots)
    N = zeros(size(A, 2), length(free))
    for (k, f) in enumerate(free)
        N[f, k] = 1.0
        for (i, p) in enumerate(pivots)
            N[p, k] = -R[i, f]
        end
    end
    return N
end

"""
    fixed_product_ratio(A, product_columns)

The flows of `product_columns` up to a common positive factor, if the equations `A x = 0` fix their
ratio, else `nothing`.
"""
function fixed_product_ratio(A::Matrix{Float64}, product_columns::Vector{Int})
    P = _nullspace(A)[product_columns, :]
    isempty(P) && return nothing
    length(_rref!(permutedims(P))) == 1 || return nothing
    v = P[:, argmax([sum(abs2, c) for c in eachcol(P)])]
    sum(v) < 0 && (v = -v)
    minimum(v) >= -1e-9 * maximum(abs, v) || return nothing
    return max.(v, 0.0)
end

########################## Model ##########################

budget_name(scope, key::CarbonIntensityKey, period) =
    "vCarbonIntensity_Budget_$(scope_name(scope))_$(key[1])$(key[2] === :pool ? "" : "_$(key[2])")_period$(period)"

standard_by_name(ct::CarbonIntensityConstraint, name::Symbol) = only(s for s in ct.config.standards if s.name == name)

_require_config(ct::CarbonIntensityConstraint) = ismissing(ct.config) && error(
    "$CARBON_INTENSITY_NAME has no configuration; it must be enabled with a config object in the `constraints` block",
)

# A node would otherwise build a policy budget for it (`node.jl`) and fail on the missing `rhs_policy` entry.
function check_carbon_intensity_placement(system::System)
    for n in system.locations
        n isa Node && any(c -> c isa CarbonIntensityConstraint, n.constraints) && error(
            "$CARBON_INTENSITY_NAME is system- or location-scoped and cannot be attached to node $(id(n)); " *
            "configure it in the `constraints` block of `system_data.json` or of a `locations.json` entry",
        )
    end
    return nothing
end

"""
    add_carbon_intensity_budgets!(system, model)

One free budget per subperiod for each pool of every [`CarbonIntensityConstraint`](@ref) of `system`.
They are created with the linking variables, so a Benders subproblem receives them from the planning problem.
Raises if a node carries a `CarbonIntensityConstraint`.
"""
function add_carbon_intensity_budgets!(system::System, model::Model)
    check_carbon_intensity_placement(system)
    for (ct, scope) in carbon_intensity_constraints(system)
        _require_config(ct)
        empty!(ct.budgets)
        # Under Benders, `prepare_carbon_intensity_for_benders!` has already reported the pool warnings once.
        for standard in ct.config.standards, (pool, producers) in carbon_intensity_pools(system, standard, scope; warn=!ct.decomposed)
            key = (standard.name, pool)
            ct.budgets[key] = @variable(
                model,
                [w in subperiod_indices(reference_edge(producers))],
                base_name = budget_name(scope, key, period_index(system)),
            )
        end
    end
    return nothing
end

"""
    add_carbon_intensity_budget_rows!(system, model)

The period row of each pool: the budgets sum to at most 0, or to exactly 0 under Benders. With a
`price_unmet_policy` and no Benders decomposition, a priced slack on this row lets the pool exceed the standard.
"""
function add_carbon_intensity_budget_rows!(system::System, model::Model)
    for (ct, scope) in carbon_intensity_constraints(system)
        empty!(ct.budget_ref)
        for (key, budgets) in ct.budgets
            total = AffExpr(0.0)
            foreach(b -> add_to_expression!(total, b), budgets)
            price = standard_by_name(ct, first(key)).price_unmet_policy
            if !ct.decomposed && !isnothing(price)
                slack = @variable(model, lower_bound = 0.0,
                    base_name = replace(budget_name(scope, key, period_index(system)), "_Budget_" => "_Slack_"))
                ct.slacks[key] = slack
                add_to_expression!(model[:eVariableCost]::AffExpr, price, slack)
                add_to_expression!(total, -1.0, slack)
            end
            # Under Benders the budgets split exactly the standard's allowance, as the node policy budgets do.
            ct.budget_ref[key] = ct.decomposed ? @constraint(model, total == 0) : @constraint(model, total <= 0)
        end
    end
    return nothing
end

@doc raw"""
    add_model_constraint!(ct::CarbonIntensityConstraint, system::System, model::Model)

For every standard and pool, and every subperiod ``w``:

```math
\begin{aligned}
    \sum_{t \in w} W_w \sum_{a} \Big( \alpha_a(t) \sum_{e \in E_a} \sigma_e\, \text{flow}(e, t)
        - I \sum_{q \in Q_a} \text{flow}(q, t) \Big) \leq B_w
\end{aligned}
```

with ``\sum_w B_w \leq s`` in the planning problem (``= 0`` under Benders). ``Q_a`` are the producer's output edges of the
standard's commodity, ``E_a`` its CO2 edges (``\sigma_e = +1`` into a node, ``-1`` drawn from one),
``\alpha_a`` the share of its emissions charged to the standard ([`carbon_intensity_share`](@ref)), ``I``
the standard and ``W_w`` the subperiod weight. The slack ``s \geq 0`` costs `price_unmet_policy` per
tonne and is 0 without one; under Benders it moves to each subperiod row as ``W_w s_w``.
"""
function add_model_constraint!(ct::CarbonIntensityConstraint, system::System, model::Model)
    return build_carbon_intensity!(ct, system, model, nothing)
end

"""
    add_model_constraint!(ct::CarbonIntensityConstraint, location::Location, model::Model)

The same constraint with the location as the zone of every standard.
"""
function add_model_constraint!(ct::CarbonIntensityConstraint, location::Location, model::Model)
    return build_carbon_intensity!(ct, location.system, model, id(location))
end

add_model_constraint!(ct::CarbonIntensityConstraint, y::Union{AbstractEdge,AbstractVertex}, ::Model) = error(
    "$CARBON_INTENSITY_NAME is system- or location-scoped and cannot be attached to $(id(y))",
)

function build_carbon_intensity!(ct::CarbonIntensityConstraint, system::System, model::Model, scope::Union{Nothing,Symbol})
    _require_config(ct)
    ct.constraint_ref = OrderedDict{CarbonIntensityKey,Any}()
    empty!(ct.shares)
    for standard in ct.config.standards, (pool, producers) in carbon_intensity_pools(system, standard, scope; warn=false)
        key = (standard.name, pool)
        haskey(ct.budgets, key) || error("$CARBON_INTENSITY_NAME: no budgets for $key; the linking variables were not added")
        reference = reference_edge(producers)
        balance = Dict(w => AffExpr(0.0) for w in subperiod_indices(reference))
        for p in producers
            share = get!(ct.shares, (standard.name, asset_key(p))) do
                carbon_intensity_share(p, standard, ct.config.allocation)
            end
            for (steps, w) in zip(subperiods(reference), subperiod_indices(reference))
                weight = subperiod_weight(reference, w)
                for t in steps
                    alpha = share_at(last(share), t)
                    for (e, sign) in p.emission_edges
                        add_to_expression!(balance[w], alpha * sign * weight, flow(e, t))
                    end
                    for q in p.output_edges
                        add_to_expression!(balance[w], -standard.intensity * weight, flow(q, t))
                    end
                end
            end
        end
        price = standard.price_unmet_policy
        if ct.decomposed && !isnothing(price)
            slack = @variable(model, [w in subperiod_indices(reference)], lower_bound = 0.0,
                base_name = replace(budget_name(scope, key, period_index(system)), "_Budget_" => "_Slack_"))
            ct.slacks[key] = slack
            for w in subperiod_indices(reference)
                weight = subperiod_weight(reference, w)
                add_to_expression!(model[:eVariableCost]::AffExpr, weight * price, slack[w])
                add_to_expression!(balance[w], -weight, slack[w])
            end
        end
        budgets = ct.budgets[key]
        ct.constraint_ref[key] = @constraint(model, [w in subperiod_indices(reference)], balance[w] <= budgets[w])
    end
    return nothing
end

"""
    prepare_carbon_intensity_for_benders!(system)

Mark every [`CarbonIntensityConstraint`](@ref) of `system` as decomposed, before the subproblems are copied
from it: the priced slack then sits on each subperiod row, so a subproblem stays feasible. The pool warnings
are reported here, once per period; the planning problem and every subproblem then build the pools silently.
"""
function prepare_carbon_intensity_for_benders!(system::System)
    for (ct, scope) in carbon_intensity_constraints(system)
        _require_config(ct)
        foreach(standard -> carbon_intensity_pools(system, standard, scope), ct.config.standards)
        ct.decomposed = true
    end
    return nothing
end

"""
    carbon_intensity_rows_to_relax(system)

The subperiod rows of the standards without a `price_unmet_policy`, for the Benders subproblem slacks.
"""
function carbon_intensity_rows_to_relax(system::System)
    rows = JuMPConstraint[]
    for (ct, _) in carbon_intensity_constraints(system)
        ismissing(ct.constraint_ref) && continue
        for (key, refs) in ct.constraint_ref
            isnothing(standard_by_name(ct, first(key)).price_unmet_policy) || continue
            foreach(r -> push!(rows, r), refs)
        end
    end
    return rows
end

function release_model_references!(ct::CarbonIntensityConstraint)
    invoke(release_model_references!, Tuple{AbstractTypeConstraint}, ct)
    empty!(ct.budgets)
    empty!(ct.budget_ref)
    empty!(ct.slacks)
    return nothing
end
