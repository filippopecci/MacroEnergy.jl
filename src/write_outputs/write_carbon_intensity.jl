empty_carbon_intensity_results() =
    DataFrame(standard = String[], emissions = Float64[], output = Float64[], slack = Union{Missing,Float64}[])

"""
    carbon_intensity_results(system, scaling)

The charged emissions, output and slack of each carbon intensity standard over the subperiods of
`system`, in original units. A Benders subproblem gives its own subperiods; the slack is `missing`
for a standard without a price.
"""
function carbon_intensity_results(system::System, scaling::Float64)
    df = empty_carbon_intensity_results()
    for ct in system.constraints
        ct isa CarbonIntensityConstraint || continue
        for standard in carbon_intensity_standards(ct)
            haskey(ct.emissions, standard.name) || continue
            slack = haskey(ct.slack, standard.name) ? scaling * value(ct.slack[standard.name]) : missing
            push!(df, (String(standard.name), scaling * value(ct.emissions[standard.name]),
                scaling * value(ct.output[standard.name]), slack))
        end
    end
    return df
end

"""
    write_carbon_intensity(file_path, system, results, scaling, var_cost_discount)

Write one row per carbon intensity standard of `system`: its commodity and intensity, the charged
emissions and output summed over `results` (one [`carbon_intensity_results`](@ref) table per Benders
subproblem, or one for the whole model), the realised intensity, the slack and the price, which is
the dual of the period row in currency per tonne.
"""
function write_carbon_intensity(file_path::AbstractString, system::System, results::AbstractVector{DataFrame},
    scaling::Float64, var_cost_discount::Float64)
    @info "Writing carbon intensity results to $file_path"
    all_results = reduce(vcat, results; init = empty_carbon_intensity_results())
    totals = Dict(r.standard => r for r in eachrow(combine(groupby(all_results, :standard),
        :emissions => sum => :emissions, :output => sum => :output, :slack => sum => :slack)))
    df = DataFrame(standard = String[], commodity = String[], intensity = Float64[], emissions = Float64[],
        output = Float64[], realised_intensity = Float64[], slack = Union{Missing,Float64}[], price = Float64[])
    for ct in system.constraints
        ct isa CarbonIntensityConstraint || continue
        for standard in carbon_intensity_standards(ct)
            haskey(ct.period_ref, standard.name) || continue
            r = totals[String(standard.name)]
            price = -scaling * dual_or_nan(ct.period_ref[standard.name]) / var_cost_discount
            push!(df, (String(standard.name), String(standard.commodity), standard.intensity, r.emissions, r.output,
                r.emissions / r.output, r.slack, price))
        end
    end
    write_dataframe(file_path, df)
    return nothing
end
