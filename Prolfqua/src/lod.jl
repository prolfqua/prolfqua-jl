# Limit of detection and the data an imputing model is fitted on -----

"""
Values and weights an imputing model is fitted on, features × samples. A weight is the number of peptides behind a value,
so a value with weight 0 or without a weight is not an observation: it counts as missing (NaN in `y`). `typical` is the
weight of a typical observation of each feature, the harmonic mean of the weights of its observed values.
"""
struct ImputeData
    grid::CellGrid
    formula::ModelFormula
    factors::Vector{String}   # their level combinations are the groups of the limit of detection
    y::Matrix{Float64}
    w::Matrix{Float64}
    typical::Vector{Float64}
end

function ImputeData(grid::CellGrid, formula::ModelFormula, lfq::LFQData, weights::Union{Nothing,String})
    y = cells(grid, response(lfq))
    if weights === nothing
        w = ones(size(y))
        typical = ones(size(y, 1))
    else
        w = cells(grid, weights)
        y[isnan.(w).|(w.==0)] .= NaN
        typical = typical_weight(y, w)
    end
    ImputeData(grid, formula, relevant_factor_keys(lfq), y, w, typical)
end

function typical_weight(y::Matrix{Float64}, w::Matrix{Float64})
    map(axes(y, 1)) do i
        observed = [j for j in axes(y, 2) if !isnan(y[i, j])]
        1 / r_mean(1 ./ w[i, observed])
    end
end

"""
The limit of detection `lod` of a dataset, and `tau`, the spread of the values near it: a missing value entered at the
LOD stands for a mean unknown by about `tau`.
"""
struct LimitOfDetection
    lod::Float64
    tau::Float64
end

"The unknown level of the LOD values of a feature whose typical observation has the standard deviation `sd`."
feature_tau(lod::LimitOfDetection, sd::Float64) = sqrt(lod.tau * sd)

"""
    limit_of_detection(data, given)

The LOD from the groups seen least often (a group: a feature in one combination of factor levels), or the `given` one.
The values of groups at most half observed are collected, groups seen once first, then twice, and so on, until there are
at least 100; the LOD is their 10% quantile. Without that many, the 5% quantile of the partly observed groups, else the
1% quantile of all values. Rows of the long table with a missing value count as not observed, absent rows do not count.
"""
function limit_of_detection(data::ImputeData, given::Union{Nothing,Float64})
    level = level_index(data.grid.annotation, data.factors)
    measured = .!isnan.(data.y)
    n_measured = level_sums(measured, level)[measured]
    n_samples = level_sums(present_cells(data.grid), level)[measured]
    values = data.y[measured]
    at_most_half = (n_measured .== 1) .| (n_measured .<= n_samples ./ 2)
    partly = (n_measured .== 1) .| (n_measured .< n_samples)
    collected, prob = values, 0.01
    for (tier, tier_prob) in ((at_most_half, 0.1), (partly, 0.05))
        rare = values_of_rare_groups(values[tier], n_measured[tier])
        if rare !== nothing
            collected, prob = rare, tier_prob
            break
        end
    end
    lod = given === nothing ? quantile7(collected, [prob])[1] : given
    LimitOfDetection(lod, sqrt(r_mean((collected .- lod) .^ 2)))
end

"The values of the groups seen once, then twice, and so on, until there are at least `n_values`; `nothing` if there never are."
function values_of_rare_groups(values::Vector{Float64}, n_measured::Vector{Float64}; n_values::Int = 100)
    length(values) < n_values && return nothing
    values[n_measured .<= sort(n_measured)[n_values]]
end

# Borrowed variance -----

"""
Residual variance lent to fits that have none of their own: the median `sigma` of the donors, and with borrow method
`"vcov"` the element-wise median of their covariances, on the coefficients `names`. `df` are the residual degrees of
freedom of the borrowers; `nothing`: each keeps its own, at least 1.
"""
struct BorrowedVariance
    sigma::Float64
    df::Union{Nothing,Float64}
    names::Vector{String}
    covariance::Union{Nothing,Matrix{Float64}}
end

df_residual(borrowed::BorrowedVariance, own::Real) = borrowed.df === nothing ? max(Float64(own), 1.0) : borrowed.df

"""
Covariance of a borrower's coefficients `names`, whose own unscaled covariance is `own`. A borrower with a coefficient the
donors lack takes their sigma (R leaves the variance of that coefficient out, so its standard errors are too small).
"""
function covariance(borrowed::BorrowedVariance, names::Vector{String}, own::Matrix{Float64})
    lent = borrowed.covariance
    (lent === nothing || !issubset(names, borrowed.names)) && return borrowed.sigma^2 .* own
    at = Vector{Int}(indexin(names, borrowed.names))
    lent[at, at]
end

"The variance lent by donors with these residual standard deviations and degrees of freedom."
function lent_variance(sigma::Vector{Float64}, df::Vector{Float64}, df_method::String; names = String[],
                       covariance = nothing)
    isempty(sigma) && throw(ArgumentError("no feature has a fit to borrow the residual variance from"))
    BorrowedVariance(median(sigma), df_method == "borrowed" ? median(df) : nothing, names, covariance)
end

"One of the values an option can take."
function checked_option(name::String, value::AbstractString, allowed)
    value in allowed || throw(ArgumentError("`$name` must be one of $(join(allowed, ", ")), not \"$value\""))
    String(value)
end

checked_lod(lod::Nothing) = nothing
checked_lod(lod::Real) = isfinite(lod) ? Float64(lod) : throw(ArgumentError("`lod` must be `nothing` or a finite number"))
