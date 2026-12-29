# lm_impute: per-feature linear models with the missing values entered -----

"""
    LMImputeFacade(weights, lod, detection, borrow_method, df_method)

Per-feature linear model whose missing values enter at or near the limit of detection, so proteins that miss a whole group
get contrasts too (R prolfqua method `"lm_impute"`).

- `weights`: column of per-observation weights, `nothing` for none; a value with weight 0 or without weight is missing
- `lod`: limit of detection, `nothing` to estimate it
- `detection`: a `DetectionModel`, chosen by the parameter `lod_weight`
- `borrow_method`: `"sigma"` borrows the median residual standard deviation, `"vcov"` the median covariance
- `df_method`: `"observed"` keeps a borrower's own residual degrees of freedom, at least 1; `"borrowed"` takes the median
"""
struct LMImputeFacade <: AbstractFacade
    weights::Union{Nothing,String}
    lod::Union{Nothing,Float64}
    detection::DetectionModel
    borrow_method::String
    df_method::String
end

function fit_contrasts(f::LMImputeFacade, lfq::LFQData, modelstr::AbstractString, contrasts::Vector{Pair{String,String}})
    formula, grid = model_input(lfq, modelstr, contrasts; factors = relevant_factor_keys(lfq))
    data = ImputeData(grid, formula, lfq, f.weights)
    warn_negative_weights(grid, data.y, data.w)
    lod = limit_of_detection(data, f.lod)
    moderated_wald_contrasts(fit_imputed(f, data, lod), contrasts, modelstr)
end

"""
Fits of `lm_impute`: `fits` and `designs` as in `FittedFeatures`, and for refits that keep the contrasts of their observed
values the fit of these values in `observed`.
"""
struct ImputedFeatures
    keys::DataFrame
    predictors::Vector{String}
    fits::Vector{Union{Nothing,FeatureFit}}
    designs::Vector{Union{Nothing,SampleDesign}}
    observed::Vector{Union{Nothing,FeatureFit}}
    observed_designs::Vector{Union{Nothing,SampleDesign}}
end

function feature_tests(fitted::ImputedFeatures, i::Int, functions)
    own = functions(something(fitted.designs[i]))
    tests = wald_tests(own.linfct, something(fitted.fits[i]))
    observed_fit = fitted.observed[i]
    observed_fit === nothing && return tests
    observed = functions(something(fitted.observed_designs[i]))
    for (name, test) in zip(observed.names, wald_tests(observed.linfct, observed_fit))
        k = findfirst(==(name), own.names)
        (k === nothing || isnan(test.p_value)) || (tests[k] = test)
    end
    tests
end

"The fits of the observed values, then the refits with the missing values entered, then the borrowed variances."
function fit_imputed(f::LMImputeFacade, data::ImputeData, lod::LimitOfDetection)
    observed = fit_features(data.grid, data.formula, data.y, data.w)
    n = length(observed.fits)
    all(isnothing, observed.fits) && throw(ArgumentError("No feature has an lm fit, so there are no contrasts."))
    singular = [is_singular(observed, i) for i in 1:n]
    sizes = [d === nothing ? 0 : ncoefficients(d) for d in observed.designs]
    needs = singular .| (sizes .< maximum(sizes))
    selected = [refits(f.detection, needs[i], any(isnan, view(data.y, i, :))) for i in 1:n]

    sd = [typical_sd(observed.fits[i], data, i) for i in 1:n]
    weights = cell_weights(f.detection, data, predicted_cells(observed, size(data.y)), sd, lod)
    input = RefitInput(data, weights, selected)
    refit = fit_features(data.grid, data.formula, input.y, input.fit_weight)

    variances = [refit.fits[i] === nothing ? OwnVariance(NaN, 0.0, false) : own_variance(f.detection, refit, data, input, i)
                 for i in 1:n]
    without_variance = [no_residual_variance(observed, data, i) for i in 1:n]
    refitted = .!isnothing.(refit.fits)
    keeps = keeps_observed_contrasts(f.detection) .& refitted .& .!isnothing.(observed.fits)
    borrowers = [refitted[i] ? variances[i].borrows || (keeps[i] && without_variance[i]) :
                 !singular[i] && without_variance[i] for i in 1:n]
    borrowed = any(borrowers) ? borrow_variance(observed, singular, f.borrow_method, f.df_method) : nothing

    observed_fit(i) = borrowed !== nothing && without_variance[i] ? with_borrowed_variance(observed, i, borrowed) :
                      observed.fits[i]
    fits = Vector{Union{Nothing,FeatureFit}}(nothing, n)
    for i in 1:n
        if refitted[i]
            fits[i] = with_entered_values(refit, data, input, i, variances[i], borrowed, lod,
                                          marks_imputed(f.detection, needs[i], any(input.entered[i, :])))
        else
            fits[i] = singular[i] ? observed.fits[i] : observed_fit(i)
        end
    end
    designs = [refitted[i] ? refit.designs[i] : observed.designs[i] for i in 1:n]
    kept = Vector{Union{Nothing,FeatureFit}}([keeps[i] ? observed_fit(i) : nothing for i in 1:n])
    ImputedFeatures(observed.keys, observed.predictors, fits, designs, kept, observed.designs)
end

"No fit, coefficients that cannot be estimated, or fewer than two residual degrees of freedom."
function is_singular(fitted::FittedFeatures, i::Int)
    fit, design = fitted.fits[i], fitted.designs[i]
    (fit === nothing || design === nothing) && return true
    fit.rank < ncoefficients(design) || fit.df_residual < 2
end

"The values the fits predict at the cells of their factor levels, features × samples; NaN elsewhere and for singular designs."
function predicted_cells(fitted::FittedFeatures, dims::Tuple{Int,Int})
    x = fill(NaN, dims)
    for (i, (fit, design)) in enumerate(zip(fitted.fits, fitted.designs))
        (fit === nothing || design === nothing || fit.rank < ncoefficients(design)) && continue
        x[i, design.samples] = design.X * fit.coefficients
    end
    x
end

"Standard deviation of a typical observation; 0, not rounding noise, for a constant response, and NaN without a fit."
function typical_sd(fit::Union{Nothing,FeatureFit}, data::ImputeData, i::Int)
    fit === nothing && return NaN
    level = r_mean(filter(!isnan, data.y[i, :]))
    zero_variance(fit.sigma, level) ? 0.0 : fit.sigma / sqrt(data.typical[i])
end

"The fit has all coefficients and residuals that are only rounding noise."
function no_residual_variance(fitted::FittedFeatures, data::ImputeData, i::Int)
    fit, design = fitted.fits[i], fitted.designs[i]
    (fit === nothing || design === nothing || fit.rank < ncoefficients(design)) && return false
    observed = .!isnan.(data.y[i, design.samples])
    zero_variance(fit.sigma, r_mean(design.X[observed, :] * fit.coefficients))
end

"""
What the refits are fitted on, features × samples: `y` and the three weights with the missing values `entered`; NaN in
`y` for cells and features that take no part.
"""
struct RefitInput
    entered::Matrix{Bool}
    y::Matrix{Float64}
    fit_weight::Matrix{Float64}
    information::Matrix{Float64}
    residual_weight::Matrix{Float64}
    lod_share::Matrix{Float64}
    p_missing::Matrix{Float64}
end

function RefitInput(data::ImputeData, weights::CellWeights, selected::Vector{Bool})
    scaled(w) = ifelse.(weights.entered, w .* data.typical, data.w)
    fit_weight = scaled(weights.fit)
    y = ifelse.(weights.entered, weights.value, data.y)
    y[.!selected, :] .= NaN
    y[isnan.(fit_weight)] .= NaN
    RefitInput(weights.entered .& .!isnan.(y), y, fit_weight, scaled(weights.information), scaled(weights.residual),
               ifelse.(weights.entered, weights.lod_share, 0.0), weights.p_missing)
end

"Residual standard deviation of a refit on the degrees of freedom of its observed values, and whether it borrows instead."
struct OwnVariance
    sigma::Float64
    df::Float64
    borrows::Bool
end

function own_variance(detection::DetectionModel, refit::FittedFeatures, data::ImputeData, input::RefitInput, i::Int)
    fit, design = something(refit.fits[i]), something(refit.designs[i])
    observed = findall(!isnan, data.y[i, :])
    df = Float64(length(observed) - ncoefficients(design))
    predicted = design.X * fit.coefficients
    rss = 0.0
    for (row, j) in enumerate(design.samples)
        isnan(input.y[i, j]) || (rss += input.residual_weight[i, j] * (input.y[i, j] - predicted[row])^2)
    end
    sigma = df < 2 ? NaN : sqrt(rss / df)
    OwnVariance(sigma, df, borrows_sigma(detection, df, zero_variance(sigma, r_mean(data.y[i, observed]))))
end

"Median variance of the non-singular fits with more than one residual degree of freedom."
function borrow_variance(observed::FittedFeatures, singular::Vector{Bool}, borrow_method::String, df_method::String)
    donors = findall(.!singular)
    fits = FeatureFit[something(observed.fits[i]) for i in donors]
    sigma, df = [fit.sigma for fit in fits], [fit.df_residual for fit in fits]
    borrow_method == "sigma" && return lent_variance(sigma, df, df_method)
    names = unique([coefficient_names(something(observed.designs[i])) for i in donors])
    if length(names) > 1
        @warn "the donors of the borrowed covariance have different coefficients; their sigma is borrowed instead"
        return lent_variance(sigma, df, df_method)
    end
    covariances = [fit.scale .* fit.cov_unscaled for fit in fits]
    lent_variance(sigma, df, df_method; names = isempty(names) ? String[] : names[1],
                  covariance = isempty(fits) ? nothing :
                               [median([C[a, b] for C in covariances]) for a in axes(covariances[1], 1),
                                b in axes(covariances[1], 2)])
end

coefficient_names(design::SampleDesign) = String.(vcat(StatsModels.coefnames(design.design.terms)))

"The fit of the observed values of feature `i` with the variance of the donors."
function with_borrowed_variance(observed::FittedFeatures, i::Int, borrowed::BorrowedVariance)
    fit = something(observed.fits[i])
    lent = covariance(borrowed, coefficient_names(something(observed.designs[i])), fit.cov_unscaled)
    FeatureFit(; fit.coefficients, cov_unscaled = lent, fit.null_space, borrowed.sigma, scale = 1.0,
               df_residual = df_residual(borrowed, fit.df_residual), fit.rank, sigma_borrowed = true)
end

"""
The refit of feature `i` with its covariance: from the `information` weights and its own or the borrowed variance, plus
the part from the unknown level of the values entered at the LOD, which all have the same error.
"""
function with_entered_values(refit::FittedFeatures, data::ImputeData, input::RefitInput, i::Int, own::OwnVariance,
                             borrowed::Union{Nothing,BorrowedVariance}, lod::LimitOfDetection, imputed::Bool)
    fit, design = something(refit.fits[i]), something(refit.designs[i])
    rows = findall(j -> !isnan(input.y[i, j]), design.samples)
    samples = design.samples[rows]
    X = design.X[rows, :]
    y, w, entered = input.y[i, samples], input.fit_weight[i, samples], input.entered[i, samples]
    names = coefficient_names(design)
    unscaled = information_covariance(X, input.information[i, samples])
    lender = own.borrows ? borrowed : nothing
    sigma = lender === nothing ? own.sigma : lender.sigma
    vcov = lender === nothing ? sigma^2 .* unscaled : covariance(lender, names, unscaled)

    # coefficients per unit of the LOD, and per unit of each observed value
    units = Matrix{Float64}(I, length(rows), length(rows))[:, .!entered]
    change = ls_fit(X, hcat(input.lod_share[i, samples], units), w).coefficients
    typical = data.typical[i]
    sd = observed_sd(X[.!entered, :], y[.!entered], w[.!entered], typical, sigma / sqrt(typical))
    lod_covariance = feature_tau(lod, sd)^2 .* (change[:, 1] * change[:, 1]')
    lod_covariance[isnan.(vcov)] .= 0
    FeatureFit(; fit.coefficients, cov_unscaled = replace(vcov .+ lod_covariance, NaN => 0.0), fit.null_space, sigma,
               scale = 1.0, df_residual = lender === nothing ? own.df : df_residual(lender, own.df), fit.rank,
               sigma_borrowed = own.borrows, lod_covariance,
               sensitivity = any(entered) ? replace(change[:, 2:end], NaN => 0.0) : nothing,
               lod_imputed = imputed, lod_weight_sum = r_sum(input.p_missing[i, samples][entered]))
end

"Unscaled covariance of the coefficients from a design weighted by information, NaN for coefficients it does not determine."
function information_covariance(X::Matrix{Float64}, information::Vector{Float64})
    fit = ls_fit(X, zeros(size(X, 1)), information)
    unscaled = fill(NaN, size(X, 2), size(X, 2))
    unscaled[fit.kept, fit.kept] = fit.cov_unscaled
    unscaled
end

"Standard deviation of a typical observation from the observed values; `fallback` without residual degrees of freedom."
function observed_sd(X::Matrix{Float64}, y::Vector{Float64}, w::Vector{Float64}, typical::Float64, fallback::Float64)
    fit = ls_fit(X, y, w)
    df = length(y) - fit.rank
    df < 1 ? fallback : sqrt(sum(abs2, fit.effects[(fit.rank+1):end]) / df / typical)
end

register_facade("lm_impute",
                (lfq; lod = nothing, borrow_method = "sigma", df_method = "observed", weights = nr_children_col(lfq),
                 lod_weight = "rescue") ->
                    LMImputeFacade(weights, checked_lod(lod),
                                   DETECTION_MODELS[checked_option("lod_weight", lod_weight,
                                                                   sort(collect(keys(DETECTION_MODELS))))],
                                   checked_option("borrow_method", borrow_method, BORROW_METHODS),
                                   checked_option("df_method", df_method, DF_METHODS));
                label = "Linear model with imputation",
                description = "Estimate missing groups at the detection limit and borrow variance for incomplete fits.",
                imputes = true,
                choices = (df_method = DF_METHODS, borrow_method = BORROW_METHODS,
                           lod_weight = sort(collect(keys(DETECTION_MODELS)))),
                params = (lod = nothing, borrow_method = "sigma", df_method = "observed",
                          weights = "nr_children_col(lfqdata)", lod_weight = "rescue"))
