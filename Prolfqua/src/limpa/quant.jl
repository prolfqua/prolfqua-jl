# Protein quantification: for each protein an additive model (sample + peptide) of complete normal log-intensities, the
# detection curve for the missing ones, and a normal prior on the protein values; the values are the posterior maximum

"""
Posterior of one protein. The parameters are the protein's value in each sample, then the effects of all peptides but
the last, whose effect is minus their sum.
"""
struct ProteinModel
    y::Matrix{Float64}        # peptides × samples, NaN for missing
    sigma::Matrix{Float64}    # standard deviation of each cell
    b0::Float64
    b1::Float64
    prior_mean::Float64
    prior_sd::Float64
    prior_logfc::Float64
    nodes::Vector{Float64}
    weights::Vector{Float64}
end

nsamples(m::ProteinModel) = size(m.y, 2)
npeptides(m::ProteinModel) = size(m.y, 1)
nparameters(m::ProteinModel) = nsamples(m) + npeptides(m) - 1

"Effect of peptide `p`; `last_effect` is that of the last one."
@inline peptide_effect(m::ProteinModel, beta, p::Int, last_effect::Float64) =
    p < npeptides(m) ? beta[nsamples(m)+p] : last_effect
last_peptide_effect(m::ProteinModel, beta) =
    npeptides(m) == 1 ? 0.0 : -sum(view(beta, (nsamples(m)+1):nparameters(m)))

"Minus twice the log-posterior."
function minus_log_posterior(m::ProteinModel, beta::Vector{Float64})
    n = nsamples(m)
    last_effect = last_peptide_effect(m, beta)
    observed = 0.0
    undetected = 0.0
    @inbounds for s in 1:n, p in 1:npeptides(m)
        mu = beta[s] + peptide_effect(m, beta, p, last_effect)
        if isnan(m.y[p, s])
            undetected += log(missing_probability(m.b0, m.b1, mu, m.sigma[p, s], m.nodes, m.weights))
        else
            observed += ((m.y[p, s] - mu) / m.sigma[p, s])^2
        end
    end
    values = view(beta, 1:n)
    center = r_mean(values)
    observed - 2 * undetected + (center - m.prior_mean)^2 / m.prior_sd^2 +
    sum(v -> (v - center)^2, values) / m.prior_logfc^2
end

"Gradient of `minus_log_posterior`."
function gradient!(G::Vector{Float64}, m::ProteinModel, beta::Vector{Float64})
    n = nsamples(m)
    np = npeptides(m)
    last_effect = last_peptide_effect(m, beta)
    fill!(G, 0)
    @inbounds for s in 1:n, p in 1:np
        mu = beta[s] + peptide_effect(m, beta, p, last_effect)
        d = if isnan(m.y[p, s])
            integrals = missing_integrals(m.b0, m.b1, mu, m.sigma[p, s], m.nodes, m.weights)
            m.b1 * integrals.D / integrals.G
        else
            -(m.y[p, s] - mu) / m.sigma[p, s]^2
        end
        G[s] += d
        if p < np
            G[n+p] += d
        else
            for k in (n+1):(n+np-1)
                G[k] -= d
            end
        end
    end
    values = view(beta, 1:n)
    center = r_mean(values)
    @inbounds for s in 1:n
        G[s] += (center - m.prior_mean) / n / m.prior_sd^2 + (beta[s] - center) / m.prior_logfc^2
    end
    G .*= 2
end

"Matrix of second derivatives of `minus_log_posterior`."
function hessian(m::ProteinModel, beta::Vector{Float64})
    n = nsamples(m)
    np = npeptides(m)
    last_effect = last_peptide_effect(m, beta)
    H = zeros(nparameters(m), nparameters(m))
    curvature = zeros(np, n)
    @inbounds for s in 1:n, p in 1:np
        curvature[p, s] = if isnan(m.y[p, s])
            mu = beta[s] + peptide_effect(m, beta, p, last_effect)
            i = missing_integrals(m.b0, m.b1, mu, m.sigma[p, s], m.nodes, m.weights)
            m.b1^2 * (i.D * i.D - i.G * i.T) / i.G^2
        else
            1 / m.sigma[p, s]^2
        end
    end
    by_peptide = vec(sum(curvature; dims = 2))
    H[(n+1):end, (n+1):end] .= by_peptide[np]
    @inbounds for s in 1:n
        H[s, s] = sum(view(curvature, :, s))
        for p in 1:(np-1)
            H[s, n+p] = H[n+p, s] = curvature[p, s] - curvature[np, s]
        end
    end
    for p in 1:(np-1)
        H[n+p, n+p] += by_peptide[p]
    end
    prior = view(H, 1:n, 1:n)
    prior .+= 1 / n^2 / m.prior_sd^2 - 1 / n / m.prior_logfc^2
    prior[diagind(prior)] .+= 1 / m.prior_logfc^2
    H .*= 2
end

"Diagonal of the inverse of `H` for its first `n` rows, from the Cholesky factor."
function inverse_diagonal(factor::Cholesky{Float64,Matrix{Float64}}, n::Int)
    unit = zeros(size(factor, 1), n)
    unit[diagind(unit)] .= 1
    vec(sum(abs2, factor.L \ unit; dims = 1))
end

"Starting values from complete data: sample means, then the peptide means relative to their mean."
function start_values(complete::AbstractMatrix{Float64})
    size(complete, 1) == 1 && return complete[1, :]
    effects = row_means(Matrix(complete))
    [row_means(permutedims(complete)); (effects.-r_mean(effects))[1:(end-1)]]
end

"The model of one protein and its starting values; peptides without any value become one with their joint weight."
function protein_model(y::AbstractMatrix, sigma::Real, weights, curve, prior_mean, prior_sd, prior_logfc, start)
    Y = nan_matrix(y)
    n = size(Y, 2)
    W = weights === nothing ? ones(size(Y)) : Matrix{Float64}(weights)
    size(W) == size(Y) || throw(ArgumentError("weights must be conformal with y"))
    minimum(W) < 1e-15 && throw(ArgumentError("weights must be positive"))
    empty = findall(vec(all(isnan, Y; dims = 2)))
    if length(empty) > 1
        W[empty[1], :] = sum(W[empty, :]; dims = 1)
        keep = setdiff(axes(Y, 1), empty[2:end])
        Y = Y[keep, :]
        W = W[keep, :]
        # limpa 1.4.2 leaves out the starting value before that of each merged peptide; kept, so that the same
        # optimum is approached from the same side
        start === nothing || (start = start[setdiff(eachindex(start), n - 1 .+ empty[2:end])])
    end
    b0, b1 = dpc_parameters(curve)
    nodes, node_weights = normal_nodes()
    model = ProteinModel(Y, Float64(sigma) ./ sqrt.(W), b0, b1, Float64(prior_mean), Float64(prior_sd),
                         Float64(prior_logfc), nodes, node_weights)
    beta = start === nothing ? start_values(impute_quietly(Y)) : Float64.(start)
    length(beta) == nparameters(model) || throw(ArgumentError("`start` is not correct length"))
    model, beta
end

"Exponential tilting with zeros, and without a warning, for a protein with less than two values."
impute_quietly(Y::Matrix{Float64}) = count(!isnan, Y) < 2 ? [isnan(v) ? 0.0 : v for v in Y] : impute_by_exp_tilt(Y)

"""
    peptides2protein_bfgs(y; sigma = 0.5, weights = nothing, dpc = (-4, 0.7), prior_mean = 6, prior_sd = 10,
                          prior_logfc = 2, newton_polish = true, start = nothing)
        -> (protein_expression, standard_error, value, par, deriv, hessian, counts, converged)

Value of one protein in each sample from its peptides `y` (peptides × samples) by maximum posterior with the BFGS
method, and standard errors from the second derivatives. `sigma` is the residual standard deviation of the additive
model, `newton_polish` adds one Newton step.
"""
function peptides2protein_bfgs(y::AbstractMatrix; sigma::Real = 0.5, weights = nothing, dpc = (-4, 0.7),
                               prior_mean::Real = 6, prior_sd::Real = 10, prior_logfc::Real = 2,
                               newton_polish::Bool = true, start = nothing)
    model, beta = protein_model(y, sigma, weights, dpc, prior_mean, prior_sd, prior_logfc, start)
    out = vmmin(b -> minus_log_posterior(model, b), (G, b) -> gradient!(G, model, b), beta)
    H = hessian(model, out.par)
    factor = cholesky(Symmetric(H))
    deriv = gradient!(zeros(length(out.par)), model, out.par)
    par = newton_polish ? out.par .- factor \ deriv : out.par
    n = nsamples(model)
    (protein_expression = par[1:n], standard_error = sqrt.(2 .* inverse_diagonal(factor, n)),
     value = newton_polish ? minus_log_posterior(model, par) : out.value, par = par, deriv = deriv, hessian = H,
     counts = out.counts, converged = out.converged)
end

"""
    peptides2protein_newton(y; sigma = 0.5, weights = nothing, dpc = (-4, 0.7), prior_mean = 6, prior_sd = 10,
                            prior_logfc = 2, tol = 1e-6, maxit = 10, start = nothing)
        -> (protein_expression, value, deriv, hessian, standard_error, iter, eps)

As `peptides2protein_bfgs`, by Newton's method.
"""
function peptides2protein_newton(y::AbstractMatrix; sigma::Real = 0.5, weights = nothing, dpc = (-4, 0.7),
                                 prior_mean::Real = 6, prior_sd::Real = 10, prior_logfc::Real = 2, tol::Real = 1e-6,
                                 maxit::Int = 10, start = nothing)
    model, beta = protein_model(y, sigma, weights, dpc, prior_mean, prior_sd, prior_logfc, start)
    n = nsamples(model)
    deriv = zeros(length(beta))
    H = zeros(length(beta), length(beta))
    value = Inf
    eps = Inf
    iter = 0
    while iter < maxit
        iter += 1
        previous = value
        value = minus_log_posterior(model, beta)
        value > previous && @warn "Divergence, likelihood increased"
        gradient!(deriv, model, beta)
        H = hessian(model, beta)
        step = H \ deriv
        beta = beta .- step
        eps = dot(deriv, step) / length(model.y)
        eps < tol && break
    end
    (protein_expression = beta[1:n], value = value, deriv = deriv, hessian = H,
     standard_error = sqrt.(2 .* inverse_diagonal(cholesky(Symmetric(H)), n)), iter = iter, eps = eps)
end

"""
    peptides2protein_without_nas(y; sigma = 0.5, weights = nothing, prior_mean = 6, prior_sd = 10, prior_logfc = 2)

Value of one protein in each sample from complete peptide data, where the posterior maximum is a ridge regression.
"""
function peptides2protein_without_nas(y::AbstractMatrix; sigma::Real = 0.5, weights = nothing, prior_mean::Real = 6,
                                      prior_sd::Real = 10, prior_logfc::Real = 2)
    any(isnan, nan_matrix(y)) && throw(ArgumentError("NAs not allowed"))
    model, _ = protein_model(y, sigma, weights, (0.0, 0.0), prior_mean, prior_sd, prior_logfc, nothing)
    # the loss is quadratic: one Newton step from 0 reaches its minimum
    origin = zeros(nparameters(model))
    (-(cholesky(Symmetric(hessian(model, origin))) \ gradient!(similar(origin), model, origin)))[1:nsamples(model)]
end

has_missing(values)::Bool = any(ismissing, values)

"The protein IDs of `n` peptides as text."
function protein_ids(ids::AbstractVector, n::Int)
    has_missing(ids) && throw(ArgumentError("NAs not allowed in protein_id"))
    length(ids) == n || throw(ArgumentError("length of protein_id must agree with row dimension of y"))
    String[string(id) for id in ids]
end

"Rows of each protein: its ID and the range of its peptides, which must be sorted by protein."
function protein_ranges(ids::Vector{String})
    starts = [i for i in eachindex(ids) if i == 1 || ids[i] != ids[i-1]]
    stops = [starts[2:end] .- 1; length(ids)]
    ids[starts], [a:b for (a, b) in zip(starts, stops)]
end

"""
    peptides2proteins(y, protein_id; sigma = 0.5, dpc = (-4, 0.7), prior_mean = 6, prior_sd = 10, prior_logfc = 2,
                      newton_polish = false) -> EList

Values of all proteins from the peptides `y`, one protein ID per row. `sigma` is one residual standard deviation or one
per protein, in sorted order of the IDs. `other` holds `n_observations` and `standard_error`, `annotation` the number
of peptides `NPrec` and the share of observed values `PropObs`.
"""
function peptides2proteins(y::AbstractMatrix, protein_id::AbstractVector; sigma = 0.5, dpc = (-4, 0.7),
                           prior_mean::Real = 6, prior_sd::Real = 10, prior_logfc::Real = 2,
                           newton_polish::Bool = false, samples = nothing)
    given_ids = protein_ids(protein_id, size(y, 1))
    o = sortperm(given_ids)
    ids = given_ids[o]
    Y = nan_matrix(y)[o, :]
    curve = dpc_parameters(dpc)
    proteins, ranges = protein_ranges(ids)
    sigmas = sigma isa Real ? fill(Float64(sigma), length(proteins)) : Float64.(sigma)
    length(sigmas) == length(proteins) ||
        throw(ArgumentError("Length of sigma must equal number of unique proteins"))
    values = zeros(length(proteins), size(Y, 2))
    errors = zero(values)
    detections = zero(values)
    complete = impute_by_exp_tilt(Y; dpc_slope = curve[2], prior_logfc)
    Threads.@threads for k in eachindex(proteins)
        peptides = Y[ranges[k], :]
        nobs = vec(sum(!isnan, peptides; dims = 1))
        start = start_values(view(complete, ranges[k], :))
        # samples without any value start from their common mean
        unseen = findall(==(0), nobs)
        length(unseen) > 1 && (start[unseen] .= r_mean(start[unseen]))
        fit = peptides2protein_bfgs(peptides; sigma = sigmas[k], dpc = curve, prior_mean, prior_sd, prior_logfc,
                                    newton_polish, start)
        values[k, :] = fit.protein_expression
        errors[k, :] = fit.standard_error
        detections[k, :] = nobs
    end
    n_peptides = length.(ranges)
    EList(E = values, genes = proteins, samples = samples,
          annotation = DataFrame(NPrec = n_peptides, PropObs = row_means(detections) ./ n_peptides),
          other = Dict("n_observations" => detections, "standard_error" => errors))
end

"""
    protein_res_var_from_complete_peptide_data(y, protein_id) -> (s2, df_residual)

Residual variance of each protein, in order of appearance, from an additive model (sample + peptide) of its complete
peptide data; NaN for a protein with one peptide.
"""
function protein_res_var_from_complete_peptide_data(y::AbstractMatrix, protein_id::AbstractVector)
    Y = nan_matrix(y)
    any(isnan, Y) && throw(ArgumentError("y should be complete data without NAs"))
    given_ids = protein_ids(protein_id, size(y, 1))
    ids = unique(given_ids)
    rows = Dict(id => Int[] for id in ids)
    for (i, id) in enumerate(given_ids)
        push!(rows[id], i)
    end
    centered = Y .- row_means(Y)
    df = [(size(Y, 2) - 1) * (length(rows[id]) - 1) for id in ids]
    s2 = map(ids, df) do id, d
        block = centered[rows[id], :]
        r_sum((block .- sum(block; dims = 1) ./ size(block, 1)) .^ 2) / d
    end
    (s2 = s2, df_residual = df)
end

"""
    dpc_impute_hyperparam(y; dpc_slope = 0.7, sd_quantile_for_logfc = 0.9) -> (prior_mean, prior_sd, prior_logfc)

Prior mean and standard deviation of the log-intensities of the rows, and prior standard deviation between samples.
"""
dpc_impute_hyperparam(y; dpc_slope::Real = 0.7, sd_quantile_for_logfc::Real = 0.9) =
    row_priors(impute_by_exp_tilt(expression(y); dpc_slope), sd_quantile_for_logfc)

function row_priors(complete::Matrix{Float64}, sd_quantile::Real)
    m = row_means(complete)
    variances = [observed_variance(view(complete, i, :), m[i]) for i in eachindex(m)]
    (prior_mean = r_mean(m), prior_sd = standard_deviation(m),
     prior_logfc = sqrt(quantile7(variances, [sd_quantile])[1]))
end

"""
    dpc_quant_hyperparam(y, protein_id; dpc_slope = 0.7, sd_quantile_for_logfc = 0.9, robust = false)
        -> (prior_mean, prior_sd, prior_logfc, sigma)

Priors of `dpc_quant`, with the moderated residual standard deviation `sigma` of each protein, in sorted order of the
protein IDs.
"""
function dpc_quant_hyperparam(y, protein_id::AbstractVector; dpc_slope::Real = 0.7, sd_quantile_for_logfc::Real = 0.9,
                              robust::Bool = false)
    ids = string.(protein_id)
    o = sortperm(ids)
    complete = impute_by_exp_tilt(expression(y)[o, :]; dpc_slope)
    residual = protein_res_var_from_complete_peptide_data(complete, ids[o])
    moderated = squeeze_var(residual.s2, residual.df_residual; robust)
    (; row_priors(complete, sd_quantile_for_logfc)..., sigma = sqrt.(moderated.var_post))
end

"The given curve, or one with slope `dpc_slope` and the intercept estimated from `y`."
curve_or_default(y::EList, dpc, dpc_slope::Real) =
    dpc === nothing ? (estimate_dpc_intercept(y; dpc_slope), Float64(dpc_slope)) : dpc_parameters(dpc)

"A column of the annotation by name, or a vector with one value per row."
function row_values(y::EList, x::AbstractString)
    annotation = y.annotation
    annotation === nothing && throw(ArgumentError("y has no annotation"))
    x in names(annotation) || throw(ArgumentError("Column \"$x\" not found in the annotation"))
    annotation[!, x]
end
function row_values(y::EList, x::AbstractVector)
    length(x) == size(y.E, 1) || throw(ArgumentError("one value per row of y is needed"))
    x
end

"""
    dpc_quant(y, protein_id = "Protein.Group"; dpc = nothing, dpc_slope = 0.8, sd_quantile_for_logfc = 0.9,
              robust = false) -> EList

Protein values and standard errors from peptide log-intensities `y` (`EList`, or a matrix with NaN or `missing`) by
maximum posterior. `protein_id` is an annotation column or one ID per peptide. `dpc` is the result of the function
`dpc` or a pair of intercept and slope; without it the intercept is estimated for the slope `dpc_slope`.

`E` has one row per protein, sorted by ID, without missing values; `other["standard_error"]` and
`other["n_observations"]` its standard errors and numbers of observed peptides. Data with one peptide per protein go
to `dpc_quant_by_row`.
"""
function dpc_quant(y::EList, protein_id = "Protein.Group"; dpc = nothing, dpc_slope::Real = 0.8,
                   sd_quantile_for_logfc::Real = 0.9, robust::Bool = false)
    y = log_scale(y)
    ids = protein_ids(row_values(y, protein_id), size(y.E, 1))
    curve = curve_or_default(y, dpc, dpc_slope)
    if y.annotation !== nothing && protein_id isa AbstractString
        y = update(y; annotation = select(y.annotation, Not(protein_id)))
    end
    if allunique(ids)
        @info "All proteins have exactly one peptide: calling dpc_quant_by_row() instead"
        return dpc_quant_by_row(y; dpc = curve, sd_quantile_for_logfc)
    end
    o = sortperm(ids)
    ids = ids[o]
    y = y[o]
    h = dpc_quant_hyperparam(y, ids; dpc_slope = curve[2], sd_quantile_for_logfc, robust)
    prior = (prior_mean = h.prior_mean, prior_sd = max(h.prior_sd, 1.0), prior_logfc = max(h.prior_logfc, 1.0))
    proteins = peptides2proteins(y.E, ids; sigma = h.sigma, dpc = curve, prior..., samples = y.samples)
    update(proteins; targets = y.targets, parameters = (dpc = curve, prior...),
           annotation = hcat(protein_annotation(y.annotation, ids), proteins.annotation))
end

dpc_quant(y::AbstractMatrix, protein_id::AbstractVector; kwargs...) =
    dpc_quant(EList(E = nan_matrix(y)), protein_id; kwargs...)

"Annotation columns that have one value per protein, one row per protein; `ids` sorted."
function protein_annotation(annotation::Union{Nothing,DataFrame}, ids::Vector{String})
    annotation === nothing && return DataFrame()
    _, ranges = protein_ranges(ids)
    constant = [c for c in names(annotation)
                if !(c in ("NPrec", "PropObs")) &&
                   all(r -> all(isequal(annotation[first(r), c]), view(annotation, r, c)), ranges)]
    annotation[first.(ranges), constant]
end

"""
    dpc_quant_by_row(y; dpc = nothing, dpc_slope = 0.8, sd_quantile_for_logfc = 0.9) -> EList

As `dpc_quant` with one peptide per protein: the observed values nearly unchanged, the missing ones at their posterior
maximum, with standard errors. Rows keep their order.
"""
function dpc_quant_by_row(y::EList; dpc = nothing, dpc_slope::Real = 0.8, sd_quantile_for_logfc::Real = 0.9)
    y = log_scale(y)
    curve = curve_or_default(y, dpc, dpc_slope)
    prior = dpc_impute_hyperparam(y; dpc_slope = curve[2], sd_quantile_for_logfc)
    # row numbers of one width, so that sorting keeps the order
    rows = lpad.(axes(y.E, 1), ndigits(size(y.E, 1)), '0')
    quantified = peptides2proteins(y.E, rows; sigma = 0.01, dpc = curve, prior..., samples = y.samples)
    observed = select(quantified.annotation, "PropObs")
    update(quantified; genes = y.genes, targets = y.targets, parameters = (dpc = curve, prior...),
           annotation = y.annotation === nothing ? observed : hcat(y.annotation, observed; makeunique = true))
end

dpc_quant_by_row(y::AbstractMatrix; kwargs...) = dpc_quant_by_row(EList(E = nan_matrix(y)); kwargs...)
