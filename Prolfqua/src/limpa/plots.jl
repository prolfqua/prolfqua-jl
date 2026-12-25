# Data behind limpa's plots; the plots themselves come with Makie.jl (package extension ProlfquaMakieExt)

"""
    mds_using_ses(y; top = 500, dim_plot = (1, 2), gene_selection = "pairwise")
        -> (x, y, labels, var_explained, eigen_values, eigen_vectors, distance_squared, top, gene_selection)

Multidimensional scaling of the samples of a `dpc_quant` result. The squared distance of two samples is the mean of
the `top` largest squared z-statistics between them, of each pair (`"pairwise"`) or of the proteins with the largest
mean over all pairs (`"common"`).
"""
function mds_using_ses(y::EList; top::Integer = 500, dim_plot = (1, 2), gene_selection::String = "pairwise")
    haskey(y.other, "standard_error") || throw(ArgumentError("y should contain standard errors"))
    gene_selection in ("pairwise", "common") ||
        throw(ArgumentError("gene_selection must be \"pairwise\" or \"common\""))
    nsamples = size(y.E, 2)
    nsamples < 3 && throw(ArgumentError("Only $nsamples columns of data: need at least 3"))
    finite = vec(all(isfinite, y.E; dims = 2))
    E = y.E[finite, :]
    variance = y.other["standard_error"][finite, :] .^ 2
    nrows = size(E, 1)
    first_dim, second_dim = dim_plot
    first_dim != second_dim || throw(ArgumentError("dim_plot must specify two dimensions to plot"))
    max(first_dim, second_dim) <= min(nsamples, nrows) ||
        throw(ArgumentError("dim_plot is greater than the number of samples or rows"))
    top = min(top, nrows)

    pairs = [(i, j) for i in 2:nsamples for j in 1:(i-1)]
    z2 = reduce(hcat, [(E[:, i] .- E[:, j]) .^ 2 ./ (variance[:, i] .+ variance[:, j]) for (i, j) in pairs])
    common = sortperm(row_means(z2))[(nrows-top+1):nrows]
    D = zeros(nsamples, nsamples)
    for (k, (i, j)) in enumerate(pairs)
        largest = gene_selection == "pairwise" ? partialsort(z2[:, k], (nrows-top+1):nrows) : z2[common, k]
        D[i, j] = D[j, i] = r_mean(largest)
    end
    m = row_means(D)
    centered = D .- m .- m' .+ r_mean(m)
    decomposition = eigen(Symmetric(-centered ./ 2); sortby = -)
    lambda = max.(decomposition.values, 0)
    for d in (first_dim, second_dim)
        lambda[d] < 1e-13 && @warn "dimension $d is degenerate or all zero"
    end
    coordinates(d) = decomposition.vectors[:, d] .* sqrt(lambda[d])
    (x = coordinates(first_dim), y = coordinates(second_dim), labels = sample_labels(y),
     var_explained = lambda ./ r_sum(lambda), dim_plot = (first_dim, second_dim),
     eigen_values = decomposition.values, eigen_vectors = decomposition.vectors, distance_squared = D, top = top,
     gene_selection = gene_selection)
end

sample_labels(y::EList) = something(y.samples, string.(axes(y.E, 2)))

"`Y` with missing values `step_down` below the smallest value of their row, or of `Y` for a row without values."
function drop_below(Y::Matrix{Float64}, step_down::Real)
    all(isnan, Y) && throw(ArgumentError("y is all missing"))
    lowest = minimum(filter(!isnan, Y))
    below = [minimum(Iterators.filter(!isnan, row); init = Inf) for row in eachrow(Y)]
    [isnan(Y[i, j]) ? (isinf(below[i]) ? lowest : below[i]) - step_down : Y[i, j] for i in axes(Y, 1), j in axes(Y, 2)]
end

"""
    plot_dpc(fit; jitter = true, show_start = false)

Detected share of the samples of each peptide against its log-intensity, with the detection curve; `fit` is the result
of `dpc`, `dpc_cn`, `dpc_on` or `dpc_legacy`. Needs Makie.jl, e.g. `using CairoMakie`, as all plots.
"""
function plot_dpc end

"""
    plot_ave_vs_mis(y)

Average log-intensity of the peptides by number of missing values.
"""
function plot_ave_vs_mis end

"""
    plot_mds_using_ses(y; kwargs...)

Samples of a `dpc_quant` result in two dimensions, see `mds_using_ses`.
"""
function plot_mds_using_ses end

"""
    plot_peptides(y; step_down = 0.5)
    plot_peptides(y::EList, rows; step_down = 0.5)

Log-intensities of the peptides of one protein in each sample. Missing values are open circles, `step_down` below the
smallest value of the peptide.
"""
function plot_peptides end

"""
    plot_protein(y, protein)

Values of one protein of a `dpc_quant` result, given by ID or row number, with their standard errors.
"""
function plot_protein end

"""
    plot_variance_trend(fit)

Square root of the residual standard deviations and their trend, from the result of `dpc_de` or
`vooma_lm_fit_with_imputation`.
"""
function plot_variance_trend end
