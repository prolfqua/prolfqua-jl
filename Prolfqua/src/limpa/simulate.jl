# Simulated data with missing values

"True with probability 1 - p."
missing_with(rng::AbstractRNG, prob_missing::Vector{Float64}) = rand(rng, length(prob_missing)) .< prob_missing

"""
    sim_complete_data_cn(n; mean_comp = 6, sd_comp = 1, dpc = (-4, 0.7), rng = default_rng())
        -> (y_complete, is_missing, prob_missing)

`n` complete log-intensities from normal distributions, and which of them the detection curve leaves missing.
"""
function sim_complete_data_cn(n::Integer; mean_comp = 6, sd_comp = 1, dpc = (-4, 0.7), rng::AbstractRNG = default_rng())
    b0, b1 = dpc_parameters(dpc)
    y = [mu + sigma * randn(rng) for (mu, sigma) in recycled(mean_comp, sd_comp; n)]
    prob_missing = plogis.(-(b0 .+ b1 .* y))
    (y_complete = y, is_missing = missing_with(rng, prob_missing), prob_missing = prob_missing)
end

"""
    sim_complete_data_on(n; mean_obs = 6, sd_obs = 1, dpc = (-4, 0.7), rng = default_rng())
        -> (y_complete, is_missing, prob_missing)

As `sim_complete_data_cn`, with normal distributions of the observed values.
"""
function sim_complete_data_on(n::Integer; mean_obs = 6, sd_obs = 1, dpc = (-4, 0.7), rng::AbstractRNG = default_rng())
    b0, b1 = dpc_parameters(dpc)
    moments = recycled(mean_obs, sd_obs; n)
    prob_missing = [plogis(-(b0 + b1 * mu - 0.5 * (b1 * sigma)^2)) for (mu, sigma) in moments]
    is_missing = missing_with(rng, prob_missing)
    y = [(absent ? mu - b1 * sigma^2 : mu) + sigma * randn(rng) for ((mu, sigma), absent) in zip(moments, is_missing)]
    (y_complete = y, is_missing = is_missing, prob_missing = prob_missing)
end

"Intercept of a detection curve that leaves the share `prop_missing` of values uniform on `mu_range` missing."
function intercept_for_missing(prop_missing::Real, mu_range, dpc_slope::Real)
    lo, hi = Float64.(mu_range)
    observed = 1 - Float64(prop_missing)
    nodes, weights = gauss_quad_prob_uniform(16; l = lo, u = hi)
    b0 = qlogis(observed) - dpc_slope * (lo + hi) / 2
    for _ in 1:2
        eta = b0 .+ dpc_slope .* nodes
        b0 -= (r_sum(weights .* plogis.(eta)) - observed) / r_sum(weights .* dlogis.(eta))
    end
    b0
end

"""
    sim_protein_data_set(; n_peptides = 100, n_groups = 2, samples_per_group = 5, peptides_per_protein = 4,
                         mu_range = (2, 10), sigma = 0.6, prop_de = 0.2, fc = 2, dpc_intercept = nothing,
                         dpc_slope = 0.7, prop_missing = 0.4, rng = default_rng()) -> EList

Peptide log-intensities with missing values. The share `prop_de` of proteins changes `fc`-fold between the first two
groups; without `dpc_intercept` about the share `prop_missing` of the values is missing. The annotation has the columns
`Protein` and `DEStatus`, `targets` the `Group`, `other["E_complete"]` the values before the loss. limpa ignores its
argument `sigma` and always takes 0.6.
"""
function sim_protein_data_set(; n_peptides::Integer = 100, n_groups::Integer = 2, samples_per_group::Integer = 5,
                              peptides_per_protein::Integer = 4, mu_range = (2, 10), sigma::Real = 0.6,
                              prop_de::Real = 0.2, fc::Real = 2, dpc_intercept = nothing, dpc_slope::Real = 0.7,
                              prop_missing::Real = 0.4, rng::AbstractRNG = default_rng())
    b0 = dpc_intercept === nothing ? intercept_for_missing(prop_missing, mu_range, dpc_slope) : Float64(dpc_intercept)
    nsamples = n_groups * samples_per_group
    y = range(mu_range[1], mu_range[2]; length = n_peptides) .+ sigma .* randn(rng, n_peptides, nsamples)

    n_proteins = cld(n_peptides, peptides_per_protein)
    protein = [cld(i, peptides_per_protein) for i in 1:n_peptides]
    status = fill("NotDE", n_proteins)
    if n_groups > 1
        changed = randperm(rng, n_proteins)[1:round(Int, prop_de * n_proteins)]
        n_up = cld(length(changed), 2)
        status[changed[1:n_up]] .= "Up"
        status[changed[(n_up+1):end]] .= "Down"
        direction = [status[p] == "Up" ? 1 : status[p] == "Down" ? -1 : 0 for p in protein]
        half = direction .* log2(fc) ./ 2
        y[:, 1:samples_per_group] .-= half
        y[:, (samples_per_group+1):(2*samples_per_group)] .+= half
    end

    prob_missing = plogis.(-(b0 .+ dpc_slope .* y))
    observed = [rand(rng) < p ? NaN : v for (v, p) in zip(y, prob_missing)]
    numbered(prefix, i, n) = prefix * lpad(i, ndigits(n), '0')
    EList(E = observed, genes = [numbered("Peptide", i, n_peptides) for i in 1:n_peptides],
          samples = ["S$j" for j in 1:nsamples],
          annotation = DataFrame(Protein = [numbered("Protein", p, n_proteins) for p in protein],
                                 DEStatus = status[protein]),
          targets = DataFrame(Group = repeat(1:n_groups; inner = samples_per_group)),
          other = Dict("E_complete" => y), parameters = (dpc = (b0, Float64(dpc_slope)),))
end
