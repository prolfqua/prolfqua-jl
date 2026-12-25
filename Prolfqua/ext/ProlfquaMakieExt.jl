"Plots of Prolfqua.Limpa, loaded with Makie.jl (CairoMakie, GLMakie, ...)."
module ProlfquaMakieExt

using Makie
using Prolfqua.Limma: EList, MArrayLM, plogis
using Prolfqua: Limpa

function Limpa.plot_dpc(fit::NamedTuple; jitter::Bool = true, show_start::Bool = false)
    observed_normal = haskey(fit, :mu_obs)
    x = observed_normal ? (fit.mu_obs .+ fit.mu_mis) ./ 2 : fit.mu
    share = fit.n_detected ./ fit.n_samples
    if jitter
        share = share .+ (rand(length(share)) .- 0.5) ./ fit.n_samples
    end
    fig = Figure()
    ax = Axis(fig[1, 1]; title = "Detection probability curve", ylabel = "Detection probability",
              xlabel = observed_normal ? "Log-intensity" : "Average log-intensity")
    scatter!(ax, x, share; markersize = 3, color = :black)
    grid = range(extrema(x)...; length = 200)
    curve(dpc) = plogis.(dpc.beta0 .+ dpc.beta1 .* grid)
    if show_start && observed_normal
        lines!(ax, grid, curve(fit.dpc_start); color = :black, linestyle = :dash, linewidth = 2, label = "Start")
    end
    lines!(ax, grid, curve(fit.dpc); color = :blue, linewidth = 2, label = "Final")
    show_start && observed_normal && axislegend(ax; position = :rb)
    fig
end

function Limpa.plot_ave_vs_mis(y)
    Y = Limpa.expression(y)
    average = Limpa.row_means(Y)
    n_missing = vec(sum(isnan, Y; dims = 2))
    seen = .!isnan.(average)
    fig = Figure()
    ax = Axis(fig[1, 1]; xlabel = "Number of missing values", ylabel = "Average Observed Log-Intensity")
    # range = 0 in R: the whiskers reach the extreme values
    boxplot!(ax, n_missing[seen], average[seen]; range = 0, show_outliers = false)
    fig
end

function Limpa.plot_mds_using_ses(y::EList; kwargs...)
    mds = Limpa.mds_using_ses(y; kwargs...)
    percent(d) = round(Int, 100 * mds.var_explained[d])
    label(d) = "Leading z-statistic dim $d ($(percent(d))%)"
    fig = Figure()
    ax = Axis(fig[1, 1]; xlabel = label(mds.dim_plot[1]), ylabel = label(mds.dim_plot[2]),
              xautolimitmargin = (0.12, 0.12), yautolimitmargin = (0.1, 0.1))
    text!(ax, mds.x, mds.y; text = mds.labels, align = (:center, :center))
    # text alone does not set the limits of the axis
    scatter!(ax, mds.x, mds.y; color = :transparent)
    fig
end

sample_axis(fig, labels; ylabel) =
    Axis(fig[1, 1]; ylabel, xticks = (eachindex(labels), labels),
         xticklabelrotation = length(labels) > 6 ? pi / 2 : 0.0)

function peptide_plot(Y::Matrix{Float64}, labels, step_down::Real)
    shown = Limpa.drop_below(Y, step_down)
    fig = Figure()
    ax = sample_axis(fig, labels; ylabel = "Log-intensity")
    for i in axes(Y, 1)
        lines!(ax, axes(Y, 2), shown[i, :]; color = :blue, linewidth = 1.5)
        scatter!(ax, axes(Y, 2), shown[i, :]; markersize = 11, strokewidth = 1.5, strokecolor = :black,
                 color = [isnan(v) ? :white : :black for v in Y[i, :]])
    end
    fig
end

Limpa.plot_peptides(y::AbstractMatrix; samples = string.(axes(y, 2)), step_down::Real = 0.5) =
    peptide_plot(Limpa.expression(y), samples, step_down)
Limpa.plot_peptides(y::EList, rows::AbstractVector; step_down::Real = 0.5) =
    peptide_plot(Limpa.expression(y[rows]), Limpa.sample_labels(y), step_down)

function Limpa.plot_protein(y::EList, protein)
    row = protein isa AbstractString ? findfirst(==(protein), something(y.genes, String[])) : protein
    row === nothing && throw(ArgumentError("Protein ID not found in y, check input"))
    labels = Limpa.sample_labels(y)
    values = y.E[row, :]
    errors = y.other["standard_error"][row, :]
    fig = Figure()
    ax = sample_axis(fig, labels; ylabel = "Estimated log-intensity")
    errorbars!(ax, eachindex(values), values, errors; whiskerwidth = 10, linewidth = 2, color = :black)
    scatter!(ax, eachindex(values), values; markersize = 14, color = :black)
    fig
end

function Limpa.plot_variance_trend(fit::MArrayLM)
    trend = fit.trend
    trend === nothing && throw(ArgumentError("the fit has no variance trend, see vooma_lm_fit_with_imputation"))
    fig = Figure()
    ax = Axis(fig[1, 1]; title = "vooma variance trend", xlabel = trend.xlabel, ylabel = "Sqrt( standard deviation )")
    scatter!(ax, trend.x, trend.y; markersize = 3, color = :black)
    lines!(ax, trend.line.x, trend.line.y; color = :red, linewidth = 2)
    fig
end

end
