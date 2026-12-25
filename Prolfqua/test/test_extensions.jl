# Plots (Makie.jl) and parquet files (DuckDB.jl) of Prolfqua.Limpa. Not part of runtests.jl, because CairoMakie takes
# long to install: `make test-extensions`.

using CairoMakie, DuckDB
using CSV, DataFrames, Prolfqua, Prolfqua.Limpa, Test
using Random: Xoshiro

const FIXTURES = joinpath(@__DIR__, "reference", "fixtures", "limpa")

@testset "parquet" begin
    read(name) = Base.CoreLogging.with_logger(() -> read_diann(joinpath(FIXTURES, name)), Base.CoreLogging.NullLogger())
    tsv = read("diann_report.tsv")
    parquet = read("diann_report.parquet")
    @test isequal(parquet.E, tsv.E)
    @test (parquet.genes, parquet.samples) == (tsv.genes, tsv.samples)
    @test parquet.annotation == tsv.annotation
end

@testset "plots" begin
    peptides = sim_protein_data_set(; n_peptides = 400, rng = Xoshiro(1))
    curve = dpc(peptides)
    proteins = dpc_quant(peptides, "Protein"; dpc = curve)
    design = [i <= 5 ? j == 1 : j == 2 for i in 1:10, j in 1:2] .+ 0.0
    # with a folder in PROLFQUA_PLOTS the plots are kept there
    folder = get(ENV, "PROLFQUA_PLOTS", mktempdir())
    figures = Dict("dpc" => plot_dpc(curve), "dpc_on" => plot_dpc(dpc(peptides; model = "on"); show_start = true),
                   "ave_vs_mis" => plot_ave_vs_mis(peptides), "mds" => plot_mds_using_ses(proteins),
                   "peptides" => plot_peptides(peptides, 41:44), "protein" => plot_protein(proteins, "Protein011"),
                   "variance_trend" => plot_variance_trend(dpc_de(proteins, design)))
    for (name, figure) in figures
        file = joinpath(folder, name * ".png")
        save(file, figure)
        @test filesize(file) > 5000
    end
    @test_throws ArgumentError plot_protein(proteins, "P1")
end
