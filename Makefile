.PHONY: test test-extensions jet fixtures

# Julia parity tests of Prolfqua.jl against R prolfqua
test:
	cd Prolfqua && julia --project=. -e 'using Pkg; Pkg.test()'

# plots (CairoMakie) and parquet files (DuckDB) in a throwaway environment; PROLFQUA_PLOTS=<folder> keeps the plots
test-extensions:
	julia -e 'using Pkg; Pkg.activate(temp = true); Pkg.develop(path = "Prolfqua"); \
	  Pkg.add(["CairoMakie", "DuckDB", "CSV", "DataFrames"]); include("Prolfqua/test/test_extensions.jl")'

# JET static analysis (undefined variables, missing methods) in a throwaway environment
jet:
	julia -e 'using Pkg; Pkg.activate(temp = true); Pkg.develop(path = "Prolfqua"); Pkg.add("JET"); \
	  using JET, Prolfqua; r = JET.report_package(Prolfqua; target_modules = (Prolfqua, Prolfqua.Limma, Prolfqua.Limpa)); show(r); \
	  isempty(JET.get_reports(r)) || exit(1)'

# regenerate the R reference outputs with the installed R prolfqua, limma and limpa
fixtures:
	cd Prolfqua && Rscript test/reference/generate_r_fixtures.R
	cd Prolfqua && Rscript test/reference/generate_limma_fixtures.R
	cd Prolfqua && Rscript test/reference/generate_limpa_fixtures.R
