.PHONY: test test-apb test-normalization test-extensions jet fixtures fixtures-apb web-deps web test-web test-web-ci compare-web

# Julia parity tests of Prolfqua.jl against R prolfqua
test: test-apb test-normalization
	cd Prolfqua && julia --project=. -e 'using Pkg; Pkg.test()'

test-apb:
	cd prolfquapb && julia --project=. -e 'using Pkg; Pkg.test()'

test-normalization:
	cd Prolfqua/test/normalization && julia --project=. -e 'using Pkg; Pkg.instantiate()'
	cd Prolfqua/test/normalization && julia --project=. run.jl core-first
	cd Prolfqua/test/normalization && julia --project=. run.jl extension-first

# plots (CairoMakie) and parquet files (DuckDB) in a throwaway environment; PROLFQUA_PLOTS=<folder> keeps the plots
test-extensions:
	julia -e 'using Pkg; Pkg.activate(temp = true); Pkg.develop(path = "Prolfqua"); \
	  Pkg.add(["CairoMakie", "DuckDB", "CSV", "DataFrames"]); include("Prolfqua/test/test_extensions.jl")'

# JET static analysis (undefined variables, missing methods) in a throwaway environment
jet:
	julia --project=prolfquapb -e 'using Pkg; Pkg.instantiate(); project = Base.active_project(); \
	  Pkg.activate(temp = true); Pkg.add("JET"); pushfirst!(LOAD_PATH, project); \
	  using JET, Prolfqua, prolfquapb; \
	  for pkg in (Prolfqua, prolfquapb); \
	    r = JET.report_package(pkg; target_modules = (pkg, Prolfqua.Limma, Prolfqua.Limpa)); show(r); \
	    isempty(JET.get_reports(r)) || exit(1); \
	  end'

# regenerate the R reference outputs with the installed R prolfqua, limma and limpa
fixtures: fixtures-apb
	cd Prolfqua && Rscript test/reference/generate_r_fixtures.R
	cd Prolfqua && Rscript test/reference/generate_limma_fixtures.R
	cd Prolfqua && Rscript test/reference/generate_limpa_fixtures.R

fixtures-apb:
	cd prolfquapb && Rscript --vanilla test/reference/generate_r_fixtures.R

# The client comes from prolfquapb-web. The staged examples come from prolfquapb.
web-deps:
	julia --project=web -e 'using Pkg; Pkg.instantiate()'

web: web-deps
	julia --threads=2 --project=web web/server.jl

test-web: web-deps
	julia --threads=2 --project=web web/test/runtests.jl

# Without the staged benchmarks: needs an examples/index.json holding [] and the client in PROLFQUAPB_UI.
test-web-ci: web-deps
	julia --threads=2 --project=web web/test/runtests.jl no-benchmarks

compare-web: web-deps
	julia --threads=2 --project=web web/test/runtests.jl compare

.PHONY: compare-analysis
compare-analysis: web-deps
	@set -e; out=$$(mktemp -d); trap 'rm -rf "$$out"' EXIT; \
	Rscript --vanilla web/test/reference/analysis.R ../prolfquapb/web "$$out"; \
	julia --threads=2 --project=web web/test/analysis.jl "$$out"; \
	Rscript --vanilla web/test/reference/restore.R ../prolfquapb/web "$$out"
