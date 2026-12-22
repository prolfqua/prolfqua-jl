.PHONY: test fixtures

# Julia parity tests of Prolfqua.jl against R prolfqua
test:
	cd Prolfqua && julia --project=. -e 'using Pkg; Pkg.test()'

# regenerate the R reference outputs with the installed R prolfqua
fixtures:
	cd Prolfqua && Rscript test/reference/generate_r_fixtures.R
