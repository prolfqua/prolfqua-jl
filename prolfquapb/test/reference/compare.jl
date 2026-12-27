# jsonlite encodes empty named character vectors as [].
mapping(x) = Pair{String,String}[k => v for (k, v) in pairs(x)]
function read_args(a)
    (; level = a.level, hierarchy = mapping(a.hierarchy), response = a.response, factors = mapping(a.factors),
       ident_q_value = a.ident_q_value, nr_children = a.nr_children, columns = mapping(a.columns))
end

# Match on run and feature identifiers, and check the run-within-feature order separately.
function compare_table(lfq, expected; atol = 0.0)
    actual = data_long(lfq)
    identifiers = [file_name(lfq); hierarchy_keys(lfq)]
    @test names(actual) == names(expected)
    @test nrow(actual) == nrow(expected)
    @test isequal(actual[!, identifiers], expected[!, identifiers])
    aligned = innerjoin(actual, expected; on = identifiers, validate = (true, true),
                        matchmissing = :equal, renamecols = "" => "_r")
    @test nrow(aligned) == nrow(expected)
    @testset "$name" for name in setdiff(names(expected), identifiers)
        x, y = aligned[!, name], aligned[!, name * "_r"]
        if atol > 0 && Base.nonmissingtype(eltype(x)) <: AbstractFloat
            @test all(isequal(a, b) || (!ismissing(a) && !ismissing(b) && isapprox(a, b; atol))
                      for (a, b) in zip(x, y))
        else
            @test isequal(x, y)
        end
    end
end

function compare_config(lfq, cfg)
    @test file_name(lfq) == cfg.file_name
    @test sample_name(lfq) == cfg.sample_name
    @test hierarchy_keys(lfq) == cfg.hierarchy
    @test lfq.config.hierarchy_depth == cfg.hierarchy_depth
    @test factor_keys(lfq) == cfg.factors
    @test lfq.config.factor_depth == cfg.factor_depth
    @test response(lfq) == cfg.response
    @test lfq.config.ident_q_value == (isempty(cfg.ident_q_value) ? nothing : cfg.ident_q_value)
    @test nr_children_col(lfq) == cfg.nr_children
    @test is_transformed(lfq) == cfg.is_transformed
end
