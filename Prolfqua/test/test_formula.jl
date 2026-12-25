# Model formulas: R's grammar, no evaluation of the string.

using Prolfqua: parse_formula, terms_of

@testset "formula grammar" begin
    parsed(s) = (f = parse_formula(s); (f.intercept, terms_of(f)))
    @test parsed("~ g") == (true, ["g"])
    @test parsed("~g") == (true, ["g"])
    @test parsed("~ 1") == (true, String[])
    for s in ["~ 0 + g", "~ -1 + g", "~ g - 1", "~ g + 0"]
        @test parsed(s) == (false, ["g"])
    end
    @test parsed("~ g - 1 + 1") == (true, ["g"])
    # `:` binds tighter than `*` and `+`; terms by degree, as R's terms()
    @test parsed("~ A + B + A:B") == (true, ["A", "B", "A:B"])
    @test parsed("~ A * B") == (true, ["A", "B", "A:B"])
    @test parsed("~ A:B + B + A") == (true, ["B", "A", "A:B"])
    @test parsed("~ A * B - A:B") == (true, ["A", "B"])
    @test parsed("~ A * B - B:A") == (true, ["A", "B"])
    @test parsed("~ (A + B) * C") == (true, ["A", "B", "C", "A:C", "B:C"])
    @test parsed("~ A * B * C") == (true, ["A", "B", "C", "A:B", "A:C", "B:C", "A:B:C"])
    @test parsed("~ A + A + A:A") == (true, ["A"])
    @test parsed("~ my.group + `odd name`") == (true, ["my.group", "odd name"])
    for s in ["g", "y ~ g", "~", "~ ", "~ g +", "~ + * g", "~ (g", "~ g)", "~ sqrt(g)", "~ 2 * g", "~ 2 + g", "~ g h",
              "~ g / h", "~ (1 | g)", "~ g^2", "~ g; h", "~ g & h", "~ 0 * g"]
        @test_throws ArgumentError parse_formula(s)
    end
end

@testset "a formula is never run as code" begin
    marker = tempname()
    for s in ["~ group_) + (write(\"$marker\", \"injected\")", "~ group_ + write(\"$marker\", \"injected\")",
              "~ group_); write(\"$marker\", \"injected\"); (1"]
        @test_throws ArgumentError parse_formula(s)
        @test !isfile(marker)
    end
end

@testset "R parity of formulas and edge cases: $name" for name in [
    "no_intercept", "minus_one_first", "minus_one_last", "dotted", "two_additive", "two_colon", "two_colon_first",
    "two_no_intercept", "two_minus_term", "two_parentheses", "weights", "features",
    "zero_and_absent"]
    case = CASES[name]
    lfq = LFQData(read_fixture(case["input"]), config_of(case))
    contrasts = [String(k) => String(v) for (k, v) in case["contrasts"]]
    table = get_contrasts(build_contrast_analysis(lfq, case["modelstr"], contrasts))
    test_matches(table, read_fixture(name * "_lm_contrasts"), [relevant_hierarchy_keys(lfq); "contrast"],
                 RESULT_COLUMNS)
end
