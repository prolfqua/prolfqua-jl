# Model formulas: the right-hand side of an R formula on column names. The string is parsed here and never evaluated.
# Julia's own parser cannot be used: it reads `A + B + A:B` as `(A + B + A):B`.

"A parsed right-hand side: whether it has an intercept, and its terms as lists of predictors, ordered as R's `terms()`."
struct ModelFormula
    modelstr::String
    intercept::Bool
    terms::Vector{Vector{String}}
end

"Term labels of a formula, e.g. `[\"A\", \"B\", \"A:B\"]`."
terms_of(f::ModelFormula) = [join(t, ":") for t in f.terms]

"Predictors of a formula in the order of its terms, which is the order of the names in a cell such as `a:b`."
predictors(f::ModelFormula) = unique(reduce(vcat, f.terms; init = String[]))

"Position in the tokens of a formula; `rank` orders its names by first appearance."
mutable struct FormulaParser
    const modelstr::String
    const tokens::Vector{Any}
    const rank::Dict{String,Int}
    position::Int
end

"Part of a formula: its terms, and whether it switches the intercept on or off (`nothing`: neither)."
struct FormulaPart
    terms::Vector{Vector{String}}
    intercept::Union{Nothing,Bool}
end

refuse(p::FormulaParser, why::AbstractString) = throw(ArgumentError("cannot use the formula `$(p.modelstr)`: $why"))
peek_token(p::FormulaParser) = p.position <= length(p.tokens) ? p.tokens[p.position] : nothing
function next_token!(p::FormulaParser)
    token = peek_token(p)
    p.position += 1
    token
end

"""
    parse_formula(modelstr) -> ModelFormula

Parse a right-hand side such as `"~ group_"`, `"~ 0 + group_"` or `"~ Treatment * Background"`. Operators, from the one
that binds tightest: `:` (interaction), `*` (`A * B` is `A + B + A:B`), `+` and `-` (remove a term); `0` and `- 1`
remove the intercept. Names may contain dots; other names go in backticks.
"""
function parse_formula(modelstr::AbstractString)
    text = String(strip(modelstr))
    startswith(text, "~") ||
        throw(ArgumentError("modelstr must be one right-hand-side formula, e.g. `~ group_`, not `$modelstr`"))
    tokens = tokenize_contrast(chop(text; head = 1, tail = 0); operators = "+-*:/|()")
    names = unique(String[t[2] for t in tokens if t isa Tuple && t[1] == :name])
    parser = FormulaParser(text, tokens, Dict(name => k for (k, name) in enumerate(names)), 1)
    '/' in tokens && refuse(parser, "`/` is not supported; write `A + A:B` for `A / B`")
    '|' in tokens && refuse(parser, "random effects (`|`) need a mixed model, which is not implemented")
    formula = parse_sum!(parser)
    peek_token(parser) === nothing || refuse(parser, "use only `+ - * :` and parentheses between column names")
    ModelFormula(text, formula.intercept !== false, sort(formula.terms; by = length))
end

"Parts joined by `+` and `-`."
function parse_sum!(p::FormulaParser)
    total = FormulaPart(Vector{String}[], nothing)
    added = !(peek_token(p) in ('+', '-')) || next_token!(p) == '+'
    while true
        part = parse_product!(p)
        terms = added ? unique(vcat(total.terms, part.terms)) : setdiff(total.terms, part.terms)
        intercept = part.intercept === nothing ? total.intercept : added == part.intercept
        total = FormulaPart(terms, intercept)
        peek_token(p) in ('+', '-') || return total
        added = next_token!(p) == '+'
    end
end

"Parts joined by `*`: their terms and all interactions between them."
function parse_product!(p::FormulaParser)
    left = parse_interaction!(p)
    while peek_token(p) == '*'
        next_token!(p)
        right = parse_interaction!(p)
        left = FormulaPart(unique(vcat(left.terms, right.terms, crossed(p, left, right))), nothing)
    end
    left
end

"Parts joined by `:`: only the interactions between them."
function parse_interaction!(p::FormulaParser)
    left = parse_primary!(p)
    while peek_token(p) == ':'
        next_token!(p)
        left = FormulaPart(crossed(p, left, parse_primary!(p)), nothing)
    end
    left
end

"Every term of `a` combined with every term of `b`."
function crossed(p::FormulaParser, a::FormulaPart, b::FormulaPart)
    a.intercept === nothing && b.intercept === nothing || refuse(p, "0 and 1 can only be added or subtracted")
    unique([sort(union(x, y); by = name -> p.rank[name]) for x in a.terms for y in b.terms])
end

"A column name, 0, 1 or a part in parentheses."
function parse_primary!(p::FormulaParser)
    token = next_token!(p)
    if token == '('
        inner = parse_sum!(p)
        next_token!(p) == ')' || refuse(p, "unbalanced parentheses")
        return inner
    end
    token === nothing && refuse(p, "a column name is missing at the end")
    token isa Tuple || refuse(p, "a column name is missing before `$token`")
    token[1] == :name && return FormulaPart([[token[2]]], nothing)
    token[2] in (0, 1) || refuse(p, "the only numbers allowed are 0 and 1")
    FormulaPart(Vector{String}[], token[2] == 1)
end
