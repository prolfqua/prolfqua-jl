# Reports of the search software as EList: DIA-NN and Spectronaut (one row per precursor and run), FragPipe and
# MaxQuant (one column per sample)

"The columns `columns` of a parquet file. Its method comes with DuckDB.jl (package extension)."
function read_parquet_columns end

"Those of `columns` that a text file with a header has, all of them for `nothing`."
read_text_columns(file::AbstractString, sep, columns) =
    CSV.read(file, DataFrame; delim = sep, missingstring = ["", "NA"],
             select = columns === nothing ? nothing : ((_, name) -> String(name) in columns))

function read_columns(file::AbstractString, format, sep, columns::Vector{String})
    if format === nothing
        format = endswith(file, ".tsv") ? "tsv" : endswith(file, ".parquet") ? "parquet" :
                 throw(ArgumentError("file doesn't have 'tsv' or 'parquet' extension: specify `format`"))
    end
    format == "tsv" && return read_text_columns(file, sep, columns)
    format == "parquet" || throw(ArgumentError("format must be \"tsv\" or \"parquet\""))
    hasmethod(read_parquet_columns, Tuple{String,Vector{String}}) ||
        throw(ArgumentError("reading parquet files needs DuckDB.jl: add it to your environment, then `using DuckDB`"))
    read_parquet_columns(String(file), columns)
end
read_columns(table::AbstractDataFrame, format, sep, columns::Vector{String}) = table

name_vector(columns) = String.(columns)
name_vector(::Nothing) = String[]
name_vector(column::AbstractString) = [String(column)]

"The `columns` that `table` has, with the `values` that belong to them; a message names the others."
function present_columns(table::AbstractDataFrame, columns, kind::String, values = nothing)
    wanted = name_vector(columns)
    found = in.(wanted, Ref(names(table)))
    all(found) || @info "$kind columns $(join(wanted[.!found], ", ")) not found."
    values === nothing && return wanted[found]
    given = values isa AbstractVector || values isa Tuple ? collect(values) : [values]
    wanted[found], [given[mod1(i, length(given))] for i in eachindex(wanted)][found]
end

"Intensities on the log2 scale with NaN for those not detected, or as they are, 0 for not detected."
intensity_elist(Y::Matrix{Float64}, log::Bool; rest...) = EList(; E = log ? log2_or_missing(Y) : Y, raw = !log, rest...)

"""
    elist_from_long_format(file; run_column, feature_column, intensity_column, format = nothing, sep = '\\t',
                           annotation_columns = nothing, q_columns = nothing, q_cutoffs = 0.01,
                           filter_columns = nothing, filter_values = true, censor_value = nothing,
                           matrix_columns = nothing, log = true, verbose = true) -> EList

Peptide intensities from a table with one row per feature and run: a `.tsv` or `.parquet` file (the latter with
DuckDB.jl loaded) or a DataFrame. Several feature columns are joined with a dot.

- Rows are left out when a value of `q_columns` exceeds its cutoff, a value of `filter_columns` equals its filter
  value, or the intensity is at most `censor_value`
- `annotation_columns` go into the annotation, `matrix_columns` into `other`, 0 where a feature was not detected
- With `log` the values are log2 intensities, NaN for not detected; without it intensities, 0 for not detected
"""
function elist_from_long_format(file; run_column::AbstractString, feature_column, intensity_column::AbstractString,
                                format = nothing, sep = '\t', annotation_columns = nothing, q_columns = nothing,
                                q_cutoffs = 0.01, filter_columns = nothing, filter_values = true,
                                censor_value = nothing, matrix_columns = nothing, log::Bool = true,
                                verbose::Bool = true)
    features = name_vector(feature_column)
    isempty(features) && throw(ArgumentError("At least one feature column must be specified"))
    columns = unique([run_column; features; intensity_column; name_vector(annotation_columns); name_vector(q_columns);
                      name_vector(filter_columns); name_vector(matrix_columns)])
    report = read_columns(file, format, sep, columns)
    for (kind, names_needed) in (("run ID", [run_column]), ("intensity", [intensity_column]), ("feature", features)),
        name in names_needed

        name in names(report) || throw(ArgumentError("$kind column $name not found."))
    end
    annotation = present_columns(report, annotation_columns, "Annotation")
    q_names, cutoffs = present_columns(report, q_columns, "Q-value", q_cutoffs)
    filter_names, unwanted = present_columns(report, filter_columns, "Filter", filter_values)
    matrices = present_columns(report, matrix_columns, "matrix")

    keep = .!ismissing.(report[!, intensity_column])
    function leave_out!(out, what)
        n = count(out .& keep)
        n > 0 && verbose && @info "Filtered $n $what"
        keep .&= .!out
    end
    exceeds(name, cutoff) = coalesce.(report[!, name] .> cutoff, false)
    isempty(q_names) || leave_out!(reduce(.|, exceeds.(q_names, cutoffs)), "q-values above q_cutoffs.")
    matches(name, value) = coalesce.(report[!, name] .== value, false)
    isempty(filter_names) ||
        leave_out!(reduce(.|, matches.(filter_names, unwanted)), "observations based on filter values.")
    censor_value === nothing || leave_out!(coalesce.(report[!, intensity_column] .<= censor_value, false),
                                           "observations below lower intensity limit.")
    report = report[keep, :]

    runs = string.(report[!, run_column])
    ids = length(features) == 1 ? string.(report[!, features[1]]) :
          [join(parts, '.') for parts in zip((report[!, f] for f in features)...)]
    samples = unique(runs)
    genes = unique(ids)
    column = Dict(s => j for (j, s) in enumerate(samples))
    row = Dict(g => i for (i, g) in enumerate(genes))
    cells = [CartesianIndex(row[g], column[s]) for (g, s) in zip(ids, runs)]
    function wide(name)
        M = zeros(length(genes), length(samples))
        M[cells] = [ismissing(v) ? NaN : Float64(v) for v in report[!, name]]
        M
    end
    first_rows = unique(i -> ids[i], eachindex(ids))
    intensity_elist(wide(intensity_column), log; samples, genes,
                    annotation = isempty(annotation) ? nothing : report[first_rows, annotation],
                    other = Dict{String,Matrix}(name => wide(name) for name in matrices))
end

"""
    read_diann(file = "report.parquet"; kwargs...) -> EList

Precursor intensities from the main report of DIA-NN, `.parquet` or `.tsv`. The arguments are those of
`elist_from_long_format`, with DIA-NN's columns as defaults; `q_columns` and `q_cutoffs` choose the precursors.
"""
read_diann(file = "report.parquet"; run_column = "Run", feature_column = "Precursor.Id",
           intensity_column = "Precursor.Normalised",
           annotation_columns = ["Protein.Group", "Protein.Names", "Genes", "Proteotypic"],
           q_columns = ["Q.Value", "Lib.Q.Value", "Lib.PG.Q.Value"], kwargs...) =
    elist_from_long_format(file; run_column, feature_column, intensity_column, annotation_columns, q_columns, kwargs...)

"""
    read_spectronaut(file = "Report.tsv"; run_info = true, kwargs...) -> EList

Precursor intensities from the normal report of Spectronaut, without imputed values. The arguments are those of
`elist_from_long_format`, with Spectronaut's columns as defaults. With `run_info` the result has `targets`, see
`read_spectronaut_run_info`.
"""
function read_spectronaut(file = "Report.tsv"; run_column::AbstractString = "R.FileName",
                          feature_column = ["EG.ModifiedSequence", "FG.Charge"],
                          intensity_column::AbstractString = "EG.TotalQuantity (Settings)",
                          annotation_columns = ["PG.ProteinAccessions", "PG.Genes"],
                          q_columns = ["EG.Qvalue", "PG.Qvalue"], filter_columns = "EG.IsImputed",
                          censor_value = 0, sep = '\t', run_info::Bool = true, kwargs...)
    y = elist_from_long_format(file; format = "tsv", sep, run_column, feature_column, intensity_column,
                               annotation_columns, q_columns, filter_columns, censor_value, kwargs...)
    run_info || return y
    targets = read_spectronaut_run_info(file; sep, run_column)
    update(y; targets = targets[indexin(y.samples, string.(targets[!, run_column])), :])
end

"""
    read_spectronaut_run_info(file = "report.tsv"; sep = '\\t', run_column = "R.FileName",
                              run_info_columns = ["R.Condition", "R.Fraction", "R.Label", "R.Replicate"]) -> DataFrame

One row per run of a Spectronaut report with the columns that describe the run.
"""
function read_spectronaut_run_info(file = "report.tsv"; sep = '\t', run_column::AbstractString = "R.FileName",
                                   run_info_columns = ["R.Condition", "R.Fraction", "R.Label", "R.Replicate"])
    report = read_columns(file, "tsv", sep, [run_column; name_vector(run_info_columns)])
    run_column in names(report) || throw(ArgumentError("run ID column $run_column not found."))
    unique(report[!, [run_column; present_columns(report, run_info_columns, "Run info")]], run_column)
end

"Numbers of the `columns` of `table`, one matrix column each, NaN for missing."
wide_matrix(table::AbstractDataFrame, columns::Vector{String}) =
    isempty(columns) ? throw(ArgumentError("no intensity columns found")) :
    reduce(hcat, [[ismissing(v) ? NaN : Float64(v) for v in table[!, c]] for c in columns])

"EList of a table with one column per sample; on the log scale without the rows that have no value."
function wide_elist(Y::Matrix{Float64}, log::Bool; rest...)
    el = intensity_elist(Y, log; rest...)
    log ? remove_na_rows(el) : el
end

"""
    read_fragpipe(file = "combined_ion.tsv"; sep = '\\t', log = true, peptide_column = ["Modified Sequence", "Charge"],
                  qty_column = nothing, qty_column_key = " Intensity", extra_columns = [...],
                  match_type_key = nothing, maxlfq = false) -> EList

Peptide intensities from FragPipe's `combined_ion.tsv`, `combined_peptide.tsv` or `combined_modified_peptide.tsv`.
Several peptide columns are joined with `_`. Intensity columns are those whose name contains `qty_column_key`, or
with `qty_column_key = nothing` the columns `qty_column`. `match_type_key`, e.g. `" Match Type"`, adds how each value
was found as `other["match_type"]`.
"""
function read_fragpipe(file = "combined_ion.tsv"; sep = '\t', log::Bool = true,
                       peptide_column = ["Modified Sequence", "Charge"], qty_column = nothing,
                       qty_column_key = " Intensity",
                       extra_columns = ["Protein", "Protein ID", "Gene", "Protein Description", "Mapped Proteins"],
                       match_type_key = nothing, maxlfq::Bool = false)
    report = file isa AbstractDataFrame ? file : read_text_columns(file, sep, nothing)
    quantities = quantity_columns(report, qty_column, qty_column_key)
    maxlfq || filter!(!contains("MaxLFQ"), quantities)
    peptides = name_vector(peptide_column)
    issubset(peptides, names(report)) || throw(ArgumentError("peptide column not found: $(join(peptides, ", "))"))
    ids = [join(parts, '_') for parts in zip((report[!, p] for p in peptides)...)]
    allunique(ids) || throw(ArgumentError("Duplicated ion ids from `peptide_column`, check input!"))
    other = Dict{String,Matrix}()
    if match_type_key !== nothing
        found = filter(contains(match_type_key), names(report))
        other["match_type"] = [string(coalesce(report[i, c], "")) for i in axes(report, 1), c in found]
    end
    wide_elist(wide_matrix(report, quantities), log; genes = ids, samples = sample_names(quantities, qty_column_key),
               annotation = report[!, present_columns(report, extra_columns, "Annotation")], other)
end

quantity_columns(table::AbstractDataFrame, qty_column, key) =
    key === nothing ? present_columns(table, qty_column, "Intensity") : filter(contains(key), names(table))
sample_names(columns::Vector{String}, key) = key === nothing ? columns : replace.(columns, key => "")

"""
    read_maxquant(file = "peptides.txt"; sep = '\\t', log = true, peptide_column = "Sequence", qty_column = nothing,
                  qty_column_key = "Intensity ", q_columns = "PEP", q_cutoffs = 0.01, extra_columns = [...]) -> EList

Peptide intensities from MaxQuant's `peptides.txt`, for peptides with all `q_columns` up to their cutoff. The other
arguments are those of `read_fragpipe`.
"""
function read_maxquant(file = "peptides.txt"; sep = '\t', log::Bool = true, peptide_column::AbstractString = "Sequence",
                       qty_column = nothing, qty_column_key = "Intensity ", q_columns = "PEP", q_cutoffs = 0.01,
                       extra_columns = ["Proteins", "Leading razor protein", "Gene names", "Unique (Groups)",
                                        "Protein group IDs"])
    report = file isa AbstractDataFrame ? file : read_text_columns(file, sep, nothing)
    peptide_column in names(report) || throw(ArgumentError("peptide column not found: $peptide_column"))
    quantities = quantity_columns(report, qty_column, qty_column_key)
    q_names, cutoffs = present_columns(report, q_columns, "Q-value", q_cutoffs)
    for (name, cutoff) in zip(q_names, cutoffs)
        report = report[coalesce.(report[!, name] .<= cutoff, false), :]
    end
    wide_elist(wide_matrix(report, quantities), log; genes = string.(report[!, peptide_column]),
               samples = sample_names(quantities, qty_column_key),
               annotation = report[!, present_columns(report, extra_columns, "Annotation")])
end
