# The long table as matrices, features × samples: the input of every modelling method -----

"""
    CellGrid(lfq, predictors; keys = relevant_hierarchy_keys(lfq))

Rows and columns of the feature × sample matrices of `lfq`: `keys` has one row per feature in order of appearance,
`annotation` one row per sample, sorted by name, with its predictor levels as strings. `cells(grid, column)` is the
matrix of a value column.
"""
struct CellGrid
    data::DataFrame
    keys::DataFrame
    annotation::DataFrame
    row::Vector{Int}      # feature and sample of each row of `data`
    column::Vector{Int}
end

function CellGrid(lfq::LFQData, preds::Vector{String}; keys::Vector{String} = relevant_hierarchy_keys(lfq))
    annotation = sample_annotation(lfq, preds)
    column_of = Dict(s => j for (j, s) in enumerate(annotation[!, sample_name(lfq)]))
    column = [column_of[s] for s in string.(lfq.data[!, sample_name(lfq)])]
    ids = unite_keys(lfq.data, keys)
    row_of = Dict(id => i for (i, id) in enumerate(unique(ids)))
    row = [row_of[id] for id in ids]
    allunique(zip(row, column)) ||
        throw(ArgumentError("models need one row per feature and sample; two files have the same `$(sample_name(lfq))`"))
    CellGrid(lfq.data, unique(lfq.data[!, keys]), annotation, row, column)
end

"One row per sample of `lfq`, sorted by name, with its predictor levels as strings."
function sample_annotation(lfq::LFQData, preds::Vector{String})
    annotation = unique(string.(lfq.data[!, vcat(sample_name(lfq), preds)]))
    allunique(annotation[!, sample_name(lfq)]) ||
        throw(ArgumentError("each sample must have one value of each predictor"))
    sort!(annotation, sample_name(lfq))
end

"The values of `column`, features × samples; NaN for missing values and for cells without a row."
function cells(grid::CellGrid, column::String)
    matrix = fill(NaN, nrow(grid.keys), nrow(grid.annotation))
    values = to_nan.(grid.data[!, column])
    for k in eachindex(values)
        matrix[grid.row[k], grid.column[k]] = values[k]
    end
    matrix
end

weight_cells(grid::CellGrid, column::Union{Nothing,String}) = column === nothing ? nothing : cells(grid, column)

"The cells with a row in the long table, observed or not."
function present_cells(grid::CellGrid)
    present = falses(nrow(grid.keys), nrow(grid.annotation))
    for k in eachindex(grid.row)
        present[grid.row[k], grid.column[k]] = true
    end
    present
end

"The level combination of `factors` each sample has, as a number; all samples have one level without factors."
function level_index(annotation::DataFrame, factors::Vector{String})
    isempty(factors) && return ones(Int, nrow(annotation))
    levels = unite_keys(annotation, factors)
    Vector{Int}(indexin(levels, unique(levels)))
end

"For each cell the sum of `values` over the samples of its feature with the same `level`."
function level_sums(values::AbstractMatrix{<:Real}, level::Vector{Int})
    totals = zeros(size(values, 1), maximum(level))
    for j in axes(values, 2), i in axes(values, 1)
        totals[i, level[j]] += values[i, j]
    end
    totals[:, level]
end
