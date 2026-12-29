module ProlfquaNormalizationExt

using Prolfqua
using Prolfqua: CellGrid, cells, to_missing, with_response
using ProlfquaNormalization: normalization_methods

function transform_matrix(lfq::LFQData, method::String)
    entry = normalization_methods()[Symbol(method)]
    raw = !is_transformed(lfq)
    !raw && entry.input_scale == "raw" && throw(ArgumentError("$method needs raw intensities."))
    grid = CellGrid(lfq, String[]; keys = hierarchy_keys(lfq))
    x = cells(grid, response(lfq))
    if raw
        any(<(0), x) && throw(ArgumentError("Raw intensities must be nonnegative."))
        x[x .== 0] .= NaN
        entry.input_scale == "log2" && (x .= log2.(x))
    end
    values = entry.fun(x)
    entry.output_scale == "raw" && (values .= log2.(values))
    data = copy(lfq.data)
    base = response(lfq) * "_" * method
    column = base
    i = 0
    while hasproperty(data, column)
        i += 1
        column = base * "." * string(i)
    end
    data[!, column] = [to_missing(values[i, j]) for (i, j) in zip(grid.row, grid.column)]
    result = with_response(lfq, data, column)
    push!(result.record, (call = "transform_lfqdata", args = (method = method, output_scale = "log2")))
    result
end

end
