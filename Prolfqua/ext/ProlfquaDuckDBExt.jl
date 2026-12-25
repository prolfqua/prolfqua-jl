"Parquet files for the readers of Prolfqua.Limpa, loaded with DuckDB.jl."
module ProlfquaDuckDBExt

using DuckDB: DB, DBInterface
using Prolfqua: Limpa

quoted(name) = "\"" * replace(name, "\"" => "\"\"") * "\""

function Limpa.read_parquet_columns(file::String, columns::Vector{String})
    isfile(file) || throw(ArgumentError("file not found: $file"))
    connection = DBInterface.connect(DB, ":memory:")
    try
        source = "read_parquet('" * replace(file, "'" => "''") * "')"
        described = Limpa.DataFrame(DBInterface.execute(connection, "DESCRIBE SELECT * FROM $source"))
        present = intersect(columns, described.column_name)
        Limpa.DataFrame(DBInterface.execute(connection, "SELECT $(join(quoted.(present), ", ")) FROM $source"))
    finally
        DBInterface.close!(connection)
    end
end

end
