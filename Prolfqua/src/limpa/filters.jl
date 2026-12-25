# Choice of peptides and proteins

"""
    remove_na_rows(y; nobs_min = 1)

The rows of a matrix or `EList` with at least `nobs_min` observed values.
"""
remove_na_rows(y::AbstractMatrix; nobs_min::Real = 1) = (Y = nan_matrix(y); Y[count_observed(Y).>=nobs_min, :])
remove_na_rows(y::EList; nobs_min::Real = 1) = y[count_observed(y.E).>=nobs_min]
count_observed(Y::Matrix{Float64}) = vec(sum(!isnan, Y; dims = 2))

"""
    filter_by_detection(y; n_samples = 3, n_detections = 1) -> BitVector

Which proteins of a `dpc_quant` result were seen with at least `n_detections` peptides in at least `n_samples` samples.
"""
function filter_by_detection(y::EList; n_samples::Real = 3, n_detections::Real = 1)
    haskey(y.other, "n_observations") || throw(ArgumentError("n_observations not found."))
    vec(sum(y.other["n_observations"] .>= n_detections; dims = 2)) .>= n_samples
end

is_compound(id) = !ismissing(id) && occursin(';', string(id))

"""
    filter_compound_proteins(y, protein_group = "Protein.Group")

The rows of `y` whose protein group is a single protein (no `;` in the ID). `protein_group` is an annotation column of
an `EList` or a vector with one ID per row.
"""
filter_compound_proteins(y::EList, protein_group = "Protein.Group") =
    y[.!is_compound.(row_values(y, protein_group))]
function filter_compound_proteins(y::AbstractMatrix, protein_group::AbstractVector)
    has_missing(protein_group) && throw(ArgumentError("NAs not allowed in protein_group"))
    y[.!is_compound.(protein_group), :]
end

"Proteotypic information (0/1, true/false, or 0/1 as text) as true/false."
function as_proteotypic(values::AbstractVector)
    has_missing(values) && throw(ArgumentError("Need proteotypic information for each peptide!"))
    numbers = [v isa AbstractString ? parse(Int, v) : v for v in values]
    all(in((0, 1)), numbers) ||
        throw(ArgumentError("proteotypic should contain only 0/1 or TRUE/FALSE values"))
    numbers .== 1
end

"""
    filter_non_proteotypic_peptides(y, proteotypic = "Proteotypic")

The proteotypic peptides of `y`. `proteotypic` is an annotation column of an `EList`, dropped from the result, or a
vector with one value per row.
"""
function filter_non_proteotypic_peptides(y::EList, proteotypic = "Proteotypic")
    kept = y[as_proteotypic(row_values(y, proteotypic))]
    annotation = kept.annotation
    annotation === nothing && return kept
    proteotypic isa AbstractString || return kept
    update(kept; annotation = select(annotation, Not(proteotypic)))
end
filter_non_proteotypic_peptides(y::AbstractMatrix, proteotypic::AbstractVector) = y[as_proteotypic(proteotypic), :]

"Rows sorted by protein, then by name, and the number of rows of the protein of each of them."
function rows_by_protein(proteins::AbstractVector, names)
    has_missing(proteins) && throw(ArgumentError("NAs not allowed in protein_group"))
    ids = string.(proteins)
    o = names === nothing ? sortperm(ids) : sortperm(collect(zip(ids, names)))
    n = Dict{String,Int}()
    for id in ids
        n[id] = get(n, id, 0) + 1
    end
    o, [n[ids[i]] for i in o]
end

"""
    filter_singleton_peptides(y, protein_group = "Protein.Group"; min_n_peptides = 2)

The peptides of proteins with at least `min_n_peptides` peptides, sorted by protein and peptide name. An `EList` gets
the annotation column `NPrec`, the number of peptides of the protein.
"""
function filter_singleton_peptides(y::EList, protein_group = "Protein.Group"; min_n_peptides::Real = 2)
    proteins = row_values(y, protein_group)
    o, n = rows_by_protein(proteins, y.genes)
    annotation = y.annotation === nothing ? DataFrame() : copy(y.annotation)
    protein_group isa AbstractString || (annotation[!, "Protein.Group"] = proteins)
    annotation = annotation[o, :]
    annotation[!, "NPrec"] = n
    update(y[o]; annotation)[n.>=min_n_peptides]
end
function filter_singleton_peptides(y::AbstractMatrix, protein_group::AbstractVector; min_n_peptides::Real = 2)
    o, n = rows_by_protein(protein_group, nothing)
    y[o[n.>=min_n_peptides], :]
end
