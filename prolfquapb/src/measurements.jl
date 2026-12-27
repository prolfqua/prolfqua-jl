# Measurement selection and filtering shared by previews and fits, as in prolfquapb/R/dea.R.
function derived_axis(result, level, key)
    isempty(result.levels[level].apb["parse"]) &&
        result.manifest["levels"][level]["var"]["key_columns"] == [key]
end

function input_level(result, values)
    ion = "peptidoform_ion"
    if values == "peptide" && (!haskey(result.levels, "peptide") ||
            derived_axis(result, "peptide", "peptide") ||
            (haskey(result.levels, ion) && haskey(result.levels[ion].varm, "fasta_inference")))
        return ion
    end
    values
end

function read_measurements(result, level)
    haskey(result.levels, level) || throw(ArgumentError("The result has no $level level."))
    if derived_axis(result, level, level * "_Id")
        ids = ["protein_Id" => "v:protein_Id"]
        level == "peptide" && push!(ids, "peptide_Id" => "v:peptide_Id")
        children = level == "protein" ? "v:nr_children" : nothing
        return LFQData_from_apb(result; level, hierarchy = ids, response = "X", factors = [], nr_children = children)
    end
    fields = apb_catalog(result).levels[level]
    variables = keys(fields.var)
    layers = keys(fields.layers)
    protein = if level != "protein" && "inferred_protein_assignment" in variables
        "inferred_protein_assignment"
    elseif level == "peptidoform_ion" && !("protein_assignment" in variables)
        "v:Protein_ID"
    else
        "protein_assignment"
    end
    ids = ["protein_Id" => protein]
    level != "protein" && push!(ids, "peptide_Id" => "peptide")
    level == "peptidoform_ion" && push!(ids, "precursor_Id" => "peptidoform_ion")
    children = level == "protein" && "peptide_count" in variables ? "peptide_count" : nothing
    q = level == "peptidoform_ion" && "q_value" in layers ? "q_value" : nothing
    measurement = "intensity" in layers ? "intensity" : "intensity_norm_settings"
    LFQData_from_apb(result; level, hierarchy = ids, response = measurement, factors = [],
                     ident_q_value = q, nr_children = children, columns = ["decoy" => "decoy",
                                                                          "contaminant" => "contaminant"])
end

function sample_design(samples)
    files = String[s["file"] for s in samples]
    names = [isempty(strip(get(s, "name", ""))) ? s["file"] : s["name"] for s in samples]
    allunique(files) || throw(ArgumentError("Annotation has duplicate file names."))
    allunique(names) || throw(ArgumentError("Annotation has duplicate sample names."))
    groups = String[s["group"] for s in samples]
    labels = [replace(replace(g, r"\s" => ""), r"[^\p{L}\p{N}_.]" => "_") for g in groups]
    length(unique(groups)) == length(unique(labels)) ||
        throw(ArgumentError("Different groups produce the same contrast symbol."))
    subjects = String[get(s, "subject", "") for s in samples]
    paired = length(unique(subjects)) > 1 && all(!isempty ∘ strip, subjects) &&
        length(Set(zip(subjects, groups))) == length(unique(subjects)) * length(unique(groups))
    (; files, names = String.(names), groups, labels, subjects, paired)
end

function dea_input(result::ParsedLevels, values, design, lfq = read_measurements(result, input_level(result, values)))
    level = input_level(result, values)
    data = lfq.data
    config = copy(lfq.config)
    y = response(lfq)
    idx = indexin(data[!, "raw.file"], design.files)
    keep = .!isnothing.(idx) .& .!occursin.(r"^(REV_|rev_|DECOY|decoy_|XXX_|reverse_|##)", data.protein_Id)
    hasproperty(data, :decoy) && (keep .&= .!data.decoy)
    qkey = config.ident_q_value
    if !isnothing(qkey)
        q = data[!, qkey]
        keep .&= ismissing.(q) .| (q .<= 0.01)
    end
    keep .&= coalesce.(data[!, y] .>= 4, false)
    data = data[keep, :]
    rows = Int.(idx[keep])
    length(unique(rows)) == length(design.files) || throw(ArgumentError("Exclude runs without measured values."))
    data.sampleName = design.names[rows]
    data.G_ = design.labels[rows]
    config.factors = ["G_"]
    config.factor_depth = 1
    if design.paired
        data.Subject_ = design.subjects[rows]
        push!(config.factors, "Subject_")
    end
    if level == "peptidoform_ion"
        config.hierarchy = ["protein_Id", "peptide_Id"]
        config.ident_q_value = nothing
        cols = ["raw.file"; "sampleName"; config.factors; config.hierarchy]
        data = combine(groupby(data, cols), y => sum => y, y => length => "nr_children")
    end
    sort!(data, [config.hierarchy; "raw.file"])
    LFQData(data, config; record = lfq.record)
end
