# Keep model construction independent of HTTP, job state and exports.
function fit_dea(result::ParsedLevels, samples, contrasts; level, values, normalization, method)
    entry = lookup_facade(method.name)
    isnothing(entry) && throw(ArgumentError("Unknown method $(method.name)."))
    nested = entry.needs == "nested"
    level in ("peptide", "protein") && values in ("peptide", "protein") ||
        throw(ArgumentError("Invalid level or input."))
    level == "peptide" && values != "peptide" && throw(ArgumentError("Peptide output needs peptide input."))
    nested && (level != "protein" || values != "peptide") &&
        throw(ArgumentError("Nested models need peptide input and protein output."))
    design = sample_design(samples)
    source = input_level(result, values)
    raw = read_measurements(result, source)
    contaminants = hasproperty(raw.data, :contaminant) ?
        Set(raw.data.protein_Id[coalesce.(raw.data.contaminant, false)]) :
        Set(filter(id -> startswith(id, "CON__"), unique(raw.data.protein_Id)))
    inferred = source != "protein" && haskey(result.levels[source].varm, "fasta_inference")
    assignment = inferred ? "prozor" : "vendor"
    input = dea_input(result, values, design, raw)
    normalized = transform_lfqdata(input; method = normalization)
    modeled = if level == "peptide"
        config = copy(normalized.config)
        config.hierarchy_depth = 2
        LFQData(normalized.data, config; record = normalized.record)
    elseif values == "peptide" && !nested
        aggregate_lfqdata(normalized)
    else
        normalized
    end
    formula = design.paired ? "~ G_ + Subject_" : "~ G_"
    fit = build_contrast_analysis(modeled, formula, contrasts; method)
    stats = get_contrasts(fit)
    isempty(stats) && throw(ArgumentError("No estimable contrasts."))
    stats.contaminant = in.(stats.protein_Id, Ref(contaminants))
    stats.significant = coalesce.((stats.FDR .< 0.1) .& (abs.(stats.estimate) .> 1), false)
    if inferred
        var = result.levels[source].var
        idx = Int.(indexin(stats.protein_Id, var.inferred_protein_assignment))
        for key in ("inferred_winning_proteins", "inferred_subsumed_proteins",
                    "inferred_group_peptide_count", "inferred_group_protein_count")
            stats[!, key] = var[idx, key]
        end
    end
    report = nested ? aggregate_lfqdata(normalized) : modeled
    ids = unique(raw.data[!, hierarchy_keys(raw)[1:min(2, length(hierarchy_keys(raw)))]])
    (; stats, normalized, report, ids, source, assignment, formula, method)
end
