const NAME = r"^[A-Za-z0-9_][A-Za-z0-9_.-]{0,79}\z"
valid_name(x) = x isa String && occursin(NAME, x)
function method_catalog()
    methods = NamedTuple[]
    for name in sort!(collect(keys(list_facades())))
        entry = lookup_facade(name)
        entry.standard_contrasts || continue
        push!(methods, (; name, entry.label, entry.description, entry.package, entry.needs,
                         entry.needs_log, schema = facade_schema(name)))
    end
    methods
end

function input_modes(info, methods = method_catalog())
    modes = NamedTuple[]
    function add(id, label, level, values, needs = "aggregated")
        ids = [m.name for m in methods if m.needs == needs]
        isempty(ids) && return
        preferred = needs == "nested" ? "ropeca_nested" : "lm_impute"
        push!(modes, (; id, label, level, values, methods = ids,
                       defaultMethod = preferred in ids ? preferred : first(ids)))
    end
    if haskey(info.levels, "peptide") || haskey(info.levels, "peptidoform_ion")
        protein = isnothing(get(info, "inference", nothing)) ? "Proteins" : "Prozor groups"
        add("aggregate", "$protein · median polish", "protein", "peptide")
        add("nested", "$protein · nested model", "protein", "peptide", "nested")
        add("peptide", "Peptides", "peptide", "peptide")
    end
    haskey(info.levels, "protein") && add("software", "Proteins · software values", "protein", "protein")
    modes
end

function valid_parameter(prop, value)
    haskey(prop, :enum) && return value in prop.enum
    types = prop.type isa String ? (prop.type,) : prop.type
    isnothing(value) && return "null" in types
    value isa Bool && return "boolean" in types
    value isa String && return "string" in types && length(value) >= get(prop, :minLength, 0)
    value isa Real && isfinite(value) && ("number" in types || ("integer" in types && isinteger(value)))
end

function validate_method(method, methods = method_catalog())
    invalid = RequestError(422, "Invalid method settings.")
    method isa AbstractDict || throw(invalid)
    name = get(method, "name", nothing)
    index = findfirst(m -> m.name == name, methods)
    isnothing(index) && throw(RequestError(422, "Unknown method."))
    properties = methods[index].schema.properties
    for (key, value) in method
        key == "name" && continue
        haskey(properties, key) && valid_parameter(properties[key], value) || throw(invalid)
    end
end

function validate_fit(root, input)
    invalid = RequestError(422, "Invalid analysis request.")
    input isa AbstractDict && issetequal(keys(input), ["samples", "contrasts", "settings"]) || throw(invalid)
    validate_samples(root, input.samples)
    all(r -> !isempty(strip(get(r, "group", ""))), input.samples) || throw(invalid)
    design = prolfquapb.sample_design(input.samples)
    labels = "G_" .* unique(design.labels)
    length(labels) >= 2 || throw(RequestError(422, "Assign every included run to a group."))
    options = input.settings
    options isa AbstractDict && issetequal(keys(options), ["level", "values", "method", "normalization"]) &&
        options.normalization in NORMALIZATIONS || throw(invalid)
    methods = method_catalog()
    validate_method(options.method, methods)
    modes = input_modes(JSON.parsefile(joinpath(root, "info.json")), methods)
    any(m -> options.level == m.level && options.values == m.values && options.method.name in m.methods, modes) ||
        throw(RequestError(422, "Method unavailable for this report and input."))
    terms = Dict(label => Float64.(labels .== label) for label in labels)
    input.contrasts isa Vector && !isempty(input.contrasts) || throw(invalid)
    for item in input.contrasts
        item isa AbstractDict && valid_name(get(item, "name", nothing)) &&
            !haskey(terms, item.name) && get(item, "expression", nothing) isa String &&
            occursin(r"^[A-Za-z0-9_ .()+*/-]+\z", item.expression) || throw(invalid)
        coef = Prolfqua.eval_contrast_expression(item.expression, terms)
        coef isa Vector{Float64} && all(isfinite, coef) && any(!iszero, coef) || throw(invalid)
        terms[item.name] = coef
    end
end

function job_folder(root, name)
    valid_name(name) || throw(RequestError(422, "Invalid analysis name."))
    path = joinpath(root, "jobs", name)
    isfile(joinpath(path, "state.json")) || throw(RequestError(404, "Analysis not found."))
    path
end

function job_states(root)
    dir = joinpath(root, "jobs")
    isdir(dir) || return []
    [JSON.parsefile(joinpath(dir, name, "state.json")) for name in readdir(dir)
        if valid_name(name) && isfile(joinpath(dir, name, "state.json"))]
end

function recover_jobs(store)
    for root in readdir(store; join = true)
        workspace_exists(root) || continue
        for job in job_states(root)
            job.state in ("queued", "running") || continue
            job["state"] = "failed"
            job["error"] = "The server stopped during the analysis."
            write_state(job_folder(root, job.name), "state.json", job)
        end
    end
end

function submit_fit(jobs, root, name, input)
    valid_name(name) || throw(RequestError(422, "Invalid analysis name."))
    validate_fit(root, input)
    folder = joinpath(root, "jobs", name)
    job = (; name, settings = input.settings, state = "queued")
    lock(jobs.guard) do
        ensure_idle(jobs, root)
        ispath(folder) && throw(RequestError(409, "Analysis name already used."))
        mkpath(folder)
        write_state(folder, "request.json", input)
        write_state(folder, "state.json", job)
        push!(jobs.busy, root)
    end
    Threads.@spawn run_fit(jobs, root, folder, job, input)
    job
end

function run_fit(jobs, root, folder, job, input)
    outcome = try
        Base.acquire(jobs.worker) do
            write_state(folder, "state.json", (; job..., state = "running"))
            stats = write_analysis(root, job.name, input)
            (; job..., state = "done", stats...)
        end
    catch e
        @error "Analysis failed" exception_type = typeof(e)
        message = e isa ArgumentError && !occursin(root, e.msg) ? e.msg : "Could not complete the analysis."
        (; job..., state = "failed", error = message)
    end
    lock(jobs.guard) do
        delete!(jobs.busy, root)
        write_state(folder, "state.json", outcome)
    end
end
