const NAME = r"^[A-Za-z0-9_][A-Za-z0-9_.-]{0,79}\z"
valid_name(x) = x isa String && occursin(NAME, x)
const CHOICES = Dict("df_method" => ["observed", "borrowed"], "borrow_method" => ["sigma", "vcov"],
                     "lod_weight" => ["rescue", "rescue_empty", "detection", "detection_p0_sample", "tobit", "posterior"])

function method_catalog()
    entries = list_facades()
    map(sort!(collect(keys(entries)))) do name
        props = Dict{String,Any}("name" => Dict("type" => "string", "const" => name))
        for (key, value) in pairs(entries[name])
            k = String(key)
            props[k] = if haskey(CHOICES, k)
                (; type = "string", enum = CHOICES[k], default = value)
            elseif key === :weights
                (; type = ["string", "null"], minLength = 1)
            elseif isnothing(value)
                (; type = ["number", "null"])
            else
                (; type = value isa Bool ? "boolean" : "number", default = value)
            end
        end
        schema = (; type = "object", required = ["name"], properties = props, additionalProperties = false)
        (; name, needs = endswith(name, "_nested") ? "nested" : "aggregated", schema)
    end
end

function validate_method(method)
    invalid = RequestError(422, "Invalid method settings.")
    method isa AbstractDict || throw(invalid)
    name = get(method, "name", nothing)
    entry = get(list_facades(), name, nothing)
    isnothing(entry) && throw(RequestError(422, "Unknown method."))
    for (key, val) in method
        key == "name" && continue
        key in String.(keys(entry)) || throw(invalid)
        default = getproperty(entry, Symbol(key))
        ok = if haskey(CHOICES, key)
            val in CHOICES[key]
        elseif key == "weights"
            isnothing(val) || (val isa String && !isempty(val))
        elseif default isa Bool
            val isa Bool
        else
            (isnothing(default) && isnothing(val)) || (val isa Real && !(val isa Bool) && isfinite(val))
        end
        ok || throw(invalid)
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
        options.level in ("peptide", "protein") && options.values in ("peptide", "protein") &&
        options.normalization in NORMALIZATIONS || throw(invalid)
    validate_method(options.method)
    endswith(options.method.name, "_nested") && (options.level != "protein" || options.values != "peptide") &&
        throw(RequestError(422, "Nested methods need peptide values and protein output."))
    options.level == "peptide" && options.values != "peptide" && throw(invalid)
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
