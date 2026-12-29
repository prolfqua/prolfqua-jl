# "none" and "log2" have the same effect on raw APB inputs. The first entry is the web default.
const NORMALIZATIONS = sort(filter(!=("none"), list_normalization_methods()); by = name -> name != "vsn")
const NORMALIZATION_LABELS = merge(
    Dict(string(name) => entry.label for (name, entry) in pairs(ProlfquaNormalization.normalization_methods())),
    Dict("vsn" => "VSN", "robscale" => "Robust scaling", "robscale_lowcv" => "Robust scaling · low CV",
         "log2" => "Log₂ only"),
)

# One immutable request per workspace. Only the most recent preview is kept,
# outside the APB directory and the list of fitted analyses.
struct PreviewJobs
    guard::ReentrantLock
    busy::Set{String}
    worker::Base.Semaphore
end

PreviewJobs() = PreviewJobs(ReentrantLock(), Set{String}(), Base.Semaphore(1))

function ensure_idle(jobs, root)
    root in jobs.busy && throw(RequestError(409, "Wait for the analysis to finish."))
end

function validate_preview(root, request)
    request isa AbstractDict && issetequal(keys(request), ["samples", "values", "normalization", "calibration"]) &&
        request.values in ("protein", "peptide") && request.calibration isa Bool &&
        request.normalization in NORMALIZATIONS ||
        throw(RequestError(422, "Unknown normalization setting."))
    validate_samples(root, request.samples)
    groups = [get(s, "group", "") for s in request.samples]
    if any(isempty ∘ strip, groups) || length(unique(groups)) < 2
        throw(RequestError(422, "Assign at least two groups in Overview."))
    end
    if request.calibration && any(g -> count(==(g), groups) < 2, unique(groups))
        throw(RequestError(422, "Null splits require two runs in each group."))
    end
end

function submit_preview(jobs, root::String, request)
    validate_preview(root, request)
    name = bytes2hex(rand(RandomDevice(), UInt8, 24))
    job = (; name, state = "queued")
    lock(jobs.guard) do
        ensure_idle(jobs, root)
        write_state(root, "preview.json", job)
        push!(jobs.busy, root)
    end
    Threads.@spawn run_preview(jobs, root, name, request)
    job
end

function run_preview(jobs, root::String, name, request)
    try
        Base.acquire(jobs.worker) do
            write_state(root, "preview.json", (; name, state = "running"))
            preview = normalization_preview(root, request)
            write_state(root, "preview.json", (; name, state = "done", preview))
        end
    catch e
        message = if e isa ArgumentError && !occursin(root, e.msg)
            e.msg
        elseif e isa UnresolvedField
            "The installed catalog cannot resolve the measurement fields for this benchmark."
        else
            @error "Normalization failed" exception_type = typeof(e)
            "Could not compute this normalization."
        end
        write_state(root, "preview.json", (; name, state = "failed", error = message))
    finally
        lock(jobs.guard) do
            delete!(jobs.busy, root)
        end
    end
end

function read_preview(jobs, root::String, name)
    path = joinpath(root, "preview.json")
    lock(jobs.guard) do
        state = isfile(path) ? JSON.parsefile(path) : nothing
        if isnothing(state) || state.name != name
            throw(RequestError(409, "A newer preview has replaced this one."))
        end
        if state.state in ("queued", "running") && !(root in jobs.busy)
            return (; name, state = "failed", error = "The server stopped during normalization.")
        end
        state
    end
end
