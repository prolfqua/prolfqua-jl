function analysis_routes(workspace_route, jobs)
    workspace_route("PUT", "/dea/{name}") do root::AbstractString, req
        reply(submit_fit(jobs, root, HTTP.getparam(req, "name"), parse_body(req)), 202)
    end
    workspace_route("DELETE", "/dea/{name}") do root::AbstractString, req
        lock(jobs.guard) do
            ensure_idle(jobs, root)
            remove_analysis(root, HTTP.getparam(req, "name"))
        end
        reply((deleted = true,))
    end
    workspace_route("GET", "/dea/{name}/{field}") do root::AbstractString, req
        analysis_file(root, req, HTTP.getparam(req, "name"), HTTP.getparam(req, "field"))
    end
    for suffix in ("", "/xlsx")
        workspace_route("GET", "/comparison" * suffix) do root::AbstractString, req
            names = String.(split(get(HTTP.queryparams(HTTP.URI(req.target)), "dea", ""), ','))
            tables = comparison(root, names)
            if isempty(suffix)
                return reply((; (k => NamedTuple.(eachrow(v)) for (k, v) in pairs(tables))...))
            end
            download(root, req, "comparison.xlsx") do out
                XLSX.writetable(out, [String(k) => v for (k, v) in pairs(tables)]; streaming = true)
            end
        end
    end
    workspace_route("GET", "/downloads/{name}") do root::AbstractString, req
        id = HTTP.getparam(req, "name")
        occursin(ID, id) || throw(RequestError(404, "File not found."))
        dir = joinpath(root, "downloads", id)
        isdir(dir) && length(readdir(dir)) == 1 && time() - mtime(dir) < 60 ||
            throw(RequestError(404, "Download expired."))
        file = only(readdir(dir))
        attachment(joinpath(dir, file), file)
    end
    workspace_route("GET", "/download") do root::AbstractString, req
        lock(jobs.guard) do
            ensure_idle(jobs, root)
            download(root, req, "result.parquet.zip") do out
                zip_result(joinpath(root, "result.parquet")::String, out)
            end
        end
    end
end
