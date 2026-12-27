# Compare the numeric payload consumed by the unchanged TypeScript diagnostics.
function compare_preview(p, r)
    @test p.features == r.features
    for field in ("before", "after")
        @test length(p[field]) == length(r[field])
        for (c, target) in zip(p[field], r[field])
            @test c.x == target.x
            @test all(isapprox.(c.y, target.y; rtol = 1e-4, atol = 1e-13))
        end
    end
    @test p.meanBefore == r.meanBefore
    @test p.meanAfter == r.meanAfter
    @test p.spread == r.spread
    for field in ("trendBefore", "trendAfter")
        @test all(isapprox.(p[field].x, r[field].x; atol = 1e-10))
        @test all(isapprox.(p[field].y, r[field].y; atol = 1e-10))
    end
    for field in ("features", "missing", "observed", "imputed")
        @test p.views[field] == r.views[field]
    end
    for field in ("pca", "filledPca")
        a, b = p.views[field], r.views[field]
        @test a.features == b.features && a.variance == b.variance
        for pc in 1:2
            # The direction of a singular vector is arbitrary.
            x, y = getindex.(a.coords, pc), getindex.(b.coords, pc)
            @test min(maximum(abs.(x - y)), maximum(abs.(x + y))) < 1e-6
        end
    end
    @test p.check.used == r.check.used && p.check.sampled == r.check.sampled
    @test p.check.eta ≈ r.check.eta
    if haskey(r.check, "null")
        for key in ("splits", "fdr", "p05", "ks")
            @test p.check.null[key] ≈ r.check.null[key]
        end
    end
end

function wait_preview(url, name)
    deadline = time() + 150
    while time() < deadline
        state = JSON.parse(HTTP.get("$url/$name").body)
        @assert state.name == name
        state.state in ("queued", "running") || return state
        sleep(0.2)
    end
    error("Normalization timed out")
end

function test_normalization(url, id, rows, reference)
    cptac = id == "CPTAC_MaxQuant"
    path = "$url/plots/normalization"
    samples = cptac ? rows : rows[end:-1:2]
    body(method) = JSON.json((; samples, normalization = method, values = "peptide", calibration = !cptac))
    request("POST", path, 422; data = body("unknown"))
    request("POST", path, 422; data = "{}")
    request("GET", "$path/nonexistent", 409)
    previous = nothing
    for method in (cptac ? ["vsn", "robscale_lowcv", "log2", "robscale"] : ["robscale"])
        job = JSON.parse(request("POST", path, 202; data = body(method)))
        @test job.state == "queued"
        if method == "vsn"
            request("POST", path, 409; data = body("vsn"))
            request("DELETE", url, 409)
        end
        isnothing(previous) || request("GET", "$path/$previous", 409)
        state = wait_preview(path, job.name)
        @test state.state == "done"
        p = state.preview
        @test length(p.before) == length(p.after) == length(samples)
        @test length(p.trendAfter.y) == 80 && all(isfinite, p.trendAfter.y)
        @test length(p.views.features) == 500
        @test sort(p.views.rowOrder) == collect(1:500)
        @test length(p.views.columnTree.merge) == length(samples) - 1
        @test length(p.spread) == 3
        if cptac
            @test p.features == 8376
            @test p.check.used == 688
            if method == "vsn"
                @test p.check.eta ≈ 0.187798265325241
            elseif method == "log2"
                @test p.before == p.after
            end
        else
            @test p.check.null.splits == 6
            @test p.check.null.fdr == 0
            @test p.check.used == 732
        end
        if !isnothing(reference)
            compare_preview(p, JSON.parsefile(joinpath(reference, "$id-$method.json")))
        end
        previous = job.name
    end
    @test isempty(JSON.parse(request("GET", url)).jobs)
    @test JSON.parse(request("GET", "$url/annotation")) == rows
end
