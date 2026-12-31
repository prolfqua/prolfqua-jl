# prolfquapb benchmark server

Open [Julia on port 8772](http://127.0.0.1:8772/prolfqua) or [R on port 8771](http://127.0.0.1:8771/prolfqua). Both serve the same compiled TypeScript app. Each browser uses the API on its own port.

## Start the servers

Keep `prolfqua-jl`, `prolfquapb-web` and `prolfquapb` as siblings. The server requires Julia 1.12 or later. It reads the shared client from `prolfquapb-web/dist` and the benchmark inputs from `prolfquapb/web/examples`. On a fresh checkout, follow the [R app setup](https://github.com/prolfqua/prolfquapb#browser) to stage the inputs once. Staging replaces existing example data. Skip it when the 12 benchmarks are already present.

Both analysis backends read APB Parquet. If your APB result is in MuData (HDF5), run `apb2 reformat scored.h5mu result.parquet` before staging it. The Julia server requires no converter at runtime.

When upgrading an existing web environment, run `julia --project=web -e 'using Pkg; Pkg.resolve()'` from the repository root to include the new normalization dependency.

Build the client once with Node 22.12 or newer, or set `PROLFQUAPB_UI` to the absolute path of a packaged `dist` directory. From the parent directory, run

```sh
(cd prolfquapb-web && npm ci && npm run build)
make -C prolfqua-jl web
```

The Julia process listens on loopback and runs without R or Node. To run the R version alongside it in another terminal with a separate comparison store, use

```sh
cd prolfquapb/web
PORT=8771 Rscript --vanilla server.R "$(mktemp -d)"
```

## GitHub container builds

The [Docker workflow](../.github/workflows/docker.yml) runs `make test`, `make test-web-ci`, `make test-extensions` and `make jet`, then builds and checks the Linux ARM64 and AMD64 containers on native runners. Pull requests only run the checks. A push to `main`, a `v*` tag or a manual run publishes the tested images to GHCR. The combined image has the tag `sha-<full commit>`. A version tag also publishes that version.

For deployment, copy the combined digest from the workflow summary and pin the image as `ghcr.io/prolfqua/prolfquapb-jl@sha256:<digest>`. Verify the image's `org.opencontainers.image.revision` label against the commit. The workflow never connects to the deployment host.

The [Dockerfile](../Dockerfile) uses the same [versioned client archive](ui/) as R. To update it, run `npm pack --pack-destination ../prolfqua-jl/web/ui` in the client checkout, update the archive name in the Dockerfile and remove the previous archive. The image contains no benchmarks or workspaces.

The container serves `/prolfqua` on port 8000. To serve it at `/prolfqua/julia`, have the portal rewrite that prefix to `/prolfqua` and set `X-Forwarded-Prefix` to `/prolfqua/julia`. The page then loads its own assets and API through the Julia route.

Mount the staged examples read-only at `/opt/prolfquapb/web/examples`, with `index.json` at its root. Mount a separate writable Julia workspace directory at `/data/store` and a writable temporary directory at `/data/tmp`. The default process runs as UID and GID 10001. Keep the workspace store separate from R because each server manages expiration and job recovery.

## Try a benchmark

Open **Q Exactive**, select **Missingness by group**, and change the first run's group from B to A. The group counts and density plots update as you edit. Choose **Save annotation** to persist your changes. Reload the page to reopen the workspace. **Reset** restores the original rows in the editor. Save again to persist the reset.

The Julia server copies each benchmark into its own private directory under `prolfqua-jl/web/workspaces`. Keep workspace links private. Anyone who can reach the server with a link can edit or delete its copy. Inactive copies expire after 30 days.

The Overview uses the sample QC staged by the R app for benchmarks. For uploaded APB ZIPs Julia computes the sample QC. Julia reads the APB Parquet matrix with ApbCatalog.jl, aligns runs to the original annotation, and computes the missing counts and density curves for each new grouping. The sample editor accepts CSV, TSV and XLSX imports.

Open **CPTAC study 6** and choose **Normalization**. The VSN preview uses 8,376 peptides after filtering and attributes 18.8% of the pooled variance to the sample groups. Choose another normalization to compare results on the same subset. The preview uses the current sample selection, including unsaved edits. It leaves the saved annotation, APB and fitted analyses untouched.

Julia previews VSN (default), robust scaling, low-CV robust scaling, log₂ only, TIC, median scaling, PQN, RLR, RlrMA and LoessF in a background task. The web environment loads [ProlfquaNormalization.jl](https://github.com/prolfqua/ProlfquaNormalization.jl) for the six additional methods. Differential expression uses the selected method. These include density plots, mean–SD trends, variability, a heatmap, PCA and an optional within-group null-split check with limma. The two older Q Exactive FragPipe ion examples have unrecognized catalog rules. Their Overview is available, but normalization requires a recognized measurement mapping.

VSN fits the default affine, single-stratum model with seven rounds of trimming, using LBFGSB.jl. The optimizer can follow a different path from R's L-BFGS-B. In the diaPASEF Spectronaut benchmark the filtered peptide matrix matched R exactly, and the normalized values differed by up to 0.0154 log₂ units. For CPTAC the maximum difference was below 4 × 10⁻¹⁴.

Open **Differential expression**, choose `lm_impute` and use the control group to define contrasts. Run a second named fit with `limma` to compare coverage, direction and significance. Fits run in the background. Reopening a workspace restores the plots, table and downloads. Save the APB ZIP to move a completed analysis to the other server. Links identify a workspace on just one server.

The client reads `GET /prolfqua/api/capabilities` and `GET /prolfqua/api/methods` at startup. The default installation offers 20 models. Each workspace returns the supported `inputModes` and the IDs and default model for each input. Julia fits the models locally and writes its own provenance record. The `plot`, `prefix` and `control` options are specific to R.

To add a model, register it with `Prolfqua.register_facade` in the provider's `__init__` and load the provider in the server process. The server reads `needs` to choose aggregated or nested input and `facade_schema` to validate parameters. Set `standard_contrasts = false` for models that cannot provide the result columns used by this app.

## Comparing results

Run `make -C prolfqua-jl compare-analysis` with the R packages for the reference fits and exploreDE installed. The check fits Q Exactive and IonStar on private copies, joins the results by protein and contrast, checks every significance call and repeats the fit with the R-normalized peptide layer. It also opens an R ZIP in Julia, adds a Julia analysis, removes the first fit and asks R to restore the resulting ZIP and validate the H5AD.

With VSN, median polish and `lm_impute`, Q Exactive has 6,361 rows and 622 hits. IonStar has 19,169 rows and 1,435 hits. Both servers make the same significance calls. IonStar FDR values differed by up to 5.52 × 10⁻⁸, falling to about 3 × 10⁻¹² with identical normalized inputs.

The test also compares the twelve additional methods on the first 150 Q Exactive proteins. Mixed models can give different variance components, degrees of freedom and FDR values, especially for sparse proteins. The detection models can report an undefined test in one implementation and a p-value near one in the other when detection is constant. The [core tests](../Prolfqua/test/test_facades.jl) check model outputs on smaller R fixtures with separate tolerances for the optimizers.

## Verify

From the parent directory, run `make -C prolfqua-jl test-web` for the Julia HTTP tests and the small [R reference fixture](test/reference/fixtures/). `make test-web-ci` runs them on the two benchmarks that CI downloads from [Zenodo](https://doi.org/10.5281/zenodo.25838926), Q Exactive and CPTAC study 6. These tests use an ephemeral port and temporary workspaces. To regenerate the fixture, run `Rscript --vanilla test/reference/generate_r_fixtures.R` from this directory.

Run `make -C prolfqua-jl compare-web` to compare group missingness for all 12 benchmarks, four CPTAC previews and a Q Exactive null-split check against [R calculations](test/reference/benchmarks.R). This needs an up-to-date installation of the sibling R package (`make -C prolfquapb install`) and the R app dependencies including vsn.

The shared client owns the API and browser suites. From `prolfquapb-web`, run `npm run test:api -- --backend julia`. Install the browsers once with `npx playwright install chromium webkit`, then run `npm run test:e2e -- --project='*-julia'` to test Julia on desktop and mobile. Omit the project selector to run against both servers. Each test server has its own temporary store.

The comparison checks exact counts and plotted x coordinates. For density heights it allows a relative difference of `1e-4` or an absolute difference of `1e-13` because R rounds the FFT result to five significant figures and Julia convolves the bins directly. For ten benchmarks the R check also verifies that the primary matrix matches the catalog's intensity field. For the two Q Exactive FragPipe ion datasets, the installed catalog cannot resolve the older rule. The test checks the primary matrix against the staged QC and runs the R grouping calculation on that matrix.
