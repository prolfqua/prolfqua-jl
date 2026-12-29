# syntax=docker/dockerfile:1
FROM scratch AS ui
ADD web/ui/prolfquapb-web-0.1.5.tgz /ui/

FROM julia:1.13.5-bookworm@sha256:e374daa20881d2921e5b8468d32263ae2f0fb9cbede57efee813d5062bd37a6e
WORKDIR /opt/prolfqua-jl
ENV JULIA_DEPOT_PATH=/opt/depot: JULIA_CPU_TARGET=generic JULIA_NUM_PRECOMPILE_TASKS=2 OPENBLAS_NUM_THREADS=1
COPY Prolfqua/ Prolfqua/
COPY prolfquapb/ prolfquapb/
COPY web/Project.toml web/
RUN julia --project=web -e 'using Pkg; Pkg.instantiate(; allow_autoprecomp=false); Pkg.precompile(; strict=true)'
# Pkg can install a git checkout in a directory readable only by the build user.
RUN chmod -R a+rX /opt/depot/packages/ApbCatalog /opt/depot/packages/ProlfquaNormalization

ENV PROLFQUAPB_UI=/opt/ui PROLFQUAPB_HOST=0.0.0.0 PORT=8000 HOME=/data/tmp TMPDIR=/data/tmp \
    JULIA_DEPOT_PATH=/data/tmp/depot:/opt/depot:
COPY --from=ui /ui/package/dist/ /opt/ui/
COPY web/*.jl web/
USER 10001:10001
EXPOSE 8000
HEALTHCHECK --start-period=180s --start-interval=5s --timeout=10s --interval=30s \
    CMD bash -c 'exec 3<>/dev/tcp/127.0.0.1/8000 && \
      printf "GET /prolfqua/api/capabilities HTTP/1.1\r\nHost: localhost\r\nConnection: close\r\n\r\n" >&3 && \
      read -r reply <&3 && [[ $reply == "HTTP/1.1 200 "* ]]'
CMD ["julia", "--threads=3", "--project=web", "web/server.jl", "/data/store"]
