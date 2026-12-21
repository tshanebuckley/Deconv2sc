# compass-gen: scSemiProfiler and Bulk2Space (OmicVerse) on CUDA, from the locked pixi `gen` environment.
#   built by .github/workflows/containers.yml -> ghcr.io/<owner>/compass-gen:<tag>; run with apptainer --nv.
FROM ghcr.io/prefix-dev/pixi:0.40.0 AS build
ARG SCSEMIPROFILER_COMMIT=07cf142a820f6708da3e98e2bdc136ac04e07abb
WORKDIR /app
COPY pixi.toml pixi.lock pyproject.toml ./
# CONDA_OVERRIDE_CUDA lets the solver pick CUDA builds on the GPU-less build runner
RUN CONDA_OVERRIDE_CUDA=12.0 pixi install --locked -e gen
RUN apt-get update && apt-get install -y --no-install-recommends git ca-certificates \
 && git clone https://github.com/mcgilldinglab/scSemiProfiler /opt/scSemiProfiler \
 && git -C /opt/scSemiProfiler checkout ${SCSEMIPROFILER_COMMIT} && rm -rf /opt/scSemiProfiler/.git

FROM ubuntu:24.04
COPY --from=build /app/.pixi/envs/gen /app/.pixi/envs/gen
COPY --from=build /opt/scSemiProfiler /opt/scSemiProfiler
ENV PATH=/app/.pixi/envs/gen/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin \
    CONDA_PREFIX=/app/.pixi/envs/gen
LABEL org.opencontainers.image.title="compass-gen" \
      org.opencontainers.image.source="https://github.com/tshanebuckley/Deconv2sc" \
      org.opencontainers.image.licenses="scSemiProfiler: non-commercial licence (see /opt/scSemiProfiler)"
CMD ["python"]
