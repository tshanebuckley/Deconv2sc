# compass-r: the R steps of `compass study`, from the locked pixi `r` environment.
#   built by .github/workflows/containers.yml on a version tag -> ghcr.io/<owner>/compass-r:<tag>
# The pipeline code is not baked in: the compass CLI binds it at run time.
FROM ghcr.io/prefix-dev/pixi:0.40.0 AS build
WORKDIR /app
COPY pixi.toml pixi.lock pyproject.toml ./
COPY container/install_github.R container/r_github.tsv container/
RUN pixi install --locked -e r && pixi run -e r install-github \
 && pixi shell-hook -e r -s bash > /shell-hook.sh

FROM ubuntu:24.04
COPY --from=build /app/.pixi/envs/r /app/.pixi/envs/r
COPY --from=build /shell-hook.sh /shell-hook.sh
# apptainer exec does not run an entrypoint, so the environment goes on PATH directly
ENV PATH=/app/.pixi/envs/r/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin \
    CONDA_PREFIX=/app/.pixi/envs/r
LABEL org.opencontainers.image.title="compass-r" \
      org.opencontainers.image.source="https://github.com/tshanebuckley/Deconv2sc"
CMD ["R"]
