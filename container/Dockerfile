# ===========================================================================
#  compass container -- every R dependency of the pipeline
#
#    compass build-container --sif compass.sif        (Docker + Singularity on one machine)
#    compass build-container --tag ghcr.io/<you>/compass:0.1.0 --push
#        then on the cluster:  singularity pull compass.sif docker://ghcr.io/<you>/compass:0.1.0
#
#  The pipeline's own code is NOT baked in: the compass CLI binds its pipeline
#  directory and the Deconv2sc sources, so editing R code never needs a
#  rebuild. Rebuild only when dependencies change.
#
#  rocker/r-ver pins R and points CRAN at a dated Posit Package Manager
#  snapshot (Ubuntu binaries), so a rebuild gets the same CRAN versions.
# ===========================================================================
ARG R_VERSION=4.5.1
FROM rocker/r-ver:${R_VERSION}

ARG DEBIAN_FRONTEND=noninteractive
# procps: Nextflow uses `ps` to collect task metrics inside the container
RUN apt-get update && apt-get install -y --no-install-recommends \
        libcurl4-openssl-dev libssl-dev libxml2-dev libhdf5-dev libglpk-dev \
        libgsl-dev libpng-dev libjpeg-dev libtiff5-dev libfontconfig1-dev \
        libfreetype6-dev libharfbuzz-dev libfribidi-dev zlib1g-dev libbz2-dev \
        liblzma-dev libzstd-dev git procps ca-certificates \
    && rm -rf /var/lib/apt/lists/*

# GitHub refs for the Carmona-lab packages (pin to a tag or commit for a
# reproducible build; "master" tracks the latest)
ARG STACAS_REF=master
ARG SCGATE_REF=master
ARG PROJECTILS_REF=master

# scGate models are fetched at build time into /opt/scgate_db, which the
# pipeline uses when gate.scgate_db is not set (compute nodes often have no
# internet).
COPY install_packages.R /tmp/install_packages.R
RUN Rscript /tmp/install_packages.R --scgate-db /opt/scgate_db \
        --stacas-ref ${STACAS_REF} --scgate-ref ${SCGATE_REF} --projectils-ref ${PROJECTILS_REF}

LABEL org.opencontainers.image.title="compass" \
      org.opencontainers.image.description="R dependencies for the compass deconvolution pipeline"
CMD ["R"]
