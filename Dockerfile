# Two-stage build: pixi installs the conda-forge environment (Python, GDAL,
# PROJ, Fiona, psycopg2 and the dea-coastlines package) in the build stage, and
# only the finished environment is copied into the final image. GDAL comes from
# conda-forge, so its version no longer depends on the Ubuntu release.

# ---------------------------------------------------------------------------
# Build stage
# ---------------------------------------------------------------------------
FROM ubuntu:24.04 AS build

ENV DEBIAN_FRONTEND=noninteractive

# curl downloads pixi; git is needed for setuptools_scm to version the package
RUN apt-get update && \
    apt-get install -y --no-install-recommends ca-certificates curl git && \
    rm -rf /var/lib/apt/lists/*

# Matches the pixi version that produced pixi.lock. pixi stays out of the
# final image, so its bundled Rust crates aren't scanned there.
ARG PIXI_VERSION=0.85.0
RUN curl -fsSL -o /usr/local/bin/pixi \
      https://github.com/prefix-dev/pixi/releases/download/v${PIXI_VERSION}/pixi-x86_64-unknown-linux-musl && \
    chmod +x /usr/local/bin/pixi

WORKDIR /app
COPY . /app

# Install exactly from pixi.lock. The default environment includes the dev
# tools needed by the integration tests.
RUN pixi install --locked -e default

# ---------------------------------------------------------------------------
# Final image
# ---------------------------------------------------------------------------
FROM ubuntu:24.04

ENV DEBIAN_FRONTEND=noninteractive \
    LC_ALL=C.UTF-8 \
    LANG=C.UTF-8

# Apply Ubuntu security updates and remove the compromised emSign ECC Root
# CA - G3 certificate from the system trust store.
RUN apt-get update && \
    apt-get upgrade -y && \
    apt-get install -y --no-install-recommends ca-certificates && \
    if grep -q '^mozilla/emSign_ECC_Root_CA_-_G3.crt$' /etc/ca-certificates.conf; then \
      sed -i \
        's|^mozilla/emSign_ECC_Root_CA_-_G3.crt$|!mozilla/emSign_ECC_Root_CA_-_G3.crt|' \
        /etc/ca-certificates.conf; \
    fi && \
    update-ca-certificates --fresh && \
    ! grep -Ril "emSign ECC Root CA - G3" \
      /etc/ssl/certs \
      /usr/local/share/ca-certificates \
      2>/dev/null && \
    rm -rf /var/lib/apt/lists/*

# Same path as the build stage, as the editable install and conda packages
# reference absolute paths.
COPY --from=build /app /app
WORKDIR /app

# Equivalent of activating the environment, set as ENV so it also applies
# when the entrypoint is bypassed (e.g. a Kubernetes `command` override).
ENV CONDA_PREFIX=/app/.pixi/envs/default
ENV PATH="${CONDA_PREFIX}/bin:${PATH}" \
    GDAL_DATA="${CONDA_PREFIX}/share/gdal" \
    GDAL_DRIVER_PATH="${CONDA_PREFIX}/lib/gdalplugins" \
    PROJ_DATA="${CONDA_PREFIX}/share/proj" \
    CPL_ZIP_ENCODING=UTF-8

# Verify installation, including ogrmerge.py used by deacoastlines-continental.
RUN deacoastlines-raster --help && \
    deacoastlines-vector --help && \
    deacoastlines-continental --help && \
    ogrmerge.py --help
