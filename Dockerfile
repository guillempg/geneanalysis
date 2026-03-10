# -----------------------------
# Stage 1: Builder
# -----------------------------

FROM python:3.12-slim AS builder
WORKDIR /app

# Install build dependencies only for building Python packages
RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential gfortran r-base-dev git \
    libcurl4-openssl-dev libxml2-dev libssl-dev libgit2-dev pkg-config \
    && rm -rf /var/lib/apt/lists/*

# Copy only requirements for caching
COPY requirements.txt .

# Build wheels for all dependencies
RUN pip wheel --wheel-dir=/wheels --no-cache-dir -r requirements.txt

# Install BiocManager/remotes and build cosmosR + dependencies into a known library path
RUN mkdir -p /opt/R-libs && \
    Rscript -e '\
  lib <- "/opt/R-libs"; \
  options(repos = c(CRAN = "https://cloud.r-project.org")); \
  install.packages(c("BiocManager","remotes"), lib = lib, dependencies = TRUE); \
  library(BiocManager, lib.loc = lib); \
  .libPaths(c(lib, .libPaths())); \
  BiocManager::install(c("dorothea","progeny"), lib = lib, update = FALSE, ask = FALSE); \
  library(remotes, lib.loc = lib); \
  remotes::install_github("saezlab/cosmosR", lib = lib, upgrade = "never", force = FALSE); \
'

# -----------------------------
# Stage 2: Runtime
# -----------------------------

FROM python:3.12-slim
WORKDIR /app

RUN apt-get update && apt-get install -y --no-install-recommends \
    r-base \
    libcurl4-openssl-dev libxml2-dev libssl-dev libgit2-dev \
    libfontconfig1-dev libharfbuzz-dev libfribidi-dev libfreetype6-dev \
    libpng-dev libtiff5-dev libjpeg-dev pkg-config \
    && rm -rf /var/lib/apt/lists/*

# Create /data for mounting external files
RUN mkdir -p /data

# Copy wheels from builder and install
COPY --from=builder /wheels /wheels
RUN pip install --no-cache-dir /wheels/*

# Copy prebuilt R packages (cosmosR and all dependencies) from builder
COPY --from=builder /opt/R-libs /opt/R-libs
ENV R_LIBS_SITE=/opt/R-libs

# Copy only the application code
COPY . .

# Expose Streamlit port
EXPOSE 8501
ENV STREAMLIT_SERVER_ADDRESS=0.0.0.0

# Run Streamlit
CMD ["streamlit", "run", "scripts/app_integrada.py"]
