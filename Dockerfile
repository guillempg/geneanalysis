# -----------------------------
# Stage 1: Builder
# -----------------------------

FROM python:3.12-slim AS builder
WORKDIR /app

# Build dependencies for Python packages AND the R/Bioconductor stack.
#   - coinor-* / libglpk-dev : ILP solvers for CARNIVAL / ROI
#   - libhdf5-dev            : HDF5 backend used by MOFA2 (via h5py / rhdf5)
RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential gfortran r-base-dev git \
    libcurl4-openssl-dev libxml2-dev libssl-dev libgit2-dev pkg-config \
    libfontconfig1-dev libharfbuzz-dev libfribidi-dev libfreetype6-dev \
    libpng-dev libtiff5-dev libjpeg-dev \
    libglpk-dev coinor-libcbc-dev coinor-cbc \
    libuv1-dev \
    && rm -rf /var/lib/apt/lists/*

# Copy only requirements for caching
COPY requirements.txt .

# Build wheels for the Python (Streamlit app) dependencies
RUN pip wheel --wheel-dir=/wheels --no-cache-dir -r requirements.txt

# Python backend required by MOFA2 (training runs through mofapy2).
RUN pip install --no-cache-dir mofapy2

# ---------------------------------------------------------------------------
# R packages for the full COSMOS-R workflow, installed into a known library.
#   CRAN : solvers, plotting, ILP helpers
#   Bioc : footprint + network-integration stack
#   GitHub: cosmosR (Saez-Rodriguez lab)
# LIANA (ligand-receptor) is intentionally NOT installed yet — it is heavy and
# only needed for the optional ligand-receptor footprint; add later if wanted.
# ---------------------------------------------------------------------------
RUN mkdir -p /opt/R-libs && \
    Rscript -e '\
  lib <- "/opt/R-libs"; \
  .libPaths(c(lib, .libPaths())); \
  options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = 4); \
  install.packages(c("BiocManager","remotes","lpSolve","circlize", \
                     "visNetwork","ggraph","ggnewscale","ompr","ompr.roi", \
                     "ROI","ROI.plugin.glpk"), lib = lib); \
'

RUN Rscript -e '\
  lib <- "/opt/R-libs"; \
  .libPaths(c(lib, .libPaths())); \
  library(BiocManager, lib.loc = lib); \
  BiocManager::install(c("dorothea","progeny","decoupleR","OmnipathR", \
                         "MOFA2","ComplexHeatmap","CARNIVAL"), \
                       lib = lib, update = FALSE, ask = FALSE); \
'

RUN Rscript -e '\
  lib <- "/opt/R-libs"; \
  .libPaths(c(lib, .libPaths())); \
  library(remotes, lib.loc = lib); \
  remotes::install_github("saezlab/cosmosR", lib = lib, upgrade = "never", force = FALSE); \
'

# Fail the build if any required package did not install (install.packages only
# warns on failure, so verify explicitly here).
RUN Rscript -e '\
  .libPaths(c("/opt/R-libs", .libPaths())); \
  need <- c("cosmosR","CARNIVAL","MOFA2","OmnipathR","decoupleR","dorothea", \
            "progeny","ComplexHeatmap","circlize","ggraph","visNetwork", \
            "igraph","ggplot2","ompr","lpSolve"); \
  miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]; \
  if (length(miss)) { cat("MISSING R PACKAGES:", paste(miss, collapse=", "), "\n"); quit(status = 1) }; \
  cat("All required R packages present.\n"); \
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
    libglpk40 coinor-cbc libuv1 \
    && rm -rf /var/lib/apt/lists/*

# Create /data for mounting external files
RUN mkdir -p /data

# Python: Streamlit app deps + the MOFA2 backend
COPY --from=builder /wheels /wheels
RUN pip install --no-cache-dir /wheels/*
RUN pip install --no-cache-dir mofapy2

# Prebuilt R packages (cosmosR + full workflow stack)
COPY --from=builder /opt/R-libs /opt/R-libs
ENV R_LIBS_SITE=/opt/R-libs

# Point reticulate at the system Python that has the mofapy2 backend, so
# MOFA2::run_mofa() trains without trying to build its own environment.
ENV RETICULATE_PYTHON=/usr/local/bin/python

# Copy only the application code
COPY . .

# Expose Streamlit port
EXPOSE 8501
ENV STREAMLIT_SERVER_ADDRESS=0.0.0.0

# Run Streamlit
CMD ["streamlit", "run", "scripts/app_integrada.py"]
