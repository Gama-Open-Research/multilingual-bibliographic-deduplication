FROM rocker/r-ver:4.4.1

RUN apt-get update && apt-get install -y --no-install-recommends \
    libcurl4-openssl-dev \
    libssl-dev \
    libxml2-dev \
    libicu-dev \
    libglpk-dev \
    libgmp-dev \
    pandoc \
    git \
    && rm -rf /var/lib/apt/lists/*

RUN Rscript -e 'options(repos = c(CRAN = "https://cloud.r-project.org")); \
    install.packages(c("remotes", "jsonlite", "stringdist", "bibliometrix", "synthesisr", "igraph", "Matrix")); \
    remotes::install_github("camaradesuk/ASySD", dependencies = c("Depends", "Imports"), upgrade = "never"); \
    remotes::install_github("BRAN-Org/bibliolatam", ref = "development", upgrade = "never")'

WORKDIR /workspace
CMD ["bash", "run_all.sh"]
