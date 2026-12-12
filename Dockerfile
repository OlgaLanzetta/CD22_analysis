FROM rocker/r-ver:4.5.1

RUN apt-get update && apt-get install -y --no-install-recommends \
    libhdf5-dev \
    libcurl4-openssl-dev \
    libssl-dev \
    libxml2-dev \
    libfontconfig1-dev \
    libharfbuzz-dev \
    libfribidi-dev \
    libfreetype6-dev \
    libpng-dev \
    libtiff5-dev \
    libjpeg-dev \
    libglpk-dev \
    libgsl-dev \
    libbz2-dev \
    liblzma-dev \
    zlib1g-dev \
    cmake \
    git \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /project

COPY renv.lock renv.lock
RUN Rscript -e "options(repos = c(CRAN = 'https://packagemanager.posit.co/cran/2026-07-01', BioCsoft = 'https://bioconductor.posit.co/packages/3.22/bioc', BioCann = 'https://bioconductor.posit.co/packages/3.22/data/annotation', BioCexp = 'https://bioconductor.posit.co/packages/3.22/data/experiment')); install.packages('renv'); renv::restore(prompt = FALSE)"

COPY . /project
