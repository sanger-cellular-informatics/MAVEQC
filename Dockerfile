# Use the Rocker image with R and Ubuntu Jammy
FROM rocker/r-ver:4.3.2 AS development

ARG STAFF=1000
ARG DEVELOPER=1000

# Image metadata
LABEL org.label-schema.license="MIT" \
      org.label-schema.vcs-url="https://gitlab.internal.sanger.ac.uk/sci/MAVEQC" \
      org.label-schema.vendor="MAVEQC-R Project" \
      maintainer="Cellular Informatics Scrum Team <cell-informatics@sanger.ac.uk>"

# Set working directory
WORKDIR /usr/src/MAVEQC-R

# Copy DESCRIPTION file with dependencies
COPY DESCRIPTION DESCRIPTION

# Create developer user, add it to staff group and provide permissions to working directory
# Install required dependencies
# libcurl4-openssl-dev, libicu-dev, libpng-dev and perl are system requirements
# of R dependencies (curl, stringi, png, GetoptLong); without them the CI build
# and tests failed.
RUN groupadd -g ${STAFF} customstaff && \
    useradd -u ${DEVELOPER} -g customstaff -m -s /bin/bash developer \
    && apt-get update && apt-get install -y --no-install-recommends pandoc libssl-dev zlib1g-dev \
       libcurl4-openssl-dev libicu-dev libpng-dev perl \
    && rm -rf /var/lib/apt/lists/*

# R dependencies are installed with pak, in separate layers so a failure
# names the exact step and successful layers are cached for the next build.
# Packages come from the base image's pinned CRAN snapshot; pak picks the
# Bioconductor release that matches the image's R version.
RUN Rscript -e "install.packages('pak')"
# Pinned versions are installed before the package's other dependencies.
# DESCRIPTION caps data.table at 1.14.10, which is older than the snapshot's
# current release, so pak can only resolve the remaining dependencies once
# that version is installed. data.table 1.14.10 is only in the CRAN archive,
# which pak cannot reach through the snapshot mirror, so this step uses live CRAN.
RUN Rscript -e "options(repos = c(CRAN = 'https://cran.r-project.org')); pak::pkg_install('data.table@1.14.10')"
# Matrix is pinned separately; data.table does not depend on it.
RUN Rscript -e "pak::pkg_install('Matrix@1.6-5')"
# pak repeatedly receives the reshape2 source tarball instead of the binary
# from the snapshot mirror ("is not a valid binary, it is missing
# reshape2/Meta/package.rds"). Base R's installer gets the correct binary, and
# pak then keeps the installed copy instead of downloading it again.
RUN Rscript -e "install.packages('reshape2')"
# The snapshot mirror occasionally serves a broken binary ("is not a valid
# binary, it is missing Meta/package.rds"), so each step below that downloads
# many packages clears pak's cache and retries once if it fails.
RUN Rscript -e "pak::local_install_deps(upgrade = FALSE)" \
    || (Rscript -e "pak::cache_clean()" && Rscript -e "pak::local_install_deps(upgrade = FALSE)")
RUN Rscript -e "pak::pkg_install(c('DESeq2', 'DEGreport', 'apeglm'), upgrade = FALSE)" \
    || (Rscript -e "pak::cache_clean()" && Rscript -e "pak::pkg_install(c('DESeq2', 'DEGreport', 'apeglm'), upgrade = FALSE)")
# devtools is not used for installation; the CI tests job runs devtools::test().
RUN Rscript -e "pak::pkg_install(c('ggbeeswarm', 'devtools'), upgrade = FALSE)" \
    || (Rscript -e "pak::cache_clean()" && Rscript -e "pak::pkg_install(c('ggbeeswarm', 'devtools'), upgrade = FALSE)")

# Initialise user
USER developer

# Default command
CMD ["/bin/bash"]
