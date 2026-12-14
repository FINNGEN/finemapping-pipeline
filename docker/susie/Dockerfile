FROM r-base:4.5.0

ENV LANG=C.UTF-8 LC_ALL=C.UTF-8

# Install additional components
RUN apt-get update --fix-missing && \
    apt-get install -y python3-dev python3-pip python3 libxml2-dev libopenblas-dev libssl-dev libcurl4-openssl-dev && \
    apt-get clean && \
    rm -rf /var/lib/apt/lists/*

# SUSIE
# 0.12.46
ENV SUSIE_VERSION 6664eb260bc53ac1defcbbbbc67298e7a2937e62
ENV RBCOR_VERSION d2be97234f633def9dcfe304fc5430e3a8caf160
RUN Rscript -e 'pkgs <- c("remotes", "argparse", "dplyr", "stringr", "data.table", "here", "R.utils"); install.packages(pkgs, noCache = TRUE, repos="https://cloud.r-project.org"); stopifnot(all(sapply(pkgs, requireNamespace)))' && \
    mkdir -p ~/.R && echo "CXX11STD = -std=gnu++17" > ~/.R/Makevars && \
    Rscript -e "Sys.setenv(TAR = \"/bin/tar\"); options(repos = \"https://cloud.r-project.org\"); remotes::install_github(\"stephenslab/susieR@${SUSIE_VERSION}\"); remotes::install_github(\"mkanai/rbcor@${RBCOR_VERSION}\"); stopifnot(requireNamespace(\"susieR\"), requireNamespace(\"rbcor\"))"

# Add scripts
COPY ./R/run_susieR.R /usr/local/bin/
RUN chmod +x /usr/local/bin/run_susieR.R

VOLUME [ "/root/.config/gcloud" ]
CMD [ "/bin/bash" ]
