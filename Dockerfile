FROM condaforge/miniforge3:26.9.4-2

ENV DEBIAN_FRONTEND=noninteractive

# 1. Install System Dependencies (Using --fix-missing to handle mirror sync 404 issues)
RUN apt-get update --fix-missing && apt-get install -y \
    bwa samtools fastqc procps wget git \
    build-essential \
    libcurl4-openssl-dev libxml2-dev libssl-dev \
    && rm -rf /var/lib/apt/lists/*

# 2. Install FastP
RUN wget http://opengene.org/fastp/fastp.0.23.4 -O /usr/local/bin/fastp && \
    chmod +x /usr/local/bin/fastp

# 3. Configure Conda channels and solver
RUN conda config --set remote_read_timeout_secs 300 && \
    conda config --set remote_connect_timeout_secs 60 && \
    conda update -n base -c defaults conda -y && \
    conda install -n base -c conda-forge conda-libmamba-solver -y && \
    conda config --set solver libmamba && \
    conda config --add channels defaults && \
    conda config --add channels bioconda && \
    conda config --add channels conda-forge && \
    conda config --set channel_priority flexible

# 4. Install WisecondorX + Python deps with Python 3.12
RUN conda install -y \
     python=3.12 \
     "wisecondorx" \
     "scikit-learn>=1.3" \
     openpyxl \
     xlsxwriter \
     jinja2 \
     pillow \
     scikit-misc \
     pysam \
     matplotlib \
     pandas \
     "scipy>=1.17" \
     r-optparse \
     r-sets \
     bioconductor-rsamtools \
     bioconductor-s4vectors && \
     conda clean -afy

# 4b. Fix WisecondorX CBS.R seed bug
RUN CBS_SCRIPT=$(find /opt/conda -name CBS.R | head -n 1) && \
    if [ -n "$CBS_SCRIPT" ]; then sed -i 's/set.seed(seed)/set.seed(as.integer(seed))/g' "$CBS_SCRIPT"; fi

# 1. System prerequisites required for R package compilation & download
RUN apt-get update && apt-get install -y --no-install-recommends \
    wget \
    build-essential \
    libcurl4-openssl-dev \
    libxml2-dev \
    libssl-dev \
    zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*

# 2. Install NIPTeR (pure R) from the pinned commit. Its dependencies (Rsamtools, S4Vectors, sets)
#    come from conda above, so nothing is compiled against the system headers.
RUN wget -q https://github.com/molgenis/NIPTeR/archive/2e866d5b180de8468cda9d0a8d6bf5af19edc4af.tar.gz -O /tmp/NIPTeR.tar.gz && \
    R CMD INSTALL --no-deps /tmp/NIPTeR.tar.gz && \
    rm /tmp/NIPTeR.tar.gz && \
    Rscript -e 'stopifnot(requireNamespace("NIPTeR", quietly = TRUE), requireNamespace("optparse", quietly = TRUE))'

# 5. Build-time check: fail the build if the stack does not match the README
RUN python -c "import sys, scipy, pysam, skmisc; print('python', sys.version.split()[0], 'scipy', scipy.__version__)" && \
    python -c "import sys, scipy; assert sys.version_info[:2] == (3, 12), sys.version; assert tuple(map(int, scipy.__version__.split('.')[:2])) >= (1, 17), scipy.__version__" && \
    WisecondorX --help > /dev/null && \
    Rscript -e 'library(NIPTeR); cat("NIPTeR", as.character(packageVersion("NIPTeR")), "\n")'

WORKDIR /data

CMD ["/bin/bash"]