FROM continuumio/miniconda3:23.5.2-0

ENV DEBIAN_FRONTEND=noninteractive

# 1. Install System Dependencies
RUN apt-get update && apt-get install -y \
    bwa samtools fastqc procps wget git \
    build-essential r-base r-base-dev \
    libcurl4-openssl-dev libxml2-dev libssl-dev \
    && rm -rf /var/lib/apt/lists/*

# 2. Install FastP
RUN wget http://opengene.org/fastp/fastp.0.23.4 -O /usr/local/bin/fastp && \
    chmod +x /usr/local/bin/fastp

# 3. Configure Conda
RUN conda update -n base -c defaults conda -y && \
    conda install -n base -c conda-forge conda-libmamba-solver -y && \
    conda config --set solver libmamba && \
    conda config --add channels defaults && \
    conda config --add channels bioconda && \
    conda config --add channels conda-forge && \
    conda config --set channel_priority flexible

# 4. Install WisecondorX + Python deps with pinned scikit-learn
RUN conda install -y \
    "wisecondorx" \
    "scikit-learn=1.2" \
    openpyxl \
    xlsxwriter \
    jinja2 \
    pillow \
    scikit-misc \
    pysam \
    matplotlib \
    pandas \
    scipy && \
    conda clean -afy && \

    # 4b. Fix WisecondorX CBS.R seed bug
RUN CBS_SCRIPT=$(find /opt/conda -name CBS.R | head -n 1) && \
    sed -i 's/set.seed(seed)/set.seed(as.integer(seed))/g' "$CBS_SCRIPT"


# 5. Install R Dependencies & NIPTeR
# Install NIPTeR from CRAN-style source to avoid GitHub network dependency
RUN Rscript -e "install.packages(c('BiocManager','remotes','sets','optparse'), repos='https://cloud.r-project.org')" && \
    Rscript -e "BiocManager::install(c('BiocGenerics','S4Vectors','IRanges','GenomeInfoDb','XVector','Biostrings','Rsamtools'), ask=FALSE, update=FALSE)" && \
    wget https://github.com/molgenis/NIPTeR/archive/refs/heads/master.tar.gz -O /tmp/NIPTeR.tar.gz && \
    Rscript -e "install.packages('/tmp/NIPTeR.tar.gz', repos=NULL, type='source')" && \
    rm /tmp/NIPTeR.tar.gz
WORKDIR /data

CMD ["/bin/bash"]