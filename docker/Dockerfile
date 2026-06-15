FROM rocker/r-ver:4.3.2

RUN apt-get update && apt-get install -y \
    python3.10 python3-pip \
    libcurl4-openssl-dev libssl-dev libxml2-dev \
    libharfbuzz-dev libfribidi-dev libfreetype6-dev \
    libpng-dev libtiff5-dev libjpeg-dev \
    && rm -rf /var/lib/apt/lists/*

RUN pip3 install --no-cache-dir \
    numpy pandas scipy matplotlib seaborn \
    scanpy anndata liana statsmodels \
    scikit-learn xgboost jupyter

RUN R -e "install.packages(c('BiocManager', 'tidyverse', 'pheatmap', 'ggpubr'), repos='https://cloud.r-project.org')" && \
    R -e "BiocManager::install(c('DESeq2', 'WGCNA', 'clusterProfiler', 'org.Rn.eg.db', 'org.Mm.eg.db', 'GSVA', 'GSEABase', 'impute', 'preprocessCore', 'limma', 'sva'), ask=FALSE)"

WORKDIR /workspace
