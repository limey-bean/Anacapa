# Anacapa Toolkit 2 image: cutadapt, bowtie2, DADA2, MUSCLE 3.8 and the pipeline scripts.
#
#   docker build --platform linux/amd64 -t anacapa-nf:2.0.0 -f containers/Dockerfile .
#   apptainer build anacapa-nf.sif docker-daemon://anacapa-nf:2.0.0
#
# Build from the anacapa-nf folder. --platform linux/amd64 is needed on Apple
# Silicon Macs because not every bioconda package is built for arm64.
FROM mambaorg/micromamba:1.5.10

COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && \
    micromamba clean --all --yes

COPY --chown=$MAMBA_USER:$MAMBA_USER bin/ /opt/anacapa/bin/
ENV PATH="/opt/conda/bin:/opt/anacapa/bin:${PATH}"

LABEL org.opencontainers.image.title="anacapa-nf" \
      org.opencontainers.image.source="https://github.com/limey-bean/Anacapa" \
      org.opencontainers.image.licenses="See license.txt in the Anacapa repository"
