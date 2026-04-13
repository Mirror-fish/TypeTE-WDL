###############################################################################
# TypeTE-WDL Docker Image
#
# Multi-stage build:
#   Stage 1 (builder) - compile CAP3 and Minia from source
#   Stage 2 (final)   - runtime with all tools installed via conda
#
# Build:
#   docker build -t typete-wdl:latest .
#
# Run (interactive):
#   docker run --rm -it -v /data:/data typete-wdl:latest bash
#
# Run with Cromwell:
#   docker run --rm -v /data:/data typete-wdl:latest \
#     java -jar /opt/cromwell/cromwell.jar run /opt/typete/wdl/TypeTE_NRef.wdl \
#     -i /data/my_inputs.json
###############################################################################

# ── Stage 1: Build CAP3 and Minia ──────────────────────────────────────────

FROM ubuntu:22.04 AS builder

RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential cmake wget ca-certificates git zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*

# ── CAP3 ──
# CAP3 is distributed as a precompiled binary
WORKDIR /tmp/cap3
RUN wget -q https://seq.cs.iastate.edu/CAP3/cap3.linux.x86_64.tar \
    && tar xf cap3.linux.x86_64.tar \
    && cp CAP3/cap3 /usr/local/bin/cap3 \
    && chmod +x /usr/local/bin/cap3

# ── Minia ──
WORKDIR /tmp/minia
RUN git clone --depth 1 --recurse-submodules https://github.com/GATB/minia.git . \
    && mkdir build && cd build \
    && cmake .. -DCMAKE_INSTALL_PREFIX=/usr/local \
    && make -j"$(nproc)" \
    && make install

# ── Stage 2: Runtime ───────────────────────────────────────────────────────

FROM continuumio/miniconda3:24.1.2-0

LABEL maintainer="TypeTE Developer" \
      description="TypeTE-WDL: TE genotyping pipeline with CRAM support" \
      version="1.0"

# System packages needed at runtime
RUN apt-get update && apt-get install -y --no-install-recommends \
        procps \
        default-jre-headless \
    && rm -rf /var/lib/apt/lists/*

# ── Conda environment ──
# Install all bioinformatics tools in base environment to keep image simple
RUN conda install -y -n base \
        -c bioconda -c conda-forge \
        python=3.9 \
        samtools=1.17 \
        bedtools=2.31.0 \
        bwa=0.7.17 \
        blast=2.14.0 \
        spades=3.15.5 \
        htslib=1.17 \
        pysam=0.21 \
        parallel \
    && conda clean -afy

# ── Cromwell ──
ENV CROMWELL_VERSION=85
RUN mkdir -p /opt/cromwell \
    && wget -q -O /opt/cromwell/cromwell.jar \
       "https://github.com/broadinstitute/cromwell/releases/download/${CROMWELL_VERSION}/cromwell-${CROMWELL_VERSION}.jar"

# ── CAP3 & Minia from builder ──
COPY --from=builder /usr/local/bin/cap3 /usr/local/bin/cap3
COPY --from=builder /usr/local/bin/minia /usr/local/bin/minia

# ── Pipeline code ──
COPY scripts/ /opt/typete/scripts/
COPY wdl/     /opt/typete/wdl/
RUN chmod +x /opt/typete/scripts/*.sh

# ── Environment variables ──
# These provide defaults so WDL inputs.json can reference them simply
ENV TYPETE_HOME=/opt/typete \
    SPADES_DIR=/opt/conda/bin \
    MINIA_DIR=/usr/local/bin \
    CAP3_DIR=/usr/local/bin \
    BLAST_DIR=/opt/conda/bin \
    PATH="/opt/typete/scripts:/opt/conda/bin:/usr/local/bin:${PATH}"

# ── Health check: verify critical tools ──
RUN samtools --version | head -1 \
    && bedtools --version \
    && bwa 2>&1 | head -1 || true \
    && blastn -version | head -1 \
    && spades.py --version \
    && python3 -c "import pysam; print('pysam', pysam.__version__)" \
    && java -jar /opt/cromwell/cromwell.jar --version \
    && echo "--- All tools verified ---"

WORKDIR /data
