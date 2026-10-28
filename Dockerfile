FROM mambaorg/micromamba:2.3.2-ubuntu22.04

LABEL maintainer="Johan Abad <jaabad@espol.edu.ec>"
LABEL description="Containerized environment for HPV-PipeSeq pipeline"
LABEL version="1.0.0"

USER root


# ============================================================
# 1. SYSTEM DEPENDENCIES
# ============================================================

RUN apt-get update && apt-get install -y --no-install-recommends \
    procps \
    curl \
    wget \
    ca-certificates \
    gnupg \
    bzip2 \
    gzip \
    coreutils \
    && rm -rf /var/lib/apt/lists/*


# ============================================================
# 2. CHROME / CHROMIUM (headless, usado por Kaleido para exportar imágenes de Plotly)
#
# Google Chrome NUNCA publica paquete para linux/arm64 (solo amd64),
# y el paquete "chromium" de apt en Ubuntu 22.04+ es un stub de snap
# que no funciona dentro de Docker. En arm64 instalamos el Chromium
# que distribuye Playwright (binario estático, sin snap, con soporte
# oficial arm64) y lo enlazamos como "google-chrome" para que tanto
# esta misma validación como la auto-detección de Kaleido sigan
# funcionando sin cambiar nada más en el pipeline.
# ============================================================

ARG TARGETARCH

RUN set -eux; \
    if [ "$TARGETARCH" = "amd64" ]; then \
        mkdir -p /etc/apt/keyrings && \
        curl -fsSL https://dl.google.com/linux/linux_signing_key.pub \
            | gpg --dearmor -o /etc/apt/keyrings/google-chrome.gpg && \
        echo "deb [arch=amd64 signed-by=/etc/apt/keyrings/google-chrome.gpg] http://dl.google.com/linux/chrome/deb/ stable main" \
            > /etc/apt/sources.list.d/google-chrome.list && \
        apt-get update && \
        apt-get install -y --no-install-recommends google-chrome-stable && \
        rm -rf /var/lib/apt/lists/*; \
    else \
        apt-get update && \
        apt-get install -y --no-install-recommends python3-pip && \
        pip3 install --no-cache-dir playwright && \
        playwright install --with-deps chromium && \
        ln -sf "$(python3 -c 'from playwright.sync_api import sync_playwright; p = sync_playwright().start(); print(p.chromium.executable_path); p.stop()')" \
            /usr/local/bin/google-chrome && \
        apt-get purge -y --auto-remove python3-pip && \
        rm -rf /var/lib/apt/lists/*; \
    fi


# ============================================================
# 3. MAIN BIOINFORMATICS ENVIRONMENT
#
# Medaka NO se instala aquí.
# Se instalará posteriormente en un entorno virtual separado.
# ============================================================

RUN micromamba install -y -n base \
    -c conda-forge \
    -c bioconda \
    --strict-channel-priority \
    python=3.10 \
    samtools=1.22 \
    bcftools=1.22 \
    minimap2=2.30 \
    chopper=0.13.0 \
    porechop_abi=0.5.1 \
    nanoplot=1.48.0 \
    biopython=1.86 \
    pandas=2.3.2 \
    plotly=6.3.0 \
    python-kaleido=1.0.0 \
    && micromamba clean --all --yes


# ============================================================
# 4. MEDAKA 2.2.2 EN ENTORNO VIRTUAL SEPARADO
#
# Se instala separado de Conda para evitar conflictos de
# dependencias entre Medaka y HTSlib/BCFtools.
# ============================================================

RUN /opt/conda/bin/python -m venv /opt/medaka-venv \
    && /opt/medaka-venv/bin/python -m pip install --upgrade pip \
    && /opt/medaka-venv/bin/python -m pip install --no-cache-dir \
       medaka==2.2.2


# ============================================================
# 5. ENVIRONMENT VARIABLES
#
# IMPORTANTE:
#
# Conda va primero para que:
#
#   python
#   python3
#   pandas
#   Biopython
#   plotly
#   kaleido
#   NanoPlot
#   samtools
#   bcftools
#   minimap2
#   chopper
#   porechop_abi
#
# provengan del entorno principal.
#
# Medaka queda después en PATH y aporta:
#
#   medaka
#   medaka_consensus
#
# ============================================================

ENV PATH="/opt/conda/bin:/opt/medaka-venv/bin:${PATH}"

ENV LC_ALL=C.UTF-8
ENV LANG=C.UTF-8
ENV MPLBACKEND=Agg


# ============================================================
# 6. PIPELINE DIRECTORY
# ============================================================

WORKDIR /opt/hpv-pipeseq


# ============================================================
# 7. COPY PIPELINE
# ============================================================

COPY mainmklogo.nf .
COPY nextflow.config .
COPY bin ./bin
COPY references ./references
COPY logo.png ./logo.png


# ============================================================
# 8. VALIDATION
# ============================================================

RUN echo "============================================" \
    && echo "HPV-PipeSeq Docker validation" \
    && echo "============================================" \
    && echo "--- Python ---" \
    && which python \
    && python --version \
    && echo "--- Python3 ---" \
    && which python3 \
    && python3 --version \
    && echo "--- Medaka ---" \
    && which medaka \
    && medaka --version \
    && echo "--- Medaka consensus ---" \
    && which medaka_consensus \
    && echo "--- Samtools ---" \
    && which samtools \
    && samtools --version | head -n 1 \
    && echo "--- BCFtools ---" \
    && which bcftools \
    && bcftools --version | head -n 1 \
    && echo "--- Minimap2 ---" \
    && minimap2 --version \
    && echo "--- Chopper ---" \
    && chopper --version \
    && echo "--- Porechop ABI ---" \
    && porechop_abi --version \
    && echo "--- NanoPlot ---" \
    && NanoPlot --version \
    && echo "--- Python packages ---" \
    && python -c "import pandas; print('pandas:', pandas.__version__)" \
    && python -c "import Bio; print('Biopython:', Bio.__version__)" \
    && python -c "import plotly; print('plotly:', plotly.__version__)" \
    && python -c "import kaleido; print('kaleido: installed')" \
    && echo "--- Chrome ---" \
    && google-chrome --version \
    && echo "--- Logo ---" \
    && test -f /opt/hpv-pipeseq/logo.png \
    && echo "LOGO OK: /opt/hpv-pipeseq/logo.png" \
    && echo "--- Reference ---" \
    && test -f /opt/hpv-pipeseq/references/224_references.fasta \
    && echo "REFERENCE OK" \
    && echo "--- Primers ---" \
    && test -f /opt/hpv-pipeseq/references/primers.bed \
    && echo "PRIMERS OK" \
    && echo "--- Report script ---" \
    && test -f /opt/hpv-pipeseq/bin/generate_reportLV.py \
    && echo "REPORT SCRIPT OK" \
    && echo "============================================" \
    && echo "HPV-PipeSeq environment OK" \
    && echo "============================================"


# ============================================================
# 9. WORK DIRECTORY
# ============================================================

WORKDIR /work