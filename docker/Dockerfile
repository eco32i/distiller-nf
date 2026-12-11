FROM mambaorg/micromamba:2.0-debian12-slim

LABEL org.opencontainers.image.source="https://github.com/open2c/distiller-nf"
LABEL org.opencontainers.image.description="Modernized distiller-nf DSL2 Hi-C / Micro-C environment"

USER root
RUN apt-get update && \
    apt-get install -y --no-install-recommends \
        bash \
        ca-certificates \
        coreutils \
        curl \
        findutils \
        fontconfig \
        fonts-dejavu-core \
        gawk \
        grep \
        locales \
        procps \
        sed \
        tar \
        wget && \
    sed -i '/en_US.UTF-8/s/^# //g' /etc/locale.gen && \
    locale-gen en_US.UTF-8 && \
    rm -rf /var/lib/apt/lists/*

ENV LANG=en_US.UTF-8 \
    LANGUAGE=en_US:en \
    LC_ALL=en_US.UTF-8

USER $MAMBA_USER
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml VERSION /tmp/

RUN micromamba install -y -n base -f /tmp/environment.yml && \
    micromamba clean --all --yes && \
    rm -f /tmp/environment.yml /tmp/VERSION

ENV MAMBA_DOCKERFILE_ACTIVATE=1 \
    PATH="/opt/conda/bin:${PATH}"
