# Reproduces the paper's software environment from nothing.
#
#   docker build -t redshiftms-paper .
#   docker run --rm -it redshiftms-paper
#
# The build itself is the test: it clones the three public repositories, builds
# the RedshiftMS CLI and the Python bindings from source, and regenerates every
# figure that needs no external data. If the build succeeds, a reviewer starting
# from a bare machine can get to the same point.
#
# Datasets are not baked in -- they are hundreds of gigabytes of public data.
# Mount them and point REDSHIFT_SPECTRA_DIR at the mount:
#
#   docker run --rm -it -v /path/to/datasets:/data \
#       -e REDSHIFT_SPECTRA_DIR=/data redshiftms-paper

FROM ubuntu:24.04

ENV DEBIAN_FRONTEND=noninteractive \
    MPLBACKEND=Agg

# pkg-config and the fontconfig headers are required: the plotting support in
# OxideMS links against fontconfig, so the Rust build fails without them.
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential \
        ca-certificates \
        curl \
        git \
        imagemagick \
        libfontconfig-dev \
        pkg-config \
        python3 \
        python3-venv \
    && rm -rf /var/lib/apt/lists/*

ENV CARGO_HOME=/opt/cargo \
    RUSTUP_HOME=/opt/rustup \
    PATH=/opt/cargo/bin:$PATH
RUN curl -sSf https://sh.rustup.rs | sh -s -- -y --default-toolchain stable --profile minimal

WORKDIR /opt

# The clustering CLI benchmarked in the paper.
RUN git clone --depth 1 https://github.com/um-univie/RedshiftMS.git \
    && cd RedshiftMS \
    && cargo build --release \
    && install -m 0755 target/release/redshift-ms /usr/local/bin/redshift-ms \
    && cargo clean

# The Python bindings, installed into their own virtual environment.
RUN git clone --depth 1 https://github.com/um-univie/oxidems_py.git \
    && cd oxidems_py \
    && python3 -m venv /opt/venv-oxidems \
    && /opt/venv-oxidems/bin/pip install --no-cache-dir maturin \
    && VIRTUAL_ENV=/opt/venv-oxidems /opt/venv-oxidems/bin/maturin develop --release \
    && cargo clean

# This repository: figure and table scripts, benchmark harness, DOE pipelines.
WORKDIR /opt/redshiftms-paper
COPY . .
RUN ./setup.sh

# Regenerating the data-free figures during the build makes a broken
# environment fail the build rather than surprise someone at run time.
RUN .venv/bin/python scripts/generate_partitioning_figure.py \
    && .venv/bin/python scripts/generate_toc_graphic.py \
    && .venv/bin/python scripts/generate_performance_metrics.py \
    && .venv/bin/python scripts/build_epsilon_table.py --results-dir data/eps_fill --out-dir tables \
    && .venv/bin/python scripts/build_si_tables.py --csv data/si_sensitivity_latest.csv

ENV PATH=/opt/redshiftms-paper/.venv/bin:$PATH
CMD ["/bin/bash"]
