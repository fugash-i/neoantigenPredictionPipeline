# Use a base image compatible with bioinformatic tools (often x86_64 based)
# We use ubuntu:22.04 as a stable base with newer GLIBC
FROM --platform=linux/amd64 ubuntu:22.04

# Prevent interactive prompts during package installation
ENV DEBIAN_FRONTEND=noninteractive

# Update and install system dependencies
RUN apt-get update && apt-get install -y \
    tcsh \
    wget \
    curl \
    unzip \
    build-essential \
    zlib1g-dev \
    libncurses5-dev \
    libncursesw5-dev \
    libbz2-dev \
    liblzma-dev \
    libgsl-dev \
    liblapack-dev \
    python3 \
    python3-pip \
    git \
    samtools \
    bc \
    && rm -rf /var/lib/apt/lists/*

# Install Miniforge (Conda-forge based, avoids Anaconda ToS issues)
ENV CONDA_DIR=/opt/conda
RUN wget --quiet https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh -O ~/miniforge.sh && \
    /bin/bash ~/miniforge.sh -b -p /opt/conda && \
    rm ~/miniforge.sh
ENV PATH=$CONDA_DIR/bin:$PATH

# Install Bioinformatics Tools via Conda (HISAT2, StringTie, rMATS)
# Miniforge uses conda-forge by default. We just add bioconda.
RUN conda create -y -n bioenv -c bioconda -c conda-forge python=3.10 hisat2 stringtie rmats && \
    conda clean --all -f -y
ENV PATH=/opt/conda/envs/bioenv/bin:$PATH

# Install SRA Toolkit (fasterq-dump)
RUN wget https://ftp-trace.ncbi.nlm.nih.gov/sra/sdk/3.0.0/sratoolkit.3.0.0-ubuntu64.tar.gz && \
    tar -zxvf sratoolkit.3.0.0-ubuntu64.tar.gz && \
    cp -r sratoolkit.3.0.0-ubuntu64/bin/* /usr/local/bin/ && \
    rm -rf sratoolkit.3.0.0* && \
    mkdir -p ~/.ncbi && \
    printf '/LIBS/GUID = "%s"\n/config/default = "false"\n/sra/default = "false"\n' $(uuidgen) > ~/.ncbi/user-settings.mkfg

# Install Python Dependencies
COPY requirements.txt /tmp/requirements.txt
RUN pip install -r /tmp/requirements.txt

# Download MHCflurry models during build to avoid downloading at runtime
RUN mhcflurry-downloads fetch

# Create working directory
WORKDIR /app
COPY . /app

# Entry point
# CMD ["python", "main.py"]
