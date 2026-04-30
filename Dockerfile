# Stage 1: Build Montage C tool
FROM gcc:12 AS builder

# Install build dependencies
RUN apt-get update \
     && apt-get install -y --no-install-recommends \
         ca-certificates \
     && apt-get clean \
     && update-ca-certificates \
     && rm -rf /var/lib/apt/lists/*

# Clone and build Montage
RUN git clone https://github.com/csiro-rds/Montage.git /montage && \
    cd /montage && \
    git checkout develop && \
    make

# Stage 2: Runtime image with only the compiled binaries
FROM ubuntu:latest

# Install only minimal runtime dependencies (no build tools)
RUN apt-get update \
    && apt-get install -y --no-install-recommends \
       curl \
       libcurl4 \
       libgomp1 \
       python3 \
       python3-pip \
       pipx \
       git \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*

# Install Poetry
RUN pipx install poetry

# Make pipx-installed tools available in subsequent layers
ENV PATH="/root/.local/bin:$PATH"

# Keep the virtualenv outside the bind-mounted workspace so it survives
# when the repository is mounted into the container for dev-container use.
ENV POETRY_VIRTUALENVS_CREATE=true
ENV POETRY_VIRTUALENVS_IN_PROJECT=true

# Copy compiled Montage binaries from builder stage
COPY --from=builder /montage/bin /montage/bin

# Copy pyproject.toml and poetry.lock for dependency installation
COPY pyproject.toml poetry.lock /app/

# Install Python dependencies with Poetry
RUN cd /app && poetry install --no-cache --no-root

# Copy external tool repositories (for example, git submodules under external/).
# Keeping these in the image allows tests to run even without a bind mount.
COPY external /app/external

# Copy python scripts from repo
COPY src/cutouts /app/cutouts

# Use Poetry's virtualenv Python by default and keep Montage in PATH
ENV PATH="/app/.venv/bin:/montage/bin:/root/.local/bin:$PATH"

# Add external/objstore to PYTHONPATH so imports work without sys.path manipulation
ENV PYTHONPATH="/app/external/objstore:$PYTHONPATH"

WORKDIR /app

# Default to an interactive shell
CMD ["/bin/bash"]
