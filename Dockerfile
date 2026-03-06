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
RUN git clone https://github.com/cweiss95/Montage.git /montage && \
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
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*

# Copy compiled Montage binaries from builder stage
COPY --from=builder /montage/bin /montage/bin

# Add Montage to PATH
ENV PATH=/montage/bin:$PATH

WORKDIR /workspace

# Default to an interactive shell
CMD ["/bin/bash"]
