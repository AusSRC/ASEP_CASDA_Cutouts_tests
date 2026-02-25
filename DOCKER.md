# Docker image for Montage C tool

This image builds and installs the **Montage C command-line tool** from the source repository at https://github.com/d-r-scott/Montage using a multi-stage build approach.

## Build

```bash
docker build -t montage-image .
```

## Run

Interactive shell with Montage tools available:

```bash
docker run --rm -it montage-image
# Inside container you can run: montage -h
```

Or run a specific Montage command directly:

```bash
docker run --rm montage-image mAdd -h
```

## Image Optimization

The Dockerfile uses a **multi-stage build**:
1. **Builder stage**: Installs `gcc`, `make`, and build dependencies; clones and compiles Montage
2. **Runtime stage**: Copies only the compiled binaries; excludes `gcc`, `make`, and other build tools

This keeps the final image lean and portable.
