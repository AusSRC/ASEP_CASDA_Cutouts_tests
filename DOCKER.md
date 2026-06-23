# Docker Usage

This repository builds a multi-tool container for FITS cutout benchmarking. The image includes:

- Montage C binaries (built from source)
- Python 3 + Poetry environment
- Python dependencies from `pyproject.toml`
- ObjStore helper code from `external/objstore`
- Cutout scripts from `src/cutouts`

## Build The Image

```bash
docker build -t cutouts-image .
```

## Run An Interactive Container

```bash
docker run --rm -it \
	-v "$PWD":/workspace \
	cutouts-image
```

Inside the container you can run:

```bash
which mSubCube
poetry --version
python --version
```

## Run Tools Directly

### Montage (mSubCube)

```bash
docker run --rm -v "$PWD":/workspace cutouts-image \
	python /app/cutouts/test_montage.py \
	/workspace/data/RACS-MID1_2124+28_25arcsec.fits \
	/workspace/data/out_montage.fits \
	10 --position middle
```

### Astropy cutout streaming

```bash
docker run --rm -v "$PWD":/workspace cutouts-image \
	python /app/cutouts/test_astropy.py \
	/workspace/data/RACS-MID1_2124+28_25arcsec.fits \
	10 --position middle \
	--output /workspace/data/out_astropy.fits
```

### cutout-fits CLI wrapper

```bash
docker run --rm -v "$PWD":/workspace cutouts-image \
	python /app/cutouts/test_cutout_fits.py \
	/workspace/data/RACS-MID1_2124+28_25arcsec.fits \
	/workspace/data/out_cutoutfits.fits \
	10 --position middle
```

### ObjStore presigned URL workflow

```bash
docker run --rm -v "$PWD":/workspace cutouts-image \
	python /app/cutouts/test_objstore.py \
	"<presigned_fits_url>" 10 /workspace/data/out_objstore.fits \
	--position middle --include-frequency
```

## Notes

- Montage binaries are in `/montage/bin` and included in `PATH`.
- Poetry virtualenv is at `/app/.venv`.
- `PYTHONPATH` includes `/app/external/objstore` so ObjStore imports work in scripts.
- For remote object-store access with S3-compatible backends, pass endpoint/URL options to the relevant script.

## Why Multi-Stage Build

The Dockerfile uses multi-stage build to keep runtime lean:

1. Builder stage compiles Montage with build dependencies.
2. Runtime stage copies built binaries and installs only runtime packages.
