# Cutouts Sandbox

This repository is a sandbox for benchmarking and validating multiple FITS cutout approaches inside one reproducible container environment.

It currently includes Montage C tooling plus Python-based workflows (Astropy, cutout-fits, and ObjStore).

## What Is In This Repo

### Core Tool Scripts

All runnable cutout scripts currently live in `src/cutouts/`:

- `test_montage.py`
	- Runs Montage `mSubCube` with percent-based cutouts.
	- Supports `start`, `middle`, or `end` positioning.
	- Detects and slices a spectral axis when present.

- `test_astropy.py`
	- Streams cutouts via `astropy.io.fits` from local or remote FITS sources.
	- Supports object-store endpoints (`--endpoint-url`) and optional spectral inclusion.
	- Writes output via `fits.StreamingHDU` to keep memory usage low.

- `test_cutout_fits.py`
	- Computes a percent-based cutout plan (WCS center, radius, frequency bounds).
	- Executes the `cutout-fits` CLI with computed arguments.
	- Supports `--dry-run` for planning/debugging.

- `test_objstore.py`
	- Fetches remote FITS cutouts from a presigned URL using ObjStore helpers.
	- Streams output channel-by-channel to reduce peak memory.
	- Supports optional spectral-axis slicing and overwrite protection.

- `test_astropy_rahul.py`
	- Experimental/perf script for direct Astropy section reads from S3/public data.

### External ObjStore Utilities

`external/objstore/` contains ObjStore helper modules and example scripts for:

- Downloading full objects
- Uploading objects
- Generating presigned URLs
- Fetching FITS subcubes

See `external/objstore/README.md` for details.

### Batch And Ops Scripts

`scripts/` includes HPC/job-support material:

- `dug_run_montage.job`: example job script for running Montage-based cutouts in a container.
- `dug_accounting_commands.txt`: Slurm accounting/efficiency commands (`sacct`, `seff`).

## Repository Layout

- `src/cutouts/`: cutout tool scripts and benchmarks
- `data/`: local sample FITS data
- `external/`: vendored/submodule external tooling (ObjStore)
- `scripts/`: job and ops helper scripts
- `tests/`: test package scaffolding

## Quick Start

Use the container flow in `DOCKER.md`.

Typical local run pattern from repo root:

```bash
poetry install
poetry run python src/cutouts/test_montage.py data/RACS-MID1_2124+28_25arcsec.fits /tmp/montage_cutout.fits 10
poetry run python src/cutouts/test_astropy.py data/RACS-MID1_2124+28_25arcsec.fits 10 --output /tmp/astropy_cutout.fits
```

For remote/presigned URL workflows, use `test_objstore.py` or the examples under `external/objstore/`.

## ObjStore As A Submodule

To keep the ObjStore version pinned and reproducible across the team, add it under `external/` as a submodule.

```bash
git submodule add <OBJSTORE_GIT_URL> external/objstore
git commit -m "Add objstore submodule"
```

After clone:

```bash
git clone <THIS_REPO_URL>
cd cutouts
git submodule update --init --recursive
```

To update later:

```bash
cd external/objstore
git fetch
git checkout <branch-or-tag>
git pull
cd ../..
git add external/objstore
git commit -m "Update objstore submodule"
```
