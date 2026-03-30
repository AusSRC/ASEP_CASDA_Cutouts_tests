# Cutouts Sandbox

This project is a sandbox environment for testing and evaluating various cutout tools with the goal of identifying solutions that provide significant performance improvements over the current **Casda Montage cutout tool**.

## Purpose

The project serves as an experimental space to:
- Benchmark different cutout implementations
- Compare performance metrics and efficiency gains
- Identify viable alternatives that can speed up cutout operations
- Validate improvements through testing and profiling

## Structure

- `src/cutouts/` - Core cutout tool implementations
- `tests/` - Unit tests
- `tests-notebooks/` - Jupyter notebooks for exploratory testing and analysis
- `data/` - Sample data files for testing
- `external/` - External tool repositories (for example, git submodules)

## Getting Started

Refer to [DOCKER.md](DOCKER.md) for environment setup and running the project.

## Adding Objstore As A Submodule

To keep the external tool version pinned and reproducible across the team, add
the objstore repository as a submodule under `external/`.

```bash
# From repo root
git submodule add <OBJSTORE_GIT_URL> external/objstore
git commit -m "Add objstore submodule"
```

When collaborators clone this repository, they should initialize submodules:

```bash
git clone <THIS_REPO_URL>
cd cutouts
git submodule update --init --recursive
```

To pull newer objstore changes later:

```bash
cd external/objstore
git fetch
git checkout <branch-or-tag>
git pull
cd ../..
git add external/objstore
git commit -m "Update objstore submodule"
```
