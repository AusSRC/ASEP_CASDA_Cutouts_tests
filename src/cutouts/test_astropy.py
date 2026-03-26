#!/usr/bin/env python
"""
Test script for Astropy FITS cutouts from remote storage.

This script fetches a cutout from a remote FITS file using Astropy. The user
provides a FITS URL and a percentage of total area or volume to extract. The
same percentage and position are applied to the spatial axes and, when present,
the leading spectral axis.

Usage:
    python test_astropy.py <url> <percentage> [--position {start,middle,end}]
        [--endpoint-url ENDPOINT_URL] [--no-anon]
"""

import argparse
import sys
import time

import numpy as np
from astropy.io import fits
from dataclasses import dataclass

@dataclass(frozen=True)
class FssSpec:
    anon: bool = True
    client_kwargs: dict[str, str] | None = None


def build_fsspec_kwargs(endpoint_url: str | None = None) -> dict:
    """Build fsspec kwargs for remote URL access."""
    fsspec = FssSpec(True, {"endpoint_url": endpoint_url}) if endpoint_url else FssSpec(True)
    return fsspec.__dict__



def get_axis_ranges(length: int, scale_factor: float, position: str) -> tuple[int, int, int]:
    """Return FITS-style 1-based inclusive start/end plus output size for one axis."""
    size = max(1, int(round(scale_factor * length)))

    if position == "start":
        start = 1
    elif position == "end":
        start = length - size + 1
    else:
        start = (length - size) // 2 + 1

    end = start + size - 1
    return start, end, size


def build_cutout_slices(shape: tuple[int, ...], percentage: float, position: str):
    """Build numpy slices and human-readable FITS-style axis ranges."""
    ndim = len(shape)
    if ndim < 2:
        raise ValueError(f"Expected at least 2 dimensions, got shape {shape}")

    if not 0 < percentage <= 100:
        raise ValueError(f"Percentage must be between 0 and 100, got {percentage}")

    num_cutout_axes = 2 if ndim == 2 else 3
    scale_factor = (percentage / 100.0) ** (1.0 / num_cutout_axes)

    slices = [slice(None)] * ndim
    axis_ranges: dict[str, tuple[int, int, int]] = {}

    y_length = shape[-2]
    x_length = shape[-1]
    y_start, y_end, y_size = get_axis_ranges(y_length, scale_factor, position)
    x_start, x_end, x_size = get_axis_ranges(x_length, scale_factor, position)
    slices[-2] = slice(y_start - 1, y_end)
    slices[-1] = slice(x_start - 1, x_end)
    axis_ranges["spatial_y"] = (y_start, y_end, y_size)
    axis_ranges["spatial_x"] = (x_start, x_end, x_size)

    if ndim >= 3:
        spectral_length = shape[0]
        spectral_start, spectral_end, spectral_size = get_axis_ranges(
            spectral_length, scale_factor, position
        )
        slices[0] = slice(spectral_start - 1, spectral_end)
        axis_ranges["spectral"] = (spectral_start, spectral_end, spectral_size)

    return tuple(slices), axis_ranges, scale_factor


def format_stats(data: np.ndarray) -> str:
    """Return a compact min/max summary for the fetched cutout."""
    try:
        min_value = np.nanmin(data)
        max_value = np.nanmax(data)
    except (TypeError, ValueError):
        return "Data range: unavailable"

    return f"Data range: min={min_value}, max={max_value}"


def run_astropy_cutout(
    url: str,
    percentage: float,
    position: str = "start",
    endpoint_url: str | None = None,
) -> int:
    """Fetch a FITS cutout from remote storage using Astropy."""
    position = position.lower()
    if position not in {"start", "middle", "end"}:
        raise ValueError(
            f"Position must be one of 'start', 'middle', or 'end', got '{position}'"
        )

    fsspec_kwargs = build_fsspec_kwargs(endpoint_url)

    print(f"Opening FITS URL: {url}")
    overall_start = time.time()

    with fits.open(
        url,
        use_fsspec=True,
        lazy_load_hdus=True,
        fsspec_kwargs=fsspec_kwargs,
    ) as hdul:
        hdu = hdul[0]
        shape = hdu.shape

        if shape is None:
            raise ValueError("Could not determine FITS data shape from the primary HDU.")

        slices, axis_ranges, scale_factor = build_cutout_slices(shape, percentage, position)

        print(f"Original shape: {shape}")
        print(
            f"Cutout percentage: {percentage}% of total {'volume' if len(shape) >= 3 else 'area'}"
        )
        print(f"Scale factor per cut axis: {scale_factor:.6f}")
        print(f"Position: {position}")

        spectral = axis_ranges.get("spectral")
        if spectral is not None:
            print(
                "Spectral range: "
                f"{spectral[0]}:{spectral[1]} ({spectral[2]} channels)"
            )

        spatial_y = axis_ranges["spatial_y"]
        spatial_x = axis_ranges["spatial_x"]
        print(
            "Spatial ranges: "
            f"Y={spatial_y[0]}:{spatial_y[1]} ({spatial_y[2]} pixels), "
            f"X={spatial_x[0]}:{spatial_x[1]} ({spatial_x[2]} pixels)"
        )

        data = np.asarray(hdu.section[slices])

    elapsed_time = time.time() - overall_start
    size_mb = data.nbytes / (1024 * 1024)
    throughput = size_mb / elapsed_time if elapsed_time > 0 else float("inf")

    if data.size == 0:
        raise RuntimeError("Cutout produced an empty result.")

    print("Cutout fetched successfully!")
    print(f"Elapsed time: {elapsed_time:.3f} seconds ({elapsed_time / 60:.3f} minutes)")
    print(f"Result shape: {data.shape}")
    print(f"Result dtype: {data.dtype}")
    print(f"Result size: {size_mb:.3f} MB")
    print(f"Throughput: {throughput:.3f} MB/s")
    print(format_stats(data))

    return 0


def main() -> int:
    """Parse arguments and run the Astropy cutout test."""
    parser = argparse.ArgumentParser(
        description="Test Astropy remote FITS cutouts using a URL and cutout percentage"
    )
    parser.add_argument("url", help="Remote FITS URL to read from")
    parser.add_argument(
        "percentage",
        type=float,
        help="Percentage of total area or volume to include in the cutout (0-100)",
    )
    parser.add_argument(
        "--position",
        choices=["start", "middle", "end"],
        default="start",
        help="Where to place the cutout along the cut axes",
    )
    parser.add_argument(
        "--endpoint-url",
        default=None,
        help="Optional S3-compatible endpoint URL (for example https://ingest.pawsey.org.au)",
    )

    args = parser.parse_args()

    try:
        return run_astropy_cutout(
            url=args.url,
            percentage=args.percentage,
            position=args.position,
            endpoint_url=args.endpoint_url,
        )
    except Exception as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())