#!/usr/bin/env python
"""
Test script for ObjStore FITS cutouts from remote storage via presigned URL.

This script fetches a cutout from a remote FITS file using ObjStore's UrlObject
and FITSheaderFromURL classes. The user provides a presigned URL and a percentage
of total area or volume to extract. The same percentage and position are applied
to the spatial axes and, when present, the spectral axis.

Usage:
    python test_objstore.py <url> <percentage> [--position {start,middle,end}]
        [--include-frequency] [--num-threads NUM_THREADS]
"""

from __future__ import annotations

import argparse
import sys
import time

from FITSheader import FITSheaderFromURL
from URLObject import UrlObject


def get_axis_ranges(
    length: int, scale_factor: float, position: str
) -> tuple[int, int, int]:
    """Return 0-based start index, exclusive end index, and size for one axis."""
    size = max(1, int(round(scale_factor * length)))

    if position == "start":
        start = 0
    elif position == "end":
        start = length - size
    else:  # middle
        start = (length - size) // 2

    end = start + size
    return start, end, size


def run_objstore_cutout(
    url: str,
    percentage: float,
    position: str = "start",
    include_frequency: bool = False,
    num_threads: int = 1,
) -> int:
    """Fetch a FITS cutout from remote storage via presigned URL using ObjStore."""
    position = position.lower()
    if position not in {"start", "middle", "end"}:
        raise ValueError(
            f"Position must be one of 'start', 'middle', or 'end', got '{position}'"
        )

    if not 0 < percentage <= 100:
        raise ValueError(f"Percentage must be between 0 and 100, got {percentage}")

    print(f"Opening FITS URL: {url}")
    overall_start = time.time()

    # Fetch FITS header from the remote URL
    header_fetch_start = time.time()
    hdr = FITSheaderFromURL(url)
    header_dict = hdr.getHeaderDict()
    header_fetch_elapsed = time.time() - header_fetch_start

    xsize = int(header_dict.get("NAXIS1", 0))
    ysize = int(header_dict.get("NAXIS2", 0))
    naxis = int(header_dict.get("NAXIS", 0))
    zsize = 1

    if naxis == 3:
        zsize = int(header_dict.get("NAXIS3", 0))
    elif naxis == 4:
        zsize = int(header_dict.get("NAXIS4", 0))

    if xsize == 0 or ysize == 0:
        raise ValueError(
            f"Could not read NAXIS1 ({xsize}) or NAXIS2 ({ysize}) from FITS header"
        )

    print(f"FITS dimensions: {xsize} x {ysize} pixels", end="")
    if zsize > 1:
        print(f" x {zsize} channels", end="")
    print()

    # Calculate cutout dimensions
    num_axes = 2
    if include_frequency and zsize > 1:
        num_axes = 3
    scale_factor = (percentage / 100.0) ** (1.0 / num_axes)

    # Calculate spatial ranges (0-based for ObjStore)
    x_start, x_end, x_size = get_axis_ranges(xsize, scale_factor, position)
    y_start, y_end, y_size = get_axis_ranges(ysize, scale_factor, position)

    # Calculate spectral range if applicable
    z_start, z_end, z_size = 0, zsize, zsize
    if include_frequency and zsize > 1:
        z_start, z_end, z_size = get_axis_ranges(zsize, scale_factor, position)

    print(f"Cutout percentage: {percentage}% of total {'volume' if zsize > 1 else 'area'}")
    print(f"Scale factor per cut axis: {scale_factor:.6f}")
    print(f"Position: {position}")
    print(f"Include frequency axis: {'yes' if include_frequency else 'no'}")

    if zsize > 1:
        print(
            f"Spectral range: {z_start}:{z_end} ({z_size} channels)"
        )

    print(
        f"Spatial ranges: "
        f"Y={y_start}:{y_end} ({y_size} pixels), "
        f"X={x_start}:{x_end} ({x_size} pixels)"
    )

    # Fetch subcube data from object store
    print(f"Fetching subcube with {num_threads} thread(s)...")
    obj = UrlObject(url)
    data_fetch_start = time.time()
    data = obj.getPartitionData(
        x_start, x_end - 1, y_start, y_end - 1, z_start, z_end - 1, hdr, num_threads
    )
    data_fetch_elapsed = time.time() - data_fetch_start

    # ObjStore returns a flat 1D array; reshape into cutout dimensions for clarity.
    expected_elements = x_size * y_size * z_size
    if data.size != expected_elements:
        raise RuntimeError(
            "Unexpected number of elements returned from ObjStore: "
            f"got {data.size}, expected {expected_elements} "
            f"for (z={z_size}, y={y_size}, x={x_size})"
        )

    if z_size > 1:
        shaped_data = data.reshape((z_size, y_size, x_size))
    else:
        shaped_data = data.reshape((y_size, x_size))

    elapsed_time = time.time() - overall_start

    # Report results
    size_mb = shaped_data.nbytes / (1024 * 1024)
    throughput = size_mb / data_fetch_elapsed if data_fetch_elapsed > 0 else float("inf")

    if shaped_data.size == 0:
        raise RuntimeError("Cutout produced an empty result.")

    print("Cutout fetched successfully!")
    print(f"Header fetch time: {header_fetch_elapsed:.3f} seconds")
    print(f"Data fetch time: {data_fetch_elapsed:.3f} seconds ({data_fetch_elapsed / 60:.3f} minutes)")
    print(f"Total elapsed time: {elapsed_time:.3f} seconds ({elapsed_time / 60:.3f} minutes)")
    print(f"Raw result shape: {data.shape}")
    print(f"Reshaped result shape: {shaped_data.shape}")
    print(f"Result dtype: {shaped_data.dtype}")
    print(f"Result size: {size_mb:.3f} MB")
    print(f"Throughput: {throughput:.3f} MB/s")

    return 0


def main() -> int:
    """Parse arguments and run the ObjStore cutout test."""
    parser = argparse.ArgumentParser(
        description=(
            "Test ObjStore FITS cutouts using a presigned URL "
            "to a remote FITS file in object storage"
        )
    )
    parser.add_argument(
        "url",
        help="Presigned URL to the remote FITS file in object storage",
    )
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
        "--include-frequency",
        action="store_true",
        help="Include spectral/frequency axis in cutout for 3D+ FITS cubes",
    )
    parser.add_argument(
        "--num-threads",
        type=int,
        default=1,
        help="Number of threads to use for parallel data fetching",
    )

    args = parser.parse_args()

    try:
        return run_objstore_cutout(
            url=args.url,
            percentage=args.percentage,
            position=args.position,
            include_frequency=args.include_frequency,
            num_threads=args.num_threads,
        )
    except Exception as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
