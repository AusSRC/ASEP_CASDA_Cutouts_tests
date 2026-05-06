#!/usr/bin/env python
"""
Test script for ObjStore FITS cutouts from remote storage via presigned URL.

This script fetches a cutout from a remote FITS file using ObjStore's UrlObject
and FITSheaderFromURL classes. The user provides a presigned URL, a percentage
of total area or volume to extract, and an output file path. The cutout is
streamed to disk one spatial plane at a time using fits.StreamingHDU, keeping
peak memory proportional to a single (ny, nx) plane.

Usage:
    python test_objstore.py <url> <percentage> <output_path>
        [--position {start,middle,end}] [--include-frequency]
        [--num-threads NUM_THREADS] [--overwrite]
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

from astropy.io import fits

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


def build_source_header(hdr: FITSheaderFromURL) -> fits.Header:
    """Parse an astropy FITS Header from a FITSheaderFromURL object."""
    return fits.Header.fromstring(hdr.rawHdrData().decode("latin-1"), sep="")


def make_cutout_header(
    source_header: fits.Header,
    x_start: int,
    y_start: int,
    z_start: int,
    x_size: int,
    y_size: int,
    z_size: int,
    naxis: int,
) -> fits.Header:
    """Return an updated FITS header for the ObjStore cutout region.

    Adjusts NAXISi sizes and CRPIXi reference-pixel offsets.  ObjStore always
    returns big-endian float32 data, so BITPIX is forced to -32 and any
    BSCALE/BZERO scaling cards are removed.
    """
    header = source_header.copy()
    header["BITPIX"] = -32
    header.pop("BSCALE", None)
    header.pop("BZERO", None)

    header["NAXIS1"] = x_size
    header["NAXIS2"] = y_size
    if "CRPIX1" in source_header:
        header["CRPIX1"] = float(source_header["CRPIX1"]) - x_start
    if "CRPIX2" in source_header:
        header["CRPIX2"] = float(source_header["CRPIX2"]) - y_start

    if naxis == 3 and "NAXIS3" in header:
        header["NAXIS3"] = z_size
        if "CRPIX3" in source_header:
            header["CRPIX3"] = float(source_header["CRPIX3"]) - z_start
    elif naxis == 4 and "NAXIS4" in header:
        header["NAXIS4"] = z_size
        if "CRPIX4" in source_header:
            header["CRPIX4"] = float(source_header["CRPIX4"]) - z_start

    return header


def write_cutout_to_file(
    obj: UrlObject,
    hdr: FITSheaderFromURL,
    cutout_header: fits.Header,
    x_start: int,
    x_end: int,
    y_start: int,
    y_end: int,
    z_start: int,
    x_size: int,
    y_size: int,
    z_size: int,
    xsize: int,
    ysize: int,
    output_path: Path,
    overwrite: bool = False,
) -> int:
    """Stream the ObjStore cutout to a FITS file one spatial plane at a time.

    Manually primes the UrlObject properties required by getWholeChannel so
    that only one plane is held in memory at a time — analogous to the
    hdu.section streaming in test_astropy.py.

    Returns the number of data bytes written.
    """
    if output_path.exists() and not overwrite:
        raise FileExistsError(
            f"Output file already exists: {output_path}  "
            "(pass --overwrite to replace it)"
        )

    # Prime the UrlObject internals needed by getWholeChannel.
    obj.hdrsize = hdr.len()
    obj.xsize = xsize
    obj.ysize = ysize
    obj.chsize = xsize * ysize
    obj.xlen = x_size
    obj.ylen = y_size
    obj.zlen = z_size

    output_path.parent.mkdir(parents=True, exist_ok=True)
    total_bytes = 0

    with fits.StreamingHDU(str(output_path), cutout_header) as shdu:
        for ch in range(z_size):
            plane_data = obj.getWholeChannel(
                x_start, x_end - 1, y_start, y_end - 1, z_start, 0, ch
            )
            plane = plane_data.reshape(y_size, x_size)
            shdu.write(plane)
            total_bytes += plane.nbytes
            if z_size > 1:
                print(f"  Written channel {ch + 1}/{z_size}", flush=True)

    return total_bytes


def run_objstore_cutout(
    url: str,
    percentage: float,
    output_path: Path,
    position: str = "start",
    include_frequency: bool = False,
    num_threads: int = 1,
    overwrite: bool = False,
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
        print(f"Spectral range: {z_start}:{z_end} ({z_size} channels)")

    print(
        f"Spatial ranges: "
        f"Y={y_start}:{y_end} ({y_size} pixels), "
        f"X={x_start}:{x_end} ({x_size} pixels)"
    )

    if x_size == 0 or y_size == 0 or z_size == 0:
        raise RuntimeError("Cutout produced an empty result.")

    # Build the cutout FITS header
    source_header = build_source_header(hdr)
    cutout_header = make_cutout_header(
        source_header, x_start, y_start, z_start, x_size, y_size, z_size, naxis
    )

    # Stream the cutout to disk one channel at a time
    print(f"Writing cutout to: {output_path}")
    obj = UrlObject(url)
    data_fetch_start = time.time()
    data_bytes = write_cutout_to_file(
        obj, hdr, cutout_header,
        x_start, x_end, y_start, y_end, z_start,
        x_size, y_size, z_size,
        xsize, ysize,
        output_path, overwrite,
    )
    data_fetch_elapsed = time.time() - data_fetch_start

    elapsed_time = time.time() - overall_start
    size_mb = data_bytes / (1024 * 1024)
    file_size_mb = output_path.stat().st_size / (1024 * 1024)
    throughput = size_mb / data_fetch_elapsed if data_fetch_elapsed > 0 else float("inf")

    print("Cutout written successfully!")
    print(f"Header fetch time: {header_fetch_elapsed:.3f} seconds")
    print(f"Data fetch time: {data_fetch_elapsed:.3f} seconds ({data_fetch_elapsed / 60:.3f} minutes)")
    print(f"Total elapsed time: {elapsed_time:.3f} seconds ({elapsed_time / 60:.3f} minutes)")
    print(f"Output file: {output_path}")
    print(f"Output file size (with FITS overhead): {file_size_mb:.3f} MB")
    print(f"Data bytes written: {size_mb:.3f} MB")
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
        "output_path",
        type=Path,
        help="Path to the output FITS file to write the cutout to",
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
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite the output file if it already exists",
    )

    args = parser.parse_args()

    try:
        return run_objstore_cutout(
            url=args.url,
            percentage=args.percentage,
            output_path=args.output_path,
            position=args.position,
            include_frequency=args.include_frequency,
            num_threads=args.num_threads,
            overwrite=args.overwrite,
        )
    except Exception as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
