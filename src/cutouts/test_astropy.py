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
import itertools
import sys
import time
from pathlib import Path
from urllib.parse import urlparse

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


def is_remote_source(source: str) -> bool:
    """Return True when source looks like a URL/object-storage path."""
    parsed = urlparse(source)
    return bool(parsed.scheme and parsed.scheme != "file")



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


def build_cutout_slices(
    shape: tuple[int, ...],
    percentage: float,
    position: str,
    include_frequency: bool,
):
    """Build numpy slices and human-readable FITS-style axis ranges."""
    ndim = len(shape)
    if ndim < 2:
        raise ValueError(f"Expected at least 2 dimensions, got shape {shape}")

    if not 0 < percentage <= 100:
        raise ValueError(f"Percentage must be between 0 and 100, got {percentage}")

    num_cutout_axes = 2
    if include_frequency and ndim >= 3:
        num_cutout_axes = 3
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

    if include_frequency and ndim >= 3:
        spectral_length = shape[0]
        spectral_start, spectral_end, spectral_size = get_axis_ranges(
            spectral_length, scale_factor, position
        )
        slices[0] = slice(spectral_start - 1, spectral_end)
        axis_ranges["spectral"] = (spectral_start, spectral_end, spectral_size)

    return tuple(slices), axis_ranges, scale_factor


# Mapping from numpy dtype name to FITS BITPIX value.
_DTYPE_TO_BITPIX: dict[str, int] = {
    "uint8": 8,
    "int16": 16,
    "int32": 32,
    "int64": 64,
    "float32": -32,
    "float64": -64,
}


def make_cutout_header(
    source_header: fits.Header,
    slices: tuple,
    shape: tuple,
    section_dtype: np.dtype,
) -> fits.Header:
    """Return an updated FITS header for the cutout region.

    Updates NAXIS sizes, CRPIX reference-pixel offsets, and BITPIX to match
    the dtype actually returned by hdu.section (which may differ from the
    source when BSCALE/BZERO scaling is applied).
    """
    header = source_header.copy()
    ndim = len(shape)

    # BITPIX must match the dtype that .section returns.
    bitpix = _DTYPE_TO_BITPIX.get(section_dtype.name, -64)
    header["BITPIX"] = bitpix

    # If the source had non-trivial scaling that has already been applied by
    # .section, remove BSCALE/BZERO so the output is unambiguous.
    bscale = float(source_header.get("BSCALE", 1))
    bzero = float(source_header.get("BZERO", 0))
    if bscale != 1.0 or bzero != 0.0:
        header.pop("BSCALE", None)
        header.pop("BZERO", None)

    # Update NAXISi and CRPIXi for every axis.
    # FITS convention: NAXIS1 = fastest (x, numpy axis ndim-1),
    #                  NAXIS2 = y,  NAXIS3 = spectral, …
    # So FITS axis i  <->  numpy axis (ndim - i).
    for numpy_ax in range(ndim):
        fits_ax = ndim - numpy_ax  # 1-indexed FITS axis number
        sl = slices[numpy_ax]
        ax_start = sl.start if sl.start is not None else 0
        ax_stop = sl.stop if sl.stop is not None else shape[numpy_ax]
        header[f"NAXIS{fits_ax}"] = ax_stop - ax_start
        crpix_key = f"CRPIX{fits_ax}"
        if crpix_key in source_header:
            # CRPIX is 1-based; removing ax_start pixels from the leading
            # edge shifts the reference pixel by ax_start.
            header[crpix_key] = float(source_header[crpix_key]) - ax_start

    return header


def _iter_planes(
    hdu: fits.PrimaryHDU,
    slices: tuple,
    shape: tuple,
):
    """Yield 2-D (y, x) planes by iterating over all leading axes via hdu.section.

    Only one plane is held in memory at a time, making this suitable for
    large spectral cubes.
    """
    y_slice = slices[-2]
    x_slice = slices[-1]
    leading_slices = slices[:-2]

    if not leading_slices:
        # 2-D image — yield the single spatial plane.
        yield np.asarray(hdu.section[y_slice, x_slice])
        return

    ranges = []
    for i, sl in enumerate(leading_slices):
        start = sl.start if sl.start is not None else 0
        stop = sl.stop if sl.stop is not None else shape[i]
        ranges.append(range(start, stop))

    for indices in itertools.product(*ranges):
        yield np.asarray(hdu.section[indices + (y_slice, x_slice)])


def write_cutout_to_file(
    hdu: fits.PrimaryHDU,
    slices: tuple,
    shape: tuple,
    output_path: Path,
    overwrite: bool = False,
) -> int:
    """Stream the cutout region to a FITS file without loading it all into memory.

    Uses fits.StreamingHDU to write one spatial plane at a time, so peak
    memory usage is proportional to a single (ny, nx) plane rather than the
    full cutout volume.

    Returns the number of data bytes written.
    """
    if output_path.exists() and not overwrite:
        raise FileExistsError(
            f"Output file already exists: {output_path}  "
            "(pass --overwrite to replace it)"
        )

    # Probe a minimal section to discover the dtype actually returned by
    # .section (may differ from the header BITPIX when scaling is applied).
    probe_slices = []
    for s in slices:
        start = s.start if s.start is not None else 0
        probe_slices.append(slice(start, start + 1))
    probe = np.asarray(hdu.section[tuple(probe_slices)])
    section_dtype = probe.dtype

    header = make_cutout_header(hdu.header, slices, shape, section_dtype)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    total_bytes = 0
    with fits.StreamingHDU(str(output_path), header) as shdu:
        for plane in _iter_planes(hdu, slices, shape):
            shdu.write(plane)
            total_bytes += plane.nbytes

    return total_bytes


def run_astropy_cutout(
    source: str,
    percentage: float,
    output_path: Path,
    position: str = "start",
    endpoint_url: str | None = None,
    include_frequency: bool = False,
    overwrite: bool = False,
) -> int:
    """Stream a FITS cutout from local file or remote storage and write it to disk."""
    position = position.lower()
    if position not in {"start", "middle", "end"}:
        raise ValueError(
            f"Position must be one of 'start', 'middle', or 'end', got '{position}'"
        )

    remote_source = is_remote_source(source)
    fsspec_kwargs = build_fsspec_kwargs(endpoint_url) if remote_source else None

    print(f"Opening FITS {'URL' if remote_source else 'file'}: {source}")
    overall_start = time.time()

    open_kwargs: dict = {}
    source_arg: str | Path = source
    if remote_source:
        open_kwargs = {
            "use_fsspec": True,
            "lazy_load_hdus": True,
            "fsspec_kwargs": fsspec_kwargs,
        }
    else:
        local_path = Path(source)
        if not local_path.exists():
            raise FileNotFoundError(f"Local FITS file not found: {source}")
        source_arg = local_path
        open_kwargs = {
            "memmap": True,
            "lazy_load_hdus": True
        }

    with fits.open(source_arg, **open_kwargs) as hdul:
        hdu = hdul[0]
        shape = hdu.shape

        if shape is None:
            raise ValueError("Could not determine FITS data shape from the primary HDU.")

        slices, axis_ranges, scale_factor = build_cutout_slices(
            shape,
            percentage,
            position,
            include_frequency,
        )

        print(f"Original shape: {shape}")
        cut_mode = (
            "volume" if include_frequency and len(shape) >= 3 else "spatial area"
        )
        print(f"Cutout percentage: {percentage}% of total {cut_mode}")
        print(f"Scale factor per cut axis: {scale_factor:.6f}")
        print(f"Position: {position}")
        print(f"Include frequency axis: {'yes' if include_frequency else 'no'}")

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

        cutout_size = (
            spatial_y[2] * spatial_x[2]
            * (axis_ranges["spectral"][2] if "spectral" in axis_ranges else
               (hdu.shape[0] if len(shape) >= 3 else 1))
        )
        if cutout_size == 0:
            raise RuntimeError("Cutout produced an empty result.")

        print(f"Writing cutout to: {output_path}")
        data_bytes = write_cutout_to_file(hdu, slices, shape, output_path, overwrite)

    elapsed_time = time.time() - overall_start
    size_mb = data_bytes / (1024 * 1024)
    file_size_mb = output_path.stat().st_size / (1024 * 1024)
    throughput = size_mb / elapsed_time if elapsed_time > 0 else float("inf")

    print("Cutout written successfully!")
    print(f"Elapsed time: {elapsed_time:.3f} seconds ({elapsed_time / 60:.3f} minutes)")
    print(f"Output file: {output_path}")
    print(f"Output file size (with FITS overhead): {file_size_mb:.3f} MB")
    print(f"Data bytes written: {size_mb:.3f} MB")
    print(f"Throughput: {throughput:.3f} MB/s")

    return 0


def main() -> int:
    """Parse arguments and run the Astropy cutout test."""
    parser = argparse.ArgumentParser(
        description=(
            "Test Astropy FITS cutouts using either a local file path or a remote/object "
            "storage URL"
        )
    )
    parser.add_argument(
        "source",
        help="Local FITS file path or remote/object-storage FITS URL to read from",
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
        "--endpoint-url",
        default=None,
        help="Optional S3-compatible endpoint URL (for example https://ingest.pawsey.org.au)",
    )
    parser.add_argument(
        "--include-frequency",
        action="store_true",
        help="Include spectral/frequency axis in cutout for 3D+ FITS cubes",
    )
    parser.add_argument(
        "--output",
        required=True,
        help="Path to write the output cutout FITS file",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite the output file if it already exists",
    )

    args = parser.parse_args()

    try:
        return run_astropy_cutout(
            source=args.source,
            percentage=args.percentage,
            output_path=Path(args.output),
            position=args.position,
            endpoint_url=args.endpoint_url,
            include_frequency=args.include_frequency,
            overwrite=args.overwrite,
        )
    except Exception as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())