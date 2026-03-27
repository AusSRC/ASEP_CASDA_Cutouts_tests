#!/usr/bin/env python
"""
Test script for Astropy FITS cutouts from remote storage.

This script fetches a cutout from a remote FITS file using Astropy. The user
provides a FITS URL and a percentage of total area or volume to extract. The
same percentage and position are applied to the spatial axes and, when present,
the leading spectral axis.

Usage:
    python test_astropy.py <source> <percentage> [--position {start,middle,end}]
        [--endpoint-url ENDPOINT_URL] [--include-frequency]
        [--output OUTPUT] [--chunk-size CHUNK_SIZE] [--overwrite-output]
        [--fsspec-block-size FSSPEC_BLOCK_SIZE]
        [--fsspec-cache-type {bytes,readahead,none,mmap}]
"""

import argparse
import sys
import time
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.parse import urlparse

import numpy as np
from astropy.io import fits
from dataclasses import dataclass

@dataclass(frozen=True)
class FssSpec:
    anon: bool = True
    client_kwargs: dict[str, str] | None = None
    block_size: int | None = None
    cache_type: str | None = None


def build_fsspec_kwargs(
    endpoint_url: str | None = None,
    block_size: int | None = None,
    cache_type: str | None = None,
) -> dict:
    """Build fsspec kwargs for remote URL access."""
    client_kwargs = {"endpoint_url": endpoint_url} if endpoint_url else None
    fsspec = FssSpec(
        anon=True,
        client_kwargs=client_kwargs,
        block_size=block_size,
        cache_type=cache_type,
    )
    return {key: value for key, value in fsspec.__dict__.items() if value is not None}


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


def get_cutout_shape(shape: tuple[int, ...], slices: tuple[slice, ...]) -> tuple[int, ...]:
    """Return output cutout shape implied by slices."""
    cutout_shape: list[int] = []
    for axis, axis_slice in enumerate(slices):
        start, stop, step = axis_slice.indices(shape[axis])
        if step != 1:
            raise ValueError("Only unit-step slices are supported")
        cutout_shape.append(max(0, stop - start))
    return tuple(cutout_shape)


def choose_stream_axis(cutout_shape: tuple[int, ...]) -> int:
    """Choose a chunk axis that preserves right-most axis contiguity.

    We avoid chunking along the right-most axis because it is usually contiguous
    in FITS row-major layout and therefore fastest to read in larger spans.
    """
    if len(cutout_shape) < 2:
        return 0

    for axis in range(0, len(cutout_shape) - 1):
        if cutout_shape[axis] > 1:
            return axis
    return 0


def build_chunk_pairs(
    source_shape: tuple[int, ...],
    source_slices: tuple[slice, ...],
    chunk_axis: int,
    chunk_size: int,
):
    """Yield (source_chunk_slices, output_chunk_slices) pairs."""
    base_start, base_stop, base_step = source_slices[chunk_axis].indices(source_shape[chunk_axis])
    if base_step != 1:
        raise ValueError("Only unit-step slices are supported")

    full_len = max(0, base_stop - base_start)
    if full_len == 0:
        return

    step = max(1, chunk_size)
    for offset in range(0, full_len, step):
        chunk_start = base_start + offset
        chunk_stop = min(base_start + offset + step, base_stop)
        chunk_len = chunk_stop - chunk_start

        src_chunk = list(source_slices)
        src_chunk[chunk_axis] = slice(chunk_start, chunk_stop)

        out_chunk = [slice(None)] * len(source_shape)
        out_chunk[chunk_axis] = slice(offset, offset + chunk_len)

        yield tuple(src_chunk), tuple(out_chunk)


def update_header_for_cutout(
    header: fits.Header,
    source_slices: tuple[slice, ...],
    source_shape: tuple[int, ...],
    cutout_shape: tuple[int, ...],
) -> fits.Header:
    """Update NAXIS/CRPIX keywords for the cutout coordinates."""
    out_header = header.copy()
    ndim = len(source_shape)

    out_header["NAXIS"] = ndim
    for axis in range(ndim):
        fits_axis = ndim - axis
        out_header[f"NAXIS{fits_axis}"] = cutout_shape[axis]

        start, _, _ = source_slices[axis].indices(source_shape[axis])
        crpix_key = f"CRPIX{fits_axis}"
        if crpix_key in out_header:
            out_header[crpix_key] = out_header[crpix_key] - start

    return out_header


def stream_cutout_to_fits(
    hdu: fits.PrimaryHDU,
    source_slices: tuple[slice, ...],
    output_path: Path,
    chunk_size: int,
    overwrite: bool,
) -> tuple[tuple[int, ...], np.dtype, float, str]:
    """Read cutout section-by-section and write it to a FITS file on disk."""
    source_shape = hdu.shape
    if source_shape is None:
        raise ValueError("Could not determine FITS data shape from the primary HDU.")

    cutout_shape = get_cutout_shape(source_shape, source_slices)
    if any(length <= 0 for length in cutout_shape):
        raise RuntimeError("Cutout produced an empty result.")

    stream_axis = choose_stream_axis(cutout_shape)
    chunk_iter = build_chunk_pairs(source_shape, source_slices, stream_axis, chunk_size)
    first_pair = next(chunk_iter, None)
    if first_pair is None:
        raise RuntimeError("Cutout produced an empty result.")

    first_src, first_out = first_pair
    first_chunk = np.asarray(hdu.section[first_src])
    if first_chunk.size == 0:
        raise RuntimeError("Cutout produced an empty result.")

    min_value = np.nanmin(first_chunk)
    max_value = np.nanmax(first_chunk)
    dtype = first_chunk.dtype

    output_path.parent.mkdir(parents=True, exist_ok=True)
    if output_path.exists() and not overwrite:
        raise FileExistsError(f"Output file exists and overwrite is disabled: {output_path}")

    temp_handle = NamedTemporaryFile(
        prefix=f"{output_path.stem}.",
        suffix=".cutout.tmp",
        dir=output_path.parent,
        delete=False,
    )
    temp_path = Path(temp_handle.name)
    temp_handle.close()

    output_memmap = np.memmap(temp_path, mode="w+", dtype=dtype, shape=cutout_shape)
    output_memmap[first_out] = first_chunk

    for src_chunk, out_chunk in chunk_iter:
        chunk_data = np.asarray(hdu.section[src_chunk])
        if chunk_data.size == 0:
            continue

        output_memmap[out_chunk] = chunk_data
        min_value = min(min_value, np.nanmin(chunk_data))
        max_value = max(max_value, np.nanmax(chunk_data))

    output_memmap.flush()

    header = update_header_for_cutout(hdu.header, source_slices, source_shape, cutout_shape)
    fits.writeto(output_path, data=output_memmap, header=header, overwrite=overwrite)

    del output_memmap
    temp_path.unlink(missing_ok=True)

    total_bytes = int(np.prod(cutout_shape, dtype=np.int64)) * np.dtype(dtype).itemsize
    total_mb = total_bytes / (1024 * 1024)
    stats = f"Data range: min={min_value}, max={max_value}"
    return cutout_shape, dtype, total_mb, stats


def format_stats(data: np.ndarray) -> str:
    """Return a compact min/max summary for the fetched cutout."""
    try:
        min_value = np.nanmin(data)
        max_value = np.nanmax(data)
    except (TypeError, ValueError):
        return "Data range: unavailable"

    return f"Data range: min={min_value}, max={max_value}"


def run_astropy_cutout(
    source: str,
    percentage: float,
    position: str = "start",
    endpoint_url: str | None = None,
    include_frequency: bool = False,
    output_path: str | None = None,
    chunk_size: int = 16,
    overwrite_output: bool = False,
    fsspec_block_size: int | None = None,
    fsspec_cache_type: str | None = None,
) -> int:
    """Fetch a FITS cutout from local file or remote storage using Astropy."""
    position = position.lower()
    if position not in {"start", "middle", "end"}:
        raise ValueError(
            f"Position must be one of 'start', 'middle', or 'end', got '{position}'"
        )

    remote_source = is_remote_source(source)
    fsspec_kwargs = (
        build_fsspec_kwargs(
            endpoint_url=endpoint_url,
            block_size=fsspec_block_size,
            cache_type=fsspec_cache_type,
        )
        if remote_source
        else None
    )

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

        if output_path:
            print(f"Streaming cutout to FITS: {output_path}")
            print(f"Chunk size along streamed axis: {chunk_size}")
            result_shape, result_dtype, size_mb, stats = stream_cutout_to_fits(
                hdu=hdu,
                source_slices=slices,
                output_path=Path(output_path),
                chunk_size=chunk_size,
                overwrite=overwrite_output,
            )
        else:
            data = np.asarray(hdu.section[slices])
            if data.size == 0:
                raise RuntimeError("Cutout produced an empty result.")

            result_shape = data.shape
            result_dtype = data.dtype
            size_mb = data.nbytes / (1024 * 1024)
            stats = format_stats(data)

    elapsed_time = time.time() - overall_start
    throughput = size_mb / elapsed_time if elapsed_time > 0 else float("inf")

    print("Cutout fetched successfully!")
    print(f"Elapsed time: {elapsed_time:.3f} seconds ({elapsed_time / 60:.3f} minutes)")
    print(f"Result shape: {result_shape}")
    print(f"Result dtype: {result_dtype}")
    print(f"Result size: {size_mb:.3f} MB")
    print(f"Throughput: {throughput:.3f} MB/s")
    print(stats)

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
        default=None,
        help="Optional output FITS path; when set, writes cutout section-by-section to disk",
    )
    parser.add_argument(
        "--chunk-size",
        type=int,
        default=16,
        help="Chunk size along streamed axis when using --output (default: 16)",
    )
    parser.add_argument(
        "--overwrite-output",
        action="store_true",
        help="Overwrite existing output file when used with --output",
    )
    parser.add_argument(
        "--fsspec-block-size",
        type=int,
        default=None,
        help="Optional fsspec block_size for remote reads (for example 1000000)",
    )
    parser.add_argument(
        "--fsspec-cache-type",
        default=None,
        choices=["bytes", "readahead", "none", "mmap"],
        help="Optional fsspec cache_type for remote reads",
    )

    args = parser.parse_args()

    try:
        return run_astropy_cutout(
            source=args.source,
            percentage=args.percentage,
            position=args.position,
            endpoint_url=args.endpoint_url,
            include_frequency=args.include_frequency,
            output_path=args.output,
            chunk_size=args.chunk_size,
            overwrite_output=args.overwrite_output,
            fsspec_block_size=args.fsspec_block_size,
            fsspec_cache_type=args.fsspec_cache_type,
        )
    except Exception as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())