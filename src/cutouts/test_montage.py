#!/usr/bin/env python
"""
Test script for Montage mSubCube functionality.

This script tests the mSubCube C process from the Montage package,
which creates a cutout from a FITS image file. The same percentage and
position are applied to the spatial axes (NAXIS1, NAXIS2) and, when
present, the detected spectral axis (from CTYPEi/NAXISi) via mSubCube's
matching -Di flag.

Usage:
    python test_montage.py <input_file> <output_file> <percentage> [--position {start,middle,end}]
"""

import argparse
import subprocess
import sys
import time
from pathlib import Path

from astropy.io import fits


def _find_spectral_axis_index(header: fits.Header) -> int | None:
    """Return the 1-based spectral axis index from FITS CTYPE keywords, if any."""
    naxis = int(header.get("NAXIS", 0) or 0)
    spectral_tokens = {
        "FREQ",
        "VRAD",
        "VOPT",
        "VELO",
        "AWAV",
        "WAVE",
        "WAVN",
        "ENER",
        "BETA",
    }

    for axis_idx in range(1, naxis + 1):
        ctype = str(header.get(f"CTYPE{axis_idx}", "")).upper()
        if any(token in ctype for token in spectral_tokens):
            return axis_idx
    return None


def test_montage_subcube(
    input_file: str,
    output_file: str,
    percentage: float,
    position: str = "start",
) -> int:
    """
    Test the mSubCube process by creating a cutout of an input FITS file.

    Args:
        input_file: Path to the input FITS file
        output_file: Path to the output FITS file
        percentage: Percentage of the input file to include in the cutout (0-100).
            Applied uniformly to spatial axes and, when present, the spectral axis.
        position: Where the cutout is taken from: start, middle, or end.
            Applied uniformly to all axes.

    Returns:
        Exit code from mSubCube process (0 for success)

    Raises:
        FileNotFoundError: If input file does not exist
        RuntimeError: If mSubCube process fails
        ValueError: If percentage is invalid, dimensions cannot be read,
            or position is invalid
    """
    input_path = Path(input_file)
    output_path = Path(output_file)

    # Verify input file exists
    if not input_path.exists():
        raise FileNotFoundError(f"Input file not found: {input_file}")

    # Validate percentage
    if not 0 < percentage <= 100:
        raise ValueError(f"Percentage must be between 0 and 100, got {percentage}")

    # Validate position
    position = position.lower()
    if position not in {"start", "middle", "end"}:
        raise ValueError(
            f"Position must be one of 'start', 'middle', or 'end', got '{position}'"
        )

    # Read only the header to get dimensions (not the full file)
    print(f"Reading FITS header from: {input_file}")
    with fits.open(input_path, memmap=True) as hdul:
        header = hdul[0].header
        # Get the dimensions from the header
        # NAXIS1 and NAXIS2 are used for the spatial pixel cutout in mSubCube -p mode.
        naxis1 = header.get("NAXIS1")
        naxis2 = header.get("NAXIS2")
        spectral_axis_index = _find_spectral_axis_index(header)
        spectral_axis_size = (
            header.get(f"NAXIS{spectral_axis_index}")
            if spectral_axis_index is not None
            else None
        )

    if naxis1 is None or naxis2 is None:
        raise ValueError(
            f"Could not read NAXIS1 ({naxis1}) or NAXIS2 ({naxis2}) from FITS header"
        )

    # Determine the number of axes to apply the percentage uniformly.
    # The percentage is applied to the total volume/area of the cube/image,
    # not to each dimension independently.
    num_axes = 2  # NAXIS1 and NAXIS2 always present
    if spectral_axis_size is not None:
        num_axes = 3

    # Calculate uniform scale factor across all axes.
    # For 2D: scale_factor^2 = percentage/100 => scale_factor = sqrt(percentage/100)
    # For 3D: scale_factor^3 = percentage/100 => scale_factor = cbrt(percentage/100)
    scale_factor = (percentage / 100.0) ** (1.0 / num_axes)

    # Calculate cutout dimensions based on percentage
    cutout_x = int(scale_factor * naxis1)
    cutout_y = int(scale_factor * naxis2)

    spectral_info = (
        f" x {spectral_axis_size} channels (axis {spectral_axis_index})"
        if spectral_axis_size is not None
        else ""
    )
    print(f"FITS file dimensions: {naxis1} x {naxis2} pixels{spectral_info}")
    print(
        f"Cutout percentage: {percentage}% of total "
        f"{'volume' if spectral_axis_size is not None else 'area'}"
    )
    print(f"Cutout dimensions: {cutout_x} x {cutout_y} pixels")
    print(f"Cutout position: {position}")
    print(f"Testing mSubCube with input: {input_file}")
    print(f"Output file will be: {output_file}")

    if position == "start":
        x_start = 1
        y_start = 1
    elif position == "end":
        x_start = naxis1 - cutout_x + 1
        y_start = naxis2 - cutout_y + 1
    else:  # middle
        x_start = (naxis1 - cutout_x) // 2 + 1
        y_start = (naxis2 - cutout_y) // 2 + 1

    print(f"Cutout starts at: ({x_start}, {y_start})")

    # Calculate spectral channel range when a spectral axis is detected.
    # mSubCube uses a different convention for this axis: -Di takes a
    # 1-indexed inclusive range string (e.g. "50:200") placed before the input
    # file in the command, rather than the start+size pixel mode used spatially.
    spectral_constraint = None
    if spectral_axis_size is not None:
        channel_count = max(1, int(scale_factor * spectral_axis_size))
        if position == "start":
            freq_start = 1
        elif position == "end":
            freq_start = spectral_axis_size - channel_count + 1
        else:  # middle
            freq_start = (spectral_axis_size - channel_count) // 2 + 1
        freq_end = freq_start + channel_count - 1
        spectral_constraint = f"{freq_start}:{freq_end}"
        print(
            "Spectral channels: "
            f"{spectral_axis_size} total on axis {spectral_axis_index}, "
            f"selecting {channel_count} ({spectral_constraint})"
        )

    # Call mSubCube to create a cutout.
    # Any -Di option must appear before the input file path in the command;
    # it uses a 1-indexed inclusive range string rather than the start+size
    # convention used for the spatial axes in pixel mode (-p).
    cmd = ["mSubCube", "-p"]
    if spectral_constraint is not None:
        cmd += [
            f"-D{spectral_axis_index}",
            spectral_constraint,
        ]  # Spectral range (1-indexed, inclusive)
    cmd += [
        str(input_path),
        str(output_path),
        str(x_start),  # xStartPixel
        str(y_start),  # yStartPixel
        str(cutout_x),  # xPixSize
        str(cutout_y),  # yPixSize
    ]

    try:
        print(f"Running command: {' '.join(cmd)}")
        start_time = time.time()
        result = subprocess.run(cmd, check=True, capture_output=True, text=True)
        end_time = time.time()
        elapsed_time = end_time - start_time
        
        print("mSubCube executed successfully!")
        print(f"Execution time: {elapsed_time:.3f} seconds ({elapsed_time/60:.3f} minutes)")
        print(f"Output:\n{result.stdout}")
        if result.stderr:
            print(f"Stderr:\n{result.stderr}")
        return result.returncode
    except FileNotFoundError:
        raise RuntimeError(
            "mSubCube command not found. Ensure Montage is installed in the container."
        )
    except subprocess.CalledProcessError as e:
        print(f"mSubCube failed with exit code {e.returncode}")
        print(f"Stdout:\n{e.stdout}")
        print(f"Stderr:\n{e.stderr}")
        raise RuntimeError(f"mSubCube failed: {e}")


def main():
    """Parse arguments and run the test."""
    parser = argparse.ArgumentParser(
        description="Test Montage mSubCube functionality for creating FITS cutouts"
    )
    parser.add_argument(
        "input_file",
        help="Path to the input FITS file",
    )
    parser.add_argument(
        "output_file",
        help="Path to the output FITS file (cutout)",
    )
    parser.add_argument(
        "percentage",
        type=float,
        help="Percentage of the input file to include in the cutout (0-100)",
    )
    parser.add_argument(
        "--position",
        choices=["start", "middle", "end"],
        default="start",
        help=(
            "Where to place the cutout in the source image: "
            "'start' (top-left), 'middle' (centered), or 'end' (bottom-right)."
        ),
    )

    args = parser.parse_args()

    try:
        exit_code = test_montage_subcube(
            args.input_file,
            args.output_file,
            args.percentage,
            args.position,
        )
        print(f"\nTest completed successfully (exit code: {exit_code})")
        return 0
    except Exception as e:
        print(f"Error: {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
