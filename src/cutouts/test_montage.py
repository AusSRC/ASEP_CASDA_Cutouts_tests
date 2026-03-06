#!/usr/bin/env python
"""
Test script for Montage mSubCube functionality.

This script tests the mSubCube C process from the Montage package,
which creates a cutout from a FITS image file.

Usage:
    python test_montage.py <input_file> <output_file>
"""

import argparse
import subprocess
import sys
from pathlib import Path


def test_montage_subcube(input_file: str, output_file: str) -> int:
    """
    Test the mSubCube process by creating a cutout of an input FITS file.

    Args:
        input_file: Path to the input FITS file
        output_file: Path to the output FITS file

    Returns:
        Exit code from mSubCube process (0 for success)

    Raises:
        FileNotFoundError: If input file does not exist
        RuntimeError: If mSubCube process fails
    """
    input_path = Path(input_file)
    output_path = Path(output_file)

    # Verify input file exists
    if not input_path.exists():
        raise FileNotFoundError(f"Input file not found: {input_file}")

    print(f"Testing mSubCube with input: {input_file}")
    print(f"Output file will be: {output_file}")

    # Call mSubCube to create a cutout
    # mSubCube takes the input file, output file, and cutout parameters
    # Using default/simple parameters for testing
    cmd = [
        "mSubCube",
        "-p", # Use the Pixel Mode
        str(input_path),
        str(output_path),
        "1", "1", "1000", "1000" # xStartPixel, yStartPixel, xPix Size, yPix Size
    ]

    try:
        print(f"Running command: {' '.join(cmd)}")
        result = subprocess.run(cmd, check=True, capture_output=True, text=True)
        print("mSubCube executed successfully!")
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

    args = parser.parse_args()

    try:
        exit_code = test_montage_subcube(args.input_file, args.output_file)
        print(f"\nTest completed successfully (exit code: {exit_code})")
        return 0
    except Exception as e:
        print(f"Error: {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
