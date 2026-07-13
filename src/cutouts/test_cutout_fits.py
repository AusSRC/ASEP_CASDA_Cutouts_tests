#!/usr/bin/env python3
"""
RunCutout-fits-percent.py
=======

Percent-driven runner for cutout-fits.

Given a target percentage and location (start/middle/end), this script computes a
subcube target from the input FITS cube dimensions, converts that target to
RA/DEC/radius and frequency bounds, then calls the cutout-fits CLI.
"""

from __future__ import annotations

import argparse
import math
import shlex
import subprocess
import time
from dataclasses import dataclass
from pathlib import Path
from urllib.parse import urlparse

from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales


EDGE_MARGIN_PIX = 1


@dataclass(frozen=True)
class FssSpec:
    anon: bool = True
    client_kwargs: dict[str, str] | None = None

@dataclass(frozen=True)
class AxisWindow:
    """Half-open pixel interval [start, stop) along one axis."""

    start: int
    stop: int

    @property
    def width(self) -> int:
        return self.stop - self.start


@dataclass(frozen=True)
class CutoutPlan:
    """Computed values needed to call cutout-fits.

    Spatial center/radius are sky parameters for the CLI. Pixel windows/scales are
    retained for diagnostics and achieved-percentage reporting.
    """

    ra_deg: float
    dec_deg: float
    radius_arcmin: float
    x_center_pix: float
    y_center_pix: float
    freq_start_hz: float
    freq_end_hz: float
    x_window: AxisWindow
    y_window: AxisWindow
    f_window: AxisWindow
    x_scale_arcmin: float
    y_scale_arcmin: float
    total_spatial_x: int
    total_spatial_y: int
    total_freq: int


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Build a percentage-based subcube plan and run cutout-fits."
        )
    )
    parser.add_argument("infile", help="Path to input FITS cube")
    parser.add_argument("outfile", help="Path to output cutout FITS file")
    parser.add_argument(
        "percent",
        type=float,
        help="Target percentage of total cube volume (0 < percent <= 100)",
    )
    parser.add_argument(
        "--position",
        choices=["start", "middle", "end"],
        default="start",
        help="Cutout placement along each axis (default: start)",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print computed values and command, but do not execute cutout-fits",
    )
    return parser.parse_args()


def make_window(total: int, frac: float, position: str, edge_margin: int = 0) -> AxisWindow:
    """Build a positioned integer window from a fractional axis size.

    The returned window is kept at least `edge_margin` pixels away from both
    ends of the axis.
    """

    max_width = total - (2 * edge_margin)
    if max_width < 1:
        raise ValueError(
            f"Axis length {total} is too small for edge margin {edge_margin}"
        )

    width = max(1, min(max_width, int(round(total * frac))))

    if position == "start":
        start = edge_margin
    elif position == "middle":
        start = edge_margin + (max_width - width) // 2
    else:
        start = total - edge_margin - width

    stop = start + width
    return AxisWindow(start=start, stop=stop)


def is_remote_path(path: str) -> bool:
    scheme = urlparse(path).scheme.lower()
    return scheme in {"http", "https", "s3", "gs"}


def compute_cutout_plan(infile: str, percent: float, position: str) -> CutoutPlan:
    """Translate percentage+position into sky center/radius and freq bounds.

    `percent` is a volume target over x, y, and frequency. `position` controls
    where the cutout is placed on each axis: start, middle, or end.
    """

    if percent <= 0.0 or percent > 100.0:
        raise ValueError("percent must be in the range (0, 100]")

    volume_frac = percent / 100.0
    # Use one per-axis factor so x*y*f approximately matches the target volume.
    axis_frac = volume_frac ** (1.0 / 3.0)

    open_kwargs: dict[str, object] = {"lazy_load_hdus": True}
    if is_remote_path(infile):
        scheme = urlparse(infile).scheme.lower()
        fsspec_kwargs: dict[str, object] = FssSpec(True).__dict__ if scheme == "s3" else {}
        open_kwargs.update({"use_fsspec": True, "fsspec_kwargs": fsspec_kwargs, "cache": False})
    else:
        open_kwargs.update({"memmap": True})

    with fits.open(infile, **open_kwargs) as hdul:
        header = hdul[0].header
        wcs = WCS(header)
        if not wcs.has_celestial:
            raise ValueError("No celestial WCS found in extension 0")
        if not wcs.has_spectral:
            raise ValueError("No spectral WCS found in extension 0")

        celestial = wcs.celestial
        spectral = wcs.spectral

        if celestial.pixel_shape is None:
            raise ValueError("Unable to determine spatial pixel shape from WCS")

        nx = int(celestial.pixel_shape[0])
        ny = int(celestial.pixel_shape[1])

        spectral_shape = spectral.array_shape
        if spectral_shape is None or len(spectral_shape) == 0:
            raise ValueError("Unable to determine spectral axis length from WCS")
        nfreq = int(spectral_shape[0])

        x_window = make_window(nx, axis_frac, position, edge_margin=EDGE_MARGIN_PIX)
        y_window = make_window(ny, axis_frac, position, edge_margin=EDGE_MARGIN_PIX)
        f_window = make_window(nfreq, axis_frac, position, edge_margin=EDGE_MARGIN_PIX)

        scales_deg_per_pix = proj_plane_pixel_scales(celestial)
        x_scale_arcmin = float(scales_deg_per_pix[0] * 60.0)
        y_scale_arcmin = float(scales_deg_per_pix[1] * 60.0)
        mean_scale_arcmin = (abs(x_scale_arcmin) + abs(y_scale_arcmin)) / 2.0
        if mean_scale_arcmin <= 0.0:
            raise ValueError("Invalid celestial pixel scale; cannot compute radius")

        # cutout-fits accepts one angular radius. Use a square with equivalent
        # area to the requested x/y pixel rectangle.
        spatial_width_pix = math.sqrt(float(x_window.width) * float(y_window.width))
        radius_arcmin = 0.5 * spatial_width_pix * mean_scale_arcmin

        x_scale_abs = abs(x_scale_arcmin)
        y_scale_abs = abs(y_scale_arcmin)
        if x_scale_abs <= 0.0 or y_scale_abs <= 0.0:
            raise ValueError("Invalid celestial pixel scale; cannot compute bounded center")

        x_half_side_pix = radius_arcmin / x_scale_abs
        y_half_side_pix = radius_arcmin / y_scale_abs

        # Feasible center range that keeps the square inside image bounds with
        # one-pixel clearance from each edge.
        x_min_center = EDGE_MARGIN_PIX + x_half_side_pix
        x_max_center = (nx - 1 - EDGE_MARGIN_PIX) - x_half_side_pix
        y_min_center = EDGE_MARGIN_PIX + y_half_side_pix
        y_max_center = (ny - 1 - EDGE_MARGIN_PIX) - y_half_side_pix

        if x_min_center > x_max_center or y_min_center > y_max_center:
            raise ValueError(
                "Requested percent is too large for square RA/DEC/radius cutout within input bounds"
            )

        # Select one center directly from the feasible range.
        if position == "start":
            x_center = x_min_center
            y_center = y_min_center
        elif position == "middle":
            x_center = (x_min_center + x_max_center) / 2.0
            y_center = (y_min_center + y_max_center) / 2.0
        else:
            x_center = x_max_center
            y_center = y_max_center

        ra_deg, dec_deg = celestial.pixel_to_world_values(x_center, y_center)

        freq_start_hz = float(spectral.array_index_to_world_values(f_window.start))
        freq_end_idx = max(f_window.start, f_window.stop - 1)
        freq_end_hz = float(spectral.array_index_to_world_values(freq_end_idx))

    return CutoutPlan(
        ra_deg=float(ra_deg),
        dec_deg=float(dec_deg),
        radius_arcmin=float(radius_arcmin),
        x_center_pix=float(x_center),
        y_center_pix=float(y_center),
        freq_start_hz=freq_start_hz,
        freq_end_hz=freq_end_hz,
        x_window=x_window,
        y_window=y_window,
        f_window=f_window,
        x_scale_arcmin=x_scale_arcmin,
        y_scale_arcmin=y_scale_arcmin,
        total_spatial_x=nx,
        total_spatial_y=ny,
        total_freq=nfreq,
    )


def build_cutout_cmd(args: argparse.Namespace, plan: CutoutPlan) -> list[str]:
    cmd = ["cutout-fits", "-v"]

    cmd.extend(
        [
            args.infile,
            args.outfile,
            f"{plan.ra_deg:.10f}",
            f"{plan.dec_deg:.10f}",
            f"{plan.radius_arcmin:.10f}",
            "--freq-start",
            str(plan.freq_start_hz),
            "--freq-end",
            str(plan.freq_end_hz),
        ]
    )
    return cmd


def main() -> int:
    args = parse_args()

    output_path = Path(args.outfile)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    print("Starting percent-to-cutout run")
    print(f"Input file: {args.infile}")
    print(f"Output file: {args.outfile}")
    print(f"Requested volume percent: {args.percent:.3f}")
    print(f"Requested position: {args.position}")
    if is_remote_path(args.infile):
        print("Remote input detected: using fits.open(use_fsspec=True, lazy_load_hdus=True, cache=False)")
    else:
        print("Local input detected: using fits.open(memmap=True, lazy_load_hdus=True)")

    plan_start = time.perf_counter()
    plan = compute_cutout_plan(
        infile=args.infile,
        percent=args.percent,
        position=args.position,
    )
    plan_end = time.perf_counter()

    target_fraction = args.percent / 100.0
    achieved_fraction = (
        (plan.x_window.width / plan.total_spatial_x)
        * (plan.y_window.width / plan.total_spatial_y)
        * (plan.f_window.width / plan.total_freq)
    )

    print(f"Spatial window x: [{plan.x_window.start}, {plan.x_window.stop}) of {plan.total_spatial_x}")
    print(f"Spatial window y: [{plan.y_window.start}, {plan.y_window.stop}) of {plan.total_spatial_y}")
    print(f"Frequency window: [{plan.f_window.start}, {plan.f_window.stop}) of {plan.total_freq}")
    print(
        "Target volume fraction: "
        f"{target_fraction:.6f} "
        "Achieved fraction from integer slicing: "
        f"{achieved_fraction:.6f}"
    )
    print(f"Computed sky center: RA={plan.ra_deg:.10f} deg DEC={plan.dec_deg:.10f} deg")
    print(
        "Selected pixel center: "
        f"x={plan.x_center_pix:.6f} "
        f"y={plan.y_center_pix:.6f}"
    )
    print(
        "Pixel scales: "
        f"x={plan.x_scale_arcmin:.8f} arcmin/pix "
        f"y={plan.y_scale_arcmin:.8f} arcmin/pix"
    )
    print(f"Computed sky radius: {plan.radius_arcmin:.10f} arcmin")
    print(f"Computed frequency bounds: {plan.freq_start_hz:.6f} Hz to {plan.freq_end_hz:.6f} Hz")
    print(f"Plan computation took {plan_end - plan_start:.3f} s")

    cmd = build_cutout_cmd(args, plan)
    print(f"CLI command: {shlex.join(cmd)}")

    if args.dry_run:
        print("Dry-run enabled; skipping cutout-fits execution")
        return 0

    run_start = time.perf_counter()
    subprocess.run(cmd, check=True)
    run_end = time.perf_counter()

    print(f"cutout-fits runtime: {run_end - run_start:.3f} s")
    print(f"Total elapsed time: {run_end - plan_start:.3f} s")
    print("Completed successfully")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
