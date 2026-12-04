"""Audit scalar material samples on a common physical region, without RSoft execution."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import trapezoid
from scipy.interpolate import RegularGridInterpolator

from p3_prepare import digest, rotate

NCLAD = 1.5000
NCORE = 1.5065
CORE = 7.0
ROI_XZ = 10.0
ROI_Y = 5.0
PORT_DISTANCE = 12.0


def fraction(n):
    return (n**2 - NCLAD**2) / (NCORE**2 - NCLAD**2)


def axes_and_volumes(path):
    with np.load(path, allow_pickle=False) as data:
        axes = tuple(data[key] for key in "xyz")
        volumes = tuple(data[key] for key in ("pair_n", "straight_n", "cross_n"))
    for axis in axes:
        if (axis.ndim != 1 or axis.size < 3 or not np.all(np.isfinite(axis)) or
                np.any(np.diff(axis) <= 0)):
            raise ValueError("Material coordinate vectors must be finite, increasing and one-dimensional")
    for volume in volumes:
        if volume.shape != tuple(len(axis) for axis in axes) or not np.isfinite(volume).all():
            raise ValueError("Each material volume must be finite and have shape (nx, ny, nz)")
        if np.iscomplexobj(volume) or np.any(volume < NCLAD - 1e-6) or np.any(volume > NCORE + 1e-6):
            raise ValueError("Expected real index at the pinned material contrast")
    return axes, volumes


def region_weights(axis, low, high):
    mids = (axis[:-1] + axis[1:]) / 2
    edges = np.concatenate(([axis[0] - (mids[0] - axis[0])], mids,
                            [axis[-1] + (axis[-1] - mids[-1])]))
    if edges[0] > low or edges[-1] < high:
        raise ValueError("Material samples do not cover the fixed crossing region")
    return np.maximum(0, np.minimum(edges[1:], high) - np.maximum(edges[:-1], low))


def integrate(values, weights):
    return float(np.einsum("i,j,k,ijk->", *weights, values, optimize=True))


def section_metrics(axes, samples, yaw):
    interp = RegularGridInterpolator(axes, samples, bounds_error=True)
    u = np.linspace(-5, 5, 1001)
    v = np.linspace(-5, 5, 201)
    ux, _, uz = rotate((1, 0, 0), yaw)
    px, _, pz = rotate((0, 0, PORT_DISTANCE), yaw)
    uu, yy = np.meshgrid(u, v)
    coords = np.stack((px + uu * ux, yy, pz + uu * uz), axis=-1)
    section = interp(coords)
    centerline = section[len(v) // 2]
    above = np.flatnonzero(centerline >= .5)
    if not len(above) or above[0] == 0 or above[-1] == len(u) - 1:
        raise ValueError("Normal section does not contain a bounded core at half contrast")
    i, j = above[0], above[-1]
    low = np.interp(.5, centerline[i-1:i+1], u[i-1:i+1])
    high = np.interp(.5, centerline[j:j+2][::-1], u[j:j+2][::-1])
    return dict(normal_width_half_contrast_um=float(high - low),
                normal_width_equivalent_um=float(trapezoid(centerline, x=u)),
                normal_section_equivalent_area_um2=float(trapezoid(trapezoid(section, x=u), x=v)),
                section_center_xyz_um=(px, 0, pz), section_yaw_deg=yaw)


def metrics(axes, volumes, angle, yaw):
    if not 45 <= angle <= 90 or not 0 <= yaw <= 45:
        raise ValueError("The fixed crossing ROI is configured for the P3 anchor angles and yaw range")
    pair, straight, cross = (fraction(samples) for samples in volumes)
    weights = [region_weights(axis, -limit, limit)
               for axis, limit in zip(axes, (ROI_XZ, ROI_Y, ROI_XZ))]
    overlap = straight + cross - pair
    exact = CORE**3 / math.sin(math.radians(angle))
    return dict(
        union_equivalent_volume_um3=integrate(pair, weights),
        overlap_equivalent_volume_um3=integrate(overlap, weights),
        overlap_expected_um3=exact,
        overlap_error_um3=integrate(overlap, weights) - exact,
        overlap_negative_equivalent_um3=integrate(np.minimum(overlap, 0), weights),
        intermediate_contrast_sample_volume_um3=integrate((pair > 1e-6) & (pair < 1-1e-6), weights),
        straight=section_metrics(axes, straight, yaw),
        cross=section_metrics(axes, cross, yaw + angle),
    )


def synthetic(angle, yaw, grid, shift_x=0, shift_z=0):
    base = np.arange(-math.ceil(17 / grid), math.ceil(17 / grid) + 1) * grid
    vertical = np.arange(-math.ceil(6 / grid), math.ceil(6 / grid) + 1) * grid
    axes = (base + shift_x * grid, vertical, base + shift_z * grid)
    x, y, z = np.meshgrid(*axes, sparse=True, indexing="ij")
    profiles = []
    for tilt in (yaw, yaw + angle):
        nx, _, nz = rotate((1, 0, 0), tilt)
        profiles.append((abs(x*nx + z*nz) <= CORE/2) & (abs(y) <= CORE/2))
    mask = (profiles[0] | profiles[1], *profiles)
    return axes, tuple(np.where(m, NCORE, NCLAD) for m in mask)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--angle", type=float, required=True)
    parser.add_argument("--yaw", type=float, default=0)
    parser.add_argument("--grid", type=float, choices=(.24, .18), default=.24)
    parser.add_argument("--shift-x", type=float, choices=(0, .25, .5, .75), default=0)
    parser.add_argument("--shift-z", type=float, choices=(0, .25, .5, .75), default=0)
    parser.add_argument("--samples", type=Path, help="External NPZ with x,y,z,pair_n,straight_n,cross_n")
    parser.add_argument("--provenance", type=Path, help="JSON metadata for actual material export")
    args = parser.parse_args()
    if bool(args.samples) != bool(args.provenance):
        parser.error("Use --samples and --provenance together for actual exports")
    if args.samples:
        if args.shift_x or args.shift_z:
            parser.error("For actual exports, supply realized coordinates directly in --samples")
        metadata = json.loads(args.provenance.read_text(encoding="utf-8"))
        keys = ("description", "case_id", "exporter_version", "quantities", "raw_sha256")
        if (metadata.get("source") not in {"rsoft_cad_index", "fullwave_yee_material"}
                or not all(metadata.get(key) for key in keys)
                or metadata.get("samples_sha256") != digest(args.samples.read_bytes())):
            raise ValueError("Missing export provenance or sample hash mismatch")
        axes, data = axes_and_volumes(args.samples)
    else:
        metadata = {"source": "synthetic_cell_center_mask", "grid_um": args.grid,
                    "shift_cells": [args.shift_x, args.shift_z]}
        axes, data = synthetic(args.angle, args.yaw, args.grid, args.shift_x, args.shift_z)
    print(json.dumps(dict(angle_deg=args.angle, yaw_deg=args.yaw, provenance=metadata,
                          **metrics(axes, data, args.angle, args.yaw)), indent=2))


if __name__ == "__main__":
    main()
