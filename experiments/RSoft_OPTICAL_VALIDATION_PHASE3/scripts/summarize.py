"""Load native RSoft output and write result tables."""
import csv
import json
import math
import numpy as np
from run_rsoft import ROOT,NCLAD


def native_files(folder):
    base = ROOT / folder
    selected = {}
    for success in base.glob("*/*/success.json"):
        run = success.parent / json.loads(success.read_text(encoding="utf-8"))["attempt"]
        label = success.parent.parent.name
        if label not in selected or run.name > selected[label].name:
            selected[label] = run
    yield from sorted(selected.items())


def field(path):
    with path.open() as stream:
        stream.readline()
        stream.readline()
        nx, xmin, xmax, _, kind, *_ = stream.readline().split()
        ny, ymin, ymax, *_ = stream.readline().split()
        nx, ny = int(nx), int(ny)
        x = np.linspace(float(xmin), float(xmax), nx)
        y = np.linspace(float(ymin), float(ymax), ny)
        data = np.loadtxt(stream).reshape(nx, ny, -1).transpose(1, 0, 2)
    if "REAL_IMAG" in kind:
        values = data[..., 0] + 1j * data[..., 1]
    elif "AMP_PHASE" in kind:
        values = data[..., 0] * np.exp(1j * np.deg2rad(data[..., 1]))
    else:
        values = data[..., 0]
    return x, y, values


def csv_table(path, rows):
    if rows:
        with path.open("w", encoding="utf-8-sig", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(dict.fromkeys(key for row in rows for key in row)))
            writer.writeheader()
            writer.writerows(rows)


def modal_basis(run):
    """Same-polarization weak-guidance basis from FemSIM's dominant E_y component."""
    neff = np.loadtxt(run / "out.nef", ndmin=2)
    axes, candidates = None, []
    for number, n, _ in neff:
        if n <= NCLAD:
            continue
        number = int(number)
        x, y, ey = field(run / f"out_ey.m{number:02}")
        _, _, ex = field(run / f"out_ex.m{number:02}")
        axes = x, y
        fraction = np.linalg.norm(ey)**2 / (np.linalg.norm(ey)**2 + np.linalg.norm(ex)**2)
        candidates.append((n, ey, fraction))
    if axes is None:
        raise ValueError(f"No guided modes in {run}")
    x, y = axes
    if len(candidates) < 6:
        raise ValueError("Expected three spatial families plus their polarization partners")
    parity = [(1, 1), (-1, 1), (1, -1)]
    modes, info = [], []
    for m, (sx, sy) in enumerate(parity):
        trial = candidates[:2] if m == 0 else candidates[2:]
        eigenvalue, _, _, data = max(
            [(n, np.linalg.norm((f + sx*f[:, ::-1] + sy*f[::-1] + sx*sy*f[::-1, ::-1])/4),
              frac, (f + sx*f[:, ::-1] + sy*f[::-1] + sx*sy*f[::-1, ::-1])/4)
             for n, f, frac in trial], key=lambda a: a[1])
        delta_area = (x[1] - x[0]) * (y[1] - y[0])
        data /= math.sqrt(float(np.sum(abs(data)**2) * delta_area))
        modes.append(data)
        info.append(eigenvalue)
    return x, y, modes, info


def basis_inputs(run):
    x, y, modes, _ = modal_basis(run)
    files = {}
    for mode, f in enumerate(modes):
        header = (f"/rn,a,b/nx0/ls1\n/r,qa,qb\n"
                  f"{len(x)} {x[0]} {x[-1]} 0 OUTPUT_REAL_3D Wavelength=1.31\n"
                  f"{len(y)} {y[0]} {y[-1]}\n")
        files[f"basis{mode}.dat"] = (
            header + "\n".join(" ".join(f"{fval:.9e}" for fval in row) for row in f.T) + "\n"
        ).encode("ascii")
    return files


def monitors(run):
    with (run / "out.mon").open() as stream:
        meta = [stream.readline().split(":", 1)[1].split() for _ in range(5)]
        data = np.loadtxt(stream, ndmin=2)
    if not np.isfinite(data).all():
        raise ValueError(f"Non-finite monitor data in {run}")
    return meta, data
