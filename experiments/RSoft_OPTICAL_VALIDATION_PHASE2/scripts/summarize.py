"""Parse native RSoft arrays and produce local optical data and figures."""
import argparse
import csv
import json
import math
from pathlib import Path
import re

import numpy as np

from run_rsoft import ROOT, CORE, NCLAD, RADIUS, ALPHA_DB_CM, HEIGHTS, write_json

REFERENCE = {
    50: (.0888, .0055), 100: (.5158, .0117), 150: (.0032, .0014), 200: (.4855, .0139),
    250: (.0010, .0010), 300: (.3313, .0110), 350: (.2084, .0085), 400: (.0011, .0011),
    450: (.2913, .0106), 700: (.3005, .0111),
}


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
            writer = csv.DictWriter(stream, fieldnames=rows[0])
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


def mode_summary():
    rows = []
    for case, run in native_files("01_mode_analysis"):
        if not re.fullmatch(r"g[0-9.]+_p[0-9]+", case):
            continue
        for number, n, k in np.loadtxt(run / "out.nef", ndmin=2):
            m = int(number)
            x, y, s = field(run / f"out_sz.m{m:02}")
            area = (x[1]-x[0])*(y[1]-y[0])
            weights = s / s.sum()
            xm, ym = np.sum(weights*x[None]), np.sum(weights*y[:, None])
            core_x = np.clip((CORE/2 + (x[1]-x[0])/2 - np.abs(x))/(x[1]-x[0]), 0, 1)
            core_y = np.clip((CORE/2 + (y[1]-y[0])/2 - np.abs(y))/(y[1]-y[0]), 0, 1)
            rows.append(dict(source=case, vector_index=m, effective_index=n, imag_index=k,
                             guided_vs_cladding=n>NCLAD, integral_sz=s.sum()*area,
                             mfd_x_um=4*np.sqrt(np.sum(weights*(x[None]-xm)**2)),
                             mfd_y_um=4*np.sqrt(np.sum(weights*(y[:,None]-ym)**2)),
                             core_confinement_sz=float(core_y @ weights @ core_x),
                             path=run.relative_to(ROOT).as_posix()))
    csv_table(ROOT / "01_mode_analysis" / "femsim_modes.csv", rows)
    return rows


def monitors(run):
    with (run / "out.mon").open() as stream:
        meta = [stream.readline().split(":", 1)[1].split() for _ in range(5)]
        data = np.loadtxt(stream, ndmin=2)
    if not np.isfinite(data).all():
        raise ValueError(f"Non-finite monitor data in {run}")
    return meta, data


def loss(power):
    return -10*math.log10(power)


def summarize_propagation(folder):
    records = dict(native_files(folder))
    rows = []
    for case, run in records.items():
        parsed = re.fullmatch(r"h(\d+)_(arc|straight)_a([01])_(.+)", case)
        if not parsed:
            continue
        height, kind, atten, config = parsed.groups()
        h = int(height)
        meta, data = monitors(run)
        projected = "FILE_POWER" in meta[2]
        z, fundamental, total, phase0, odd_x, odd_y, phasex, phasey = data.T
        out = run / "along_path.csv"
        phase = np.stack((phase0, phasex, phasey))
        relative_x = np.where((odd_x > 1e-7) & projected, (phasex-phase0+180)%360-180, np.nan)
        relative_y = np.where((odd_y > 1e-7) & projected, (phasey-phase0+180)%360-180, np.nan)
        guided = fundamental + odd_x + odd_y if projected else np.full_like(fundamental, np.nan)
        theta = math.acos(1-h/(2*RADIUS)) if h else 0.0
        span = RADIUS * math.sin(theta)
        if kind == "arc":
            half_angle = np.arcsin(np.clip(np.minimum(z-100, 100+2*span-z)/RADIUS, 0, 1))
            s = np.where(z<=100+span, 100+RADIUS*half_angle, 100+2*RADIUS*theta-RADIUS*half_angle)
            s = np.where(z<100, z, np.where(z>100+2*span, z+2*(RADIUS*theta-span), s))
        else:
            s = z
        amplitude = np.sqrt(np.maximum(0,np.stack((fundamental,odd_x,odd_y)))) * np.exp(
            1j*np.deg2rad(phase)) if projected else np.full_like(phase, np.nan)
        np.savetxt(out, np.column_stack((z, s, fundamental, odd_x, odd_y, guided, total, phase.T,
                                        relative_x, relative_y, amplitude.real.T, amplitude.imag.T)),
                   delimiter=",", comments="",
                   header=("z_um,s_um,p00,p_odd_x,p_odd_y,p_guided,p_window,phase0_raw,phase_x_raw,"
                           "phase_y_raw,relative_x_deg,relative_y_deg,a00_re,ax_re,ay_re,a00_im,ax_im,ay_im"))
        control = records.get(f"h{h}_straight_a0_{config}")
        if control is None:
            continue
        _, ctrl = monitors(control)
        b = ctrl[-1]
        denom_guided = b[[1,4,5]].sum()
        length_suffix = re.search(r"_l(\d+)$",config)
        physical_length = 200 + 2*RADIUS*theta if h else int(length_suffix[1]) if length_suffix else 1000
        material = ALPHA_DB_CM*physical_length/10000
        extra = loss(fundamental[-1]/b[1])
        guided_extra = loss(guided[-1]/denom_guided) if projected else None
        historic = REFERENCE.get(h, (None, None))
        rows.append(dict(case=case, rise_um=h if kind == "arc" else 0, geometry=kind,
                         config=config, alpha_enabled=int(atten), projected_basis=projected,
                         physical_length_um=physical_length, sampled_final_z_um=z[-1],
                         t00=fundamental[-1], t_odd_x=odd_x[-1] if projected else None,
                         t_odd_y=odd_y[-1] if projected else None,
                         t_guided=guided[-1] if projected else None, t_window=total[-1],
                         p_nonmodal_in_window=total[-1]-guided[-1] if projected else None,
                         p_missing_from_window=1-total[-1],
                         l00_raw_db=loss(fundamental[-1]),
                         lguided_raw_db=loss(guided[-1]) if projected else None,
                         l00_vs_lossless_control_db=extra,
                         lguided_vs_lossless_control_db=guided_extra,
                         nominal_alpha_db=material,
                         l00_extra_db=extra-(material if int(atten) else 0),
                         lguided_extra_db=(guided_extra-(material if int(atten) else 0)
                                           if projected else None),
                         l00_total_model_db=extra+(material if not int(atten) else 0),
                         lguided_total_model_db=(guided_extra+(material if not int(atten) else 0)
                                                 if projected else None),
                         historic_l00_db=historic[0] if kind == "arc" else None,
                         historic_lguided_db=historic[1] if kind == "arc" else None,
                         path=run.relative_to(ROOT).as_posix()))
    csv_table(ROOT/folder/"transmission.csv", rows)
    return rows


def plot_modes(run):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    x, y, modes, indices = modal_basis(run)
    fig, ax = plt.subplots(1, 3, figsize=(10, 3.7), layout="constrained")
    for i, f in enumerate(modes):
        display = ax[i].imshow(abs(f)**2, extent=[x[0], x[-1], y[0], y[-1]], origin="lower",
                               cmap="magma")
        ax[i].set(xlim=(-16, 16), ylim=(-16, 16), xlabel="x (µm)", ylabel="y (µm)",
                  title=f"{['Fundamental','Odd x','Odd y'][i]}\n$n_{{eff}}$ = {indices[i]:.8f}")
        fig.colorbar(display, ax=ax[i], shrink=.77, label="Normalized |Ey|²")
    fig.savefig(ROOT/"figures"/"femsim_7um_spatial_modes.png", dpi=250)
    fig.savefig(ROOT/"figures"/"femsim_7um_spatial_modes.pdf")
    plt.close(fig)
    tail_rows=[]
    fig,ax=plt.subplots(figsize=(7.5,4.4),layout="constrained")
    for i,f in enumerate(modes):
        intensity=abs(f)**2
        line=intensity.max(axis=0)/intensity.max()
        ax.semilogy(x,np.maximum(line,1e-15),label=["Fundamental","Odd x","Odd y"][i])
        for xx,q in zip(x,line):
            tail_rows.append(dict(mode=i,x_um=xx,exterior_of_core_x=abs(xx)>CORE/2,
                                  max_over_y_normalized_ey_intensity=q))
    ax.axvspan(-CORE/2,CORE/2,color="grey",alpha=.12)
    ax.set(xlim=(0,24),ylim=(1e-9,1.2),xlabel="Center-relative x (µm)",
           ylabel="Transverse intensity envelope, max over y",
           title="FemSIM transverse field tail")
    ax.grid(alpha=.2)
    ax.legend()
    fig.savefig(ROOT/"figures"/"femsim_7um_evanescent_tail.png",dpi=250)
    plt.close(fig)
    csv_table(ROOT/"01_mode_analysis"/"evanescent_tail.csv",tail_rows)
    grid = np.stack(modes)
    d_area = (x[1]-x[0])*(y[1]-y[0])
    gram = grid.reshape(len(modes), -1).conj() @ grid.reshape(len(modes), -1).T * d_area
    write_json(ROOT/"01_mode_analysis"/"weak_guidance_basis.json",
               {"source": run.relative_to(ROOT).as_posix(), "gram": gram.real.tolist(),
                "neff": indices, "max_abs_gram_error": float(np.max(abs(gram-np.eye(len(modes)))))})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    mode_summary()
    modes = dict(native_files("01_mode_analysis"))
    if "g0.25_p24" in modes:
        plot_modes(modes["g0.25_p24"])
    for folder in ("02_propagation_loss", "05_s_bend_loss"):
        summarize_propagation(folder)


if __name__ == "__main__":
    main()
