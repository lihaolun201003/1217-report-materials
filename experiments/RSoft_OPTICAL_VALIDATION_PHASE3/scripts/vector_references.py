"""Build power-orthonormal RSoft test fields from the six verified FemSIM modes."""
import io
import math

import numpy as np

from convergence_runs import ROOT
from run_rsoft import digest, write_json

COMPONENTS = ("ex","ey","ez","hx","hy","hz")


def gram(fields, area):
    p = area * (fields[:, 0] @ fields[:, 4].conj().T -
                fields[:, 1] @ fields[:, 3].conj().T)
    return (p + p.conj().T) / 4


def build():
    source = ROOT/"00_baseline_audit"/"reference_fields"
    target = ROOT/"00_baseline_audit"/"orthogonal_reference_fields"
    target.mkdir(exist_ok=True)
    arrays, headers, hashes = [], {}, {}
    for mode in range(6):
        m = []
        for component in COMPONENTS:
            p = source/f"mode_{component}.m{mode:02d}"
            with p.open() as f:
                header = "".join(f.readline() for _ in range(4))
                data = np.loadtxt(f)
            headers[mode,component] = header
            kind = header.splitlines()[2].split()[4]
            if kind not in {"OUTPUT_REAL_3D","OUTPUT_IMAG_3D"}:
                raise ValueError(f"Unhandled FemSIM data format: {kind}")
            factor = 1j if "IMAG" in kind else 1
            m.append(data.ravel() * factor)
            hashes[p.name] = digest(p)
        arrays.append(m)
    arrays=np.asarray(arrays)
    nx, lo, hi = headers[0,"ex"].splitlines()[2].split()[:3]
    ny, ly, hy = headers[0,"ex"].splitlines()[3].split()[:3]
    dx=(float(hi)-float(lo))/(int(nx)-1)
    dy=(float(hy)-float(ly))/(int(ny)-1)
    area=dx*dy
    matrix=gram(arrays,area)
    if np.max(abs(matrix.imag))>1e-11:
        raise ValueError("Phase-aligned native reference fields must have a real flux Gram matrix")
    norms=np.sqrt(np.diag(matrix).real)
    arrays/=norms[:,None,None]
    data_gram=gram(arrays,area).real
    eigenvalues, eigenvectors=np.linalg.eigh(data_gram)
    if eigenvalues[0] < .9:
        raise ValueError("Selected vector modes are not independent")
    whiten=(eigenvectors/np.sqrt(eigenvalues))@eigenvectors.T
    clean=(whiten@arrays.reshape(6,-1)).reshape(arrays.shape)
    computed=gram(clean,area)
    error=float(np.max(abs(computed-np.eye(6))))
    if error>1e-10:
        raise ValueError("Incorrect power normalization")
    for mode in range(6):
        for i,component in enumerate(COMPONENTS):
            header = headers[mode,component]
            values = clean[mode,i,:].reshape(int(nx),int(ny))
            with (target/f"mode_{component}.m{mode:02d}").open("w",encoding="ascii",newline="\n") as f:
                f.write(header)
                np.savetxt(f,values.imag if "OUTPUT_IMAG" in header else values.real,fmt="%.10e")
    write_json(ROOT/"01_fullwave_solver_audit"/"vector_basis_power_gram.json",
               dict(source_native_hashes=hashes,normalized_native_flux_gram=data_gram.tolist(),
                    max_native_offdiagonal=float(np.max(abs(data_gram-np.eye(6)))),
                    unit_flux_basis_error=error, flux_eigenvalues=eigenvalues.tolist(),
                    method="Lowdin symmetric orthogonalization of transverse Poynting form; RSoft input references"))


if __name__=="__main__":
    build()

