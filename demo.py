"""Check the extracted quantum-well modes against an independent reference.

The wavefunctions in data/extracted_modes.npz were extracted with the SO-QFT
framework. This script solves the same Hamiltonian classically by finite
differences, compares the two, and draws one figure per well.

Run:  python demo.py
"""
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import eigh_tridiagonal

HERE = Path(__file__).resolve().parent
HBAR = 1.054571817e-34      # J s
M_E = 9.1093837015e-31      # kg
EV = 1.602176634e-19        # J
M_EFF = 0.067               # effective mass, in units of the electron mass

# name -> (grid key, array prefix, title, table in the paper)
WELLS = {
    "square": ("x_nm_square", "sq", "Finite square well", 3),
    "symmetric": ("x_nm_sym", "sym", "Symmetric double well", 4),
    "asymmetric": ("x_nm_asym", "asy", "Asymmetric double well", 5),
}


def load_well(name):
    """Return grid (nm), potential (eV), extracted states and their energies (eV)."""
    grid, prefix, _, _ = WELLS[name]
    with np.load(HERE / "data" / "extracted_modes.npz") as d:
        return d[grid], d[f"{prefix}_V"], d[f"{prefix}_psi"], d[f"{prefix}_E"]


def reference_states(x_nm, v_ev, n_states=8):
    """Lowest bound states of -hbar^2/2m d2/dx2 + V by second-order finite differences."""
    dx = (x_nm[1] - x_nm[0]) * 1e-9
    t = HBAR**2 / (2 * M_EFF * M_E * dx**2) / EV
    energies, vectors = eigh_tridiagonal(
        2 * t + v_ev, np.full(len(x_nm) - 1, -t), select="i", select_range=(0, n_states - 1)
    )
    return energies, vectors.T


def fidelity(a, b):
    """|<a|b>|^2 for normalised states."""
    return abs(np.vdot(a / np.linalg.norm(a), b / np.linalg.norm(b))) ** 2


def compare(name):
    """Match each extracted state to its closest reference state."""
    x, v, states, energies = load_well(name)
    e_ref, ref = reference_states(x, v)
    rows = []
    for psi, e in zip(states, energies):
        f = [fidelity(r, psi) for r in ref]
        k = int(np.argmax(f))
        rows.append({"mode": k, "E_eV": float(e), "E_ref_eV": float(e_ref[k]),
                     "deviation_percent": float(100 * (e / e_ref[k] - 1)), "fidelity": float(f[k])})
    return rows


def print_table(name, rows):
    _, _, title, table = WELLS[name]
    print(f"\n{title} (Table {table})")
    print(f"{'mode':>4} {'E (eV)':>10} {'E_ref (eV)':>11} {'dev. (%)':>9} {'fidelity':>9}")
    for r in rows:
        print(f"{r['mode']:>4} {r['E_eV']:>10.6f} {r['E_ref_eV']:>11.6f} "
              f"{r['deviation_percent']:>9.2f} {r['fidelity']:>9.4f}")


def plot(name, ax=None):
    """Potential with each extracted density (solid) and its reference (dashed)."""
    x, v, states, energies = load_well(name)
    _, ref = reference_states(x, v)
    ax = ax or plt.subplots(figsize=(6.4, 4))[1]
    ax.plot(x, v, color="0.65", lw=1.5)
    span = energies.max() - energies.min()
    scale, y_label = 0.2 * span, -np.inf
    for i, (psi, e) in enumerate(zip(states, energies)):
        k = int(np.argmax([fidelity(r, psi) for r in ref]))
        p, q = abs(psi) ** 2, abs(ref[k]) ** 2
        ax.plot(x, e + scale * p / p.max(), color=f"C{i}", lw=1.8)
        ax.plot(x, e + scale * q / q.max(), color="k", lw=0.9, ls="--")
        y_label = max(e, y_label + 0.09 * span)     # keep labels of close levels apart
        ax.annotate(f"{k}: {e:.4f} eV", (x[-1], y_label), xytext=(6, 0), textcoords="offset points",
                    color=f"C{i}", fontsize=8, va="center", annotation_clip=False)
    ax.set(xlabel="Position (nm)", ylabel="Energy (eV)", title=WELLS[name][2],
           xlim=(x[0], x[-1]), ylim=(-0.01, energies.max() + 1.3 * scale))
    ax.spines[["top", "right"]].set_visible(False)
    return ax


def check(name, rows, tol=1e-6):
    """Raise if the recomputed values differ from those behind the published tables."""
    published = json.loads((HERE / "data" / "published_values.json").read_text())[name]
    for r, p in zip(rows, published, strict=True):
        assert r["mode"] == p["mode"]
        for key in ("E_eV", "E_ref_eV", "fidelity"):
            assert abs(r[key] - p[key]) < tol, (name, r["mode"], key, r[key], p[key])


if __name__ == "__main__":
    plt.switch_backend("Agg")
    (HERE / "figures").mkdir(exist_ok=True)
    for well in WELLS:
        table = compare(well)
        print_table(well, table)
        check(well, table)
        plot(well).figure.savefig(HERE / "figures" / f"{well}.png", dpi=160, bbox_inches="tight")
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.2))
    for well, axis in zip(WELLS, axes):
        plot(well, axis)
    fig.tight_layout()
    fig.savefig(HERE / "figures" / "overview.png", dpi=150)
    print("\nAll values agree with the published tables. Figures are in figures/.")
