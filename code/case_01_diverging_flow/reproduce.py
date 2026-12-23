"""运行 Fig. 2 的三条线路，并与 QCFluid 的参考场对照。"""
from pathlib import Path
import csv
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import numpy as np
from scipy.stats import gaussian_kde

ROOT = Path(__file__).resolve().parent
ENGINE = ROOT.parent / "qasm_flow"
REFERENCE = ROOT / "inputs"
TIMES = ("0", "pi_over_4", "pi_over_2")
TITLES = (r"$t=0$", r"$t=\pi/4$", r"$t=\pi/2$")
NAMES = ("density", "momentum_x", "momentum_y")
LABELS = (r"$\rho$", r"$J_x$", r"$J_y$")


def read_reference(path):
    with np.load(path) as fields:
        return dict(fields)


def simulate(t, sampled=False):
    circuit = ROOT / "qasm" / f"diverging_flow_t_{t}.qasm"
    kind = "sampled" if sampled else "fields"
    out = ROOT / "results" / f"{kind}_t_{t}.npz"
    options = ["--shots", "100000", "--seed", str(42 + TIMES.index(t))] if sampled else []
    subprocess.run([sys.executable, str(ENGINE / "run_flow.py"), str(circuit),
                    *options, "-o", str(out)], check=True)
    with np.load(out) as data:
        assert np.isclose(data["rho"].sum(), 1)
        return np.stack([data[key] for key in ("rho", "Jx", "Jy")])


def plot_fields(sim, exp, coords):
    fig, axes = plt.subplots(2, 3, figsize=(8, 5.1), layout="constrained",
                             sharex=True, sharey=True)
    dx = coords[1] - coords[0]
    bounds = [coords[0]-dx/2, coords[-1]+dx/2] * 2
    for i, source in enumerate((sim, exp)):
        for j, (rho, jx, jy) in enumerate(source):
            ax = axes[i, j]
            im = ax.imshow(rho, origin="lower", extent=bounds, cmap="Blues",
                           vmin=0, vmax=0.004)
            ax.streamplot(coords, coords, jx, jy, color=np.hypot(jx, jy),
                          cmap="Greys", norm=Normalize(0, .002), density=.7,
                          linewidth=.8, arrowsize=.7)
            if i == 0:
                ax.set_title(TITLES[j])
            else:
                ax.set_xlabel("$x$")
            if j == 0:
                ax.set_ylabel(("Simulator" if i == 0 else "Chip") + "\n$y$")
            ax.set_xticks([-np.pi, 0, np.pi], [r"$-\pi$", "0", r"$\pi$"])
            ax.set_yticks([-np.pi, 0, np.pi], [r"$-\pi$", "0", r"$\pi$"])
    fig.colorbar(im, ax=axes, shrink=.8, label=r"$\rho$")
    save(fig, "diverging_fields")


def plot_profiles(sim, ideal, exp, deviations, coords):
    fig, axes = plt.subplots(3, 3, figsize=(8, 5.3), layout="constrained",
                             sharex=True, sharey="col")
    for i, row in enumerate(axes):
        for j, ax in enumerate(row):
            for fields, style, name in [(sim, "-", "Simulator"), (ideal, "--", "Ideal")]:
                ax.plot(coords, 1000 * fields[i,j].mean(axis=1), style, lw=1.4, label=name)
            ax.errorbar(coords, 1000 * exp[i,j].mean(axis=1), 1000 * deviations[i,j],
                        fmt=".", ms=3, lw=.7, color="#333333", label="Chip")
            if i == 0:
                ax.set_title(LABELS[j] + r" ($\times 10^{-3}$)")
            if j == 0:
                ax.set_ylabel(TITLES[i])
            if i == 2:
                ax.set_xlabel("$y$")
            ax.set_xticks([-np.pi, 0, np.pi], [r"$-\pi$", "0", r"$\pi$"])
    axes[0, 0].legend(fontsize=7, frameon=False)
    save(fig, "diverging_profiles")


def plot_correlation(ideal, exp):
    fig, axes = plt.subplots(1, 3, figsize=(8, 2.8), layout="constrained")
    for j, ax in enumerate(axes):
        xy = 1000 * np.stack([ideal[:,j].ravel(), exp[:,j].ravel()])
        r = np.corrcoef(xy)[0, 1]
        color = gaussian_kde(xy)(xy)
        order = np.argsort(color)
        ax.scatter(*xy[:,order], c=color[order], cmap="plasma", s=3, rasterized=True)
        lo, hi = xy.min(), xy.max()
        ax.plot([lo, hi], [lo, hi], "--", color="0.4", lw=.8)
        ax.set_aspect("equal")
        ax.set_title(f"{LABELS[j]}   $r={r:.3f}$")
        ax.set_xlabel(r"Ideal ($\times 10^{-3}$)")
        if j == 0:
            ax.set_ylabel(r"Chip ($\times 10^{-3}$)")
    save(fig, "diverging_scatter")


def save(fig, stem):
    fig.savefig(ROOT / "figures" / (stem + ".pdf"), dpi=220)
    plt.close(fig)


def main():
    (ROOT / "figures").mkdir(exist_ok=True)
    sim, ideal, exp, deviations = [], [], [], []
    rows = []
    for t in TIMES:
        field = simulate(t)
        sampled = simulate(t, sampled=True)
        ref = read_reference(REFERENCE / f"ideal_t_{t}.npz")
        chip = read_reference(REFERENCE / f"chip_t_{t}.npz")
        target = np.stack([ref[name] for name in NAMES])
        print(t, "max |sim-ideal|", np.max(abs(field-target), axis=(1,2)),
              "peak density", field[0].max(),
              "sampling RMS", np.mean((sampled-field)**2, axis=(1,2))**.5, flush=True)
        row = dict(time=t, peak_density=field[0].max(), shots_per_basis=100000,
                   seed=42 + TIMES.index(t))
        for j, key in enumerate(NAMES):
            row[f"{key}_max_error_vs_ideal"] = np.max(abs(field[j] - target[j]))
            row[f"{key}_sample_rmse"] = np.sqrt(np.mean((sampled[j] - field[j])**2))
        rows.append(row)
        sim.append(field)
        ideal.append(target)
        exp.append([chip[name] for name in NAMES])
        # 先对每一次实验沿 x 平均，再计算五次实验之间的样本标准差。
        deviations.append([np.std([chip[f"{name}_rep{i}"].mean(axis=1)
                                   for i in range(1,6)], axis=0, ddof=1) for name in NAMES])
    with (ROOT / "results" / "metrics.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    sim, ideal, exp = map(np.asarray, (sim, ideal, exp))
    coords = np.linspace(-np.pi, np.pi, 32, endpoint=False)
    plot_fields(sim, exp, coords)
    plot_profiles(sim, ideal, exp, np.asarray(deviations), coords)
    plot_correlation(ideal, exp)
    for j, name in enumerate(NAMES):
        print(name, "r(ideal, chip)", np.corrcoef(ideal[:,j].ravel(), exp[:,j].ravel())[0,1])


if __name__ == "__main__":
    main()
