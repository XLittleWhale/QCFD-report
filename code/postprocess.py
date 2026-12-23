"""Regenerate the projection figures from the saved fields and published measurements."""
import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
import numpy as np

ROOT = Path(__file__).resolve().parent
OUT = ROOT.parent / "slides" / "figures"
ARTICLE = ROOT.parent / "article" / "figures"
CASE1 = ROOT / "case_01_diverging_flow"
CASE2 = ROOT / "case_02_decaying_vortex"
CASE3 = ROOT / "case_03_beltrami"
TIMES = ("0", "pi_over_4", "pi_over_2")
TITLES = (r"$t=0$", r"$t=\pi/4$", r"$t=\pi/2$")
TICKS = [-np.pi, 0, np.pi]
LABELS = [r"$-\pi$", "0", r"$\pi$"]
plt.rcParams.update({"font.size": 12, "axes.titlesize": 13, "axes.linewidth": .8,
                     "xtick.direction": "in", "ytick.direction": "in",
                     "pdf.fonttype": 42, "mathtext.fontset": "stix"})


def save(fig, name):
    fig.savefig(OUT / (name + ".pdf"), bbox_inches="tight", pad_inches=.035, dpi=250)
    plt.close(fig)


def initial_fields():
    x = np.linspace(-np.pi, np.pi, 32, endpoint=False)
    xx, yy = np.meshgrid(x, x)
    r2 = xx**2 + yy**2
    f = np.exp(-(r2 / 9)**2)
    a = 2 * (xx + 1j * yy) * f / (1 + r2)
    b = 1j * (1 + r2 - 2*f) / (1 + r2)
    weight = abs(a)**2 / (abs(a)**2 + abs(b)**4)
    factor = np.divide(weight, r2, out=np.zeros_like(r2), where=r2 > 0)
    amp = 4 * .35 / (4 + 2 * .35**2)
    fields = [
        (np.exp(-yy**2), np.ones_like(xx), np.zeros_like(xx),
         r"$\rho_0/\max\rho_0$", "Blues"),
        (weight, -yy * factor, xx * factor, r"$\rho_+/\rho_0$", "Blues"),
        (-amp * np.sin(xx), np.zeros_like(xx), amp * np.cos(xx),
         r"$u_{z,0}$", "RdBu_r"),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(10.8, 3.12), layout="constrained")
    for ax, (base, ux, uy, title, cmap) in zip(axes, fields):
        img = ax.pcolormesh(x, x, base, shading="nearest", cmap=cmap, rasterized=True)
        ax.streamplot(x, x, ux, uy, color="#182734", density=.46,
                      linewidth=1, arrowsize=1)
        ax.set(aspect="equal", title=title, xlabel="$x$", ylabel="$y$")
        ax.set_xticks(TICKS, LABELS)
        ax.set_yticks(TICKS, LABELS)
        fig.colorbar(img, ax=ax, shrink=.8, pad=.03)
    save(fig, "initial_conditions")


def load_arrays(path):
    with np.load(path) as fields:
        return dict(fields)


def profiles():
    fig, axes = plt.subplots(3, 3, figsize=(11, 4.65), sharex=True, sharey="col")
    fig.subplots_adjust(left=.09, right=.985, bottom=.11, top=.84, wspace=.21, hspace=.13)
    for row, t in enumerate(TIMES):
        ideal = load_arrays(CASE1 / "inputs" / f"ideal_t_{t}.npz")
        chip = load_arrays(CASE1 / "inputs" / f"chip_t_{t}.npz")
        sim = load_arrays(CASE1 / "results" / f"fields_t_{t}.npz")
        x = sim["y"]
        for col, (name, key) in enumerate(zip(("density", "momentum_x", "momentum_y"),
                                              ("rho", "Jx", "Jy"))):
            ax = axes[row, col]
            repeats = [chip[f"{name}_rep{i}"].mean(axis=1) for i in range(1, 6)]
            ax.plot(x, 1000 * sim[key].mean(axis=1), color="#1269ac", lw=2.3, label="QASM")
            ax.plot(x, 1000 * ideal[name].mean(axis=1), "--", color="black", lw=1.3, label="Ideal")
            ax.errorbar(x, 1000 * chip[name].mean(axis=1), 1000 * np.std(repeats, axis=0, ddof=1),
                        fmt="o", ms=3, lw=.9, color="#a54620", label="Chip")
            ax.set_xticks(TICKS, LABELS)
            ax.set_xlim(TICKS[0], TICKS[-1])
            ax.set_yticks([-1, 0, 1] if col == 2 else [0, 2, 4])
            if col == 0:
                ax.set_ylabel(TITLES[row], rotation=0, ha="right", va="center", labelpad=9)
            if row == 0:
                ax.set_title([r"$\langle\rho\rangle_x$", r"$\langle J_x\rangle_x$",
                              r"$\langle J_y\rangle_x$"][col], pad=4)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper center",
               bbox_to_anchor=(.53, 1.01), ncols=3, frameon=False, fontsize=11)
    save(fig, "mean_profiles")


def streamlines():
    snapshots = [load_arrays(CASE3 / "results" / f"fields_t_{t}.npz") for t in TIMES]
    if any(int(s["shots"]) != 100_000 or "shots_1000000" not in s for s in snapshots):
        raise ValueError("The slide comparison requires the default Case 3 shot counts.")
    prefixes = ("fft_", "", "shots_", "shots_1000000_")
    mean = snapshots[0]["fft_rho"].mean()
    span = max(abs(s[p+"rho"]/mean - 1).max() for p in prefixes for s in snapshots)
    density = LinearSegmentedColormap.from_list(
        "light_blues", matplotlib.colormaps["Blues"](np.linspace(.03, .46, 128)))
    x = np.r_[snapshots[0]["x"], np.pi]
    fig, axes = plt.subplots(2, 6, figsize=(13.25, 4.75), sharex=True, sharey=True)
    fig.subplots_adjust(left=.065, right=.924, bottom=.1, top=.87, wspace=.1, hspace=.08)
    labels = ("FFT", "QASM", r"$10^5$", r"$10^6$")
    for group, prefix in enumerate(prefixes):
        for col, snap in enumerate(snapshots):
            ax = axes[group % 2, col + 3 * (group // 2)]
            if group >= 2:
                pos = ax.get_position()
                ax.set_position([pos.x0+.035, pos.y0, pos.width, pos.height])
            rho = np.pad(snap[prefix+"rho"]/mean, ((0, 1), (0, 1)), mode="wrap")
            ux, uy = np.pad(snap[prefix+"velocity"][:2], ((0, 0), (0, 1), (0, 1)), mode="wrap")
            img = ax.pcolormesh(x, x, rho, shading="nearest", cmap=density,
                                norm=Normalize(1-span, 1+span), rasterized=True)
            ax.streamplot(x, x, ux, uy, density=.56, linewidth=.95, arrowsize=.87, color="#19232e")
            ax.set(aspect="equal", xlim=TICKS[::2], ylim=TICKS[::2])
            ax.set_xticks(TICKS, LABELS)
            ax.tick_params(axis="x", labelsize=10)
            ax.set_yticks(TICKS, LABELS)
            if group % 2 == 0:
                ax.set_title(TITLES[col], pad=5)
            if col == 0:
                ax.set_ylabel(labels[group], fontsize=15, labelpad=6)
    cax = fig.add_axes([.968, .22, .009, .53])
    fig.colorbar(img, cax=cax, ticks=[.7, 1, 1.3])
    cax.set_title(r"$\rho/\bar\rho_0$", fontsize=13, pad=9)
    save(fig, "streamline_comparison")



def compare_fields(vortex):
    """Keep equal spatial scales and the published plotting limits for each case."""
    fig, axes = plt.subplots(2, 3, figsize=(8.8, 5.1), sharex=True, sharey=True)
    fig.subplots_adjust(left=.12, right=.865, top=.9, bottom=.095, wspace=.13, hspace=.12)
    x = np.linspace(-np.pi, np.pi, 32, endpoint=False)
    blues = LinearSegmentedColormap.from_list(
        "blue_field", matplotlib.colormaps["Blues"](np.linspace(.02, .68, 128)))
    greys = LinearSegmentedColormap.from_list("line_speed", ["#68717a", "#091016"])
    for col, t in enumerate(TIMES):
        if vortex:
            sim = load_arrays(CASE2 / "results" / f"fields_t_{t}.npz")
            chip = load_arrays(CASE2 / "inputs" / f"chip_t_{t}.npz")
            pair = [(sim["omega"], sim["ux"], sim["uy"]),
                    (chip["omega_z"], chip["momentum_x"]/chip["density"],
                     chip["momentum_y"]/chip["density"])]
        else:
            sim = load_arrays(CASE1 / "results" / f"fields_t_{t}.npz")
            chip = load_arrays(CASE1 / "inputs" / f"chip_t_{t}.npz")
            pair = [(1000*sim["rho"], sim["Jx"], sim["Jy"]),
                    (1000*chip["density"], chip["momentum_x"], chip["momentum_y"])]
        for row, (base, u, v) in enumerate(pair):
            ax = axes[row, col]
            img = ax.pcolormesh(x, x, base, cmap=blues, vmin=0, vmax=5 if vortex else 4,
                                shading="nearest", rasterized=True)
            ax.streamplot(x, x, u, v, color=np.hypot(u, v), cmap=greys,
                          norm=Normalize(0, 2 if vortex else .002),
                          linewidth=1.05, density=.66, arrowsize=.91)
            ax.set(aspect="equal", xlim=TICKS[::2], ylim=TICKS[::2])
            ax.set_xticks(TICKS, LABELS)
            ax.set_yticks(TICKS, LABELS)
            if row == 0:
                ax.set_title(TITLES[col], pad=5, fontsize=15)
            if col == 0:
                ax.set_ylabel(["QASM", "Chip"][row], fontsize=14)
    cax = fig.add_axes([.886, .20, .019, .58])
    fig.colorbar(img, cax=cax)
    cax.set_title(r"$\omega_z$" if vortex else r"$10^3\rho$", pad=7, fontsize=15)
    save(fig, "vortex_projection" if vortex else "diverging_projection")


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True, parents=True)
    ARTICLE.mkdir(exist_ok=True, parents=True)
    compare_fields(False)
    compare_fields(True)
    initial_fields()
    profiles()
    streamlines()
    shutil.copyfile(OUT / "initial_conditions.pdf", ARTICLE / "initial_conditions.pdf")
    for name in ("diverging_fields", "diverging_profiles", "diverging_scatter"):
        shutil.copyfile(CASE1 / "figures" / f"{name}.pdf", ARTICLE / f"{name}.pdf")
    for name in ("beltrami_fields", "beltrami_streamlines", "beltrami_uz_profiles"):
        source = CASE3 / "figures" / f"{name}.pdf"
        shutil.copyfile(source, ARTICLE / source.name)
        if name != "beltrami_streamlines":
            shutil.copyfile(source, OUT / source.name)
