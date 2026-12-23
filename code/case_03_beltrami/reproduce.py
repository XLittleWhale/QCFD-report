"""Compare the compressible Beltrami initial-value problem in QASM and FFT."""

import argparse
import csv
from pathlib import Path
import sys

import matplotlib
import numpy as np
from qiskit import QuantumCircuit, qasm2, transpile
from qiskit.circuit.library import Isometry, QFTGate, StatePreparation

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize

ROOT = Path(__file__).resolve().parent
ENGINE = ROOT.parent / "qasm_flow"
sys.path.insert(0, str(ENGINE))
from measurement import component_observables
from run_flow import simulate_flow

GRID = 32
AMPLITUDE = 0.35
DENSITY_MODULATION = 0.15
DEFAULT_SHOTS = (100_000, 1_000_000)
DEFAULT_SEED = 42
COMPONENTS = ("y_plus", "y_minus", "z_plus", "z_minus")
STEPS = (
    ("0", 0.0, r"$t=0$"),
    ("pi_over_4", np.pi / 4, r"$t=\pi/4$"),
    ("pi_over_2", np.pi / 2, r"$t=\pi/2$"),
)
PI_TICKS = [-np.pi, 0, np.pi]
PI_LABELS = [r"$-\pi$", "0", r"$\pi$"]


def initial_fields(coords):
    x, y = np.meshgrid(coords, coords)
    g = 1 + DENSITY_MODULATION * np.cos(x) * np.cos(y)
    c = AMPLITUDE * np.cos(x)
    s = AMPLITUDE * np.sin(x)
    return g * np.stack([
        (1 + c) * np.exp(1j * y),
        (1 - c) * np.exp(-1j * y),
        1 - s,
        1 + s,
    ])


def preparation(state):
    """Prepare the rank-one or rank-two state in two coordinate registers."""
    count = state.shape[0]
    n = count.bit_length() - 1
    qx, qy = range(n), range(n, 2 * n)
    circuit = QuantumCircuit(2 * n)
    left, singular, right = np.linalg.svd(state, full_matrices=False)
    if np.any(singular[2:] > 1e-12 * singular[0]):
        raise ValueError("The coordinate-state preparation requires Schmidt rank at most two")
    if singular[1] <= 1e-12 * singular[0]:
        circuit.append(StatePreparation(right[0]), qx)
        circuit.append(StatePreparation(left[:, 0]), qy)
    else:
        circuit.ry(2 * np.arctan2(singular[1], singular[0]), qy[0])
        circuit.cx(qy[0], qx[0])
        circuit.append(Isometry(right[:2].T, 0, 0), qx)
        circuit.append(Isometry(left[:, :2], 0, 0), qy)
    return circuit


def compile_circuit(state, time):
    circuit = preparation(state)
    if time:
        n = circuit.num_qubits // 2
        signed_bits = [1 << i for i in range(n - 1)] + [-(1 << (n - 1))]
        for register in (range(n), range(n, 2 * n)):
            circuit.append(QFTGate(n).inverse(), register)
            for i, weight in enumerate(signed_bits):
                circuit.p(-time * weight**2 / 2, register[i])
                for j in range(i):
                    circuit.cp(-time * weight * signed_bits[j], register[i], register[j])
            circuit.append(QFTGate(n), register)
    return transpile(circuit, basis_gates=["u3", "cx"], optimization_level=1)


def derivative(field, spacing, axis):
    return (np.roll(field, -1, axis) - np.roll(field, 1, axis)) / (2 * spacing)


def planar_current(states, spacing, axis):
    return np.imag(states.conj() * derivative(states, spacing, axis)).sum(axis=0)


def sample_fields(psi, weights, spacing, shots, rng):
    readings = np.array([
        component_observables(state, spacing, spacing, shots=shots, rng=rng, periodic=True)
        for state in psi
    ])
    weighted = readings * weights[:, None, None, None]
    rho, jx, jy = weighted.sum(axis=0)
    jz = weighted[2, 0] - weighted[3, 0]
    return diagnostics(spacing, rho, jx, jy, jz)


def diagnostics(spacing, rho, jx, jy, jz):
    current = np.stack([jx, jy, jz])
    velocity = np.full_like(current, np.nan)
    np.divide(current, rho, out=velocity, where=rho > 0)
    ux, uy, uz = velocity
    div = derivative(ux, spacing, 1) + derivative(uy, spacing, 0)
    curl = np.stack([
        derivative(uz, spacing, 0),
        -derivative(uz, spacing, 1),
        derivative(uy, spacing, 1) - derivative(ux, spacing, 0),
    ])
    return dict(rho=rho, current=current, velocity=velocity, divergence=div, curl=curl)


def fft_reference(initial, frequencies, time, spacing):
    k2 = frequencies[:, None]**2 + frequencies[None, :]**2
    states = np.fft.ifft2(np.fft.fft2(initial) * np.exp(-0.5j * k2 * time))
    return diagnostics(
        spacing, (abs(states)**2).sum(axis=0),
        planar_current(states, spacing, -1), planar_current(states, spacing, -2),
        abs(states[2])**2 - abs(states[3])**2,
    )


def rms(field):
    return float(np.sqrt(np.mean(field**2)))


def metrics(fields, rho0):
    curl = np.moveaxis(fields["curl"], 0, -1)
    velocity = np.moveaxis(fields["velocity"], 0, -1)
    magnitude_product = np.linalg.norm(curl, axis=-1) * np.linalg.norm(velocity, axis=-1)
    return dict(
        relative_density_change=rms(fields["rho"] - rho0) / rms(rho0),
        divergence_rms=rms(fields["divergence"]),
        beltrami_residual=float(np.linalg.norm(fields["curl"] - fields["velocity"])
                               / np.linalg.norm(fields["velocity"])),
        alignment_residual=float(np.linalg.norm(np.cross(curl, velocity))
                                 / np.linalg.norm(magnitude_product)),
    )


def plot_fields(coords, snapshots, mean_density, output):
    fig, axes = plt.subplots(2, 3, figsize=(8, 4.95), sharex=True, sharey=True,
                             layout="constrained")
    limit = max(np.abs(fields["divergence"]).max() for pair in snapshots for fields in pair)
    div_norm = Normalize(-limit, limit)
    closed_coords = np.r_[coords, np.pi]
    for col, (pair, (_, _, title)) in enumerate(zip(snapshots, STEPS)):
        axes[0, col].set_title(title)
        axes[1, col].set_xlabel("$x$")
        for ax, fields in zip(axes[:, col], pair):
            divergence = np.pad(fields["divergence"], ((0, 1), (0, 1)), mode="wrap")
            density = np.pad(fields["rho"] / mean_density, ((0, 1), (0, 1)), mode="wrap")
            image = ax.pcolormesh(closed_coords, closed_coords, divergence, shading="nearest",
                                  cmap="RdBu_r", norm=div_norm, rasterized=True)
            ax.contour(closed_coords, closed_coords, density, levels=[0.85, 1, 1.15],
                       colors="0.2", linewidths=.65)
            ax.set(aspect="equal", xlim=(-np.pi, np.pi), ylim=(-np.pi, np.pi))
            ax.set_xticks(PI_TICKS, PI_LABELS)
            ax.set_yticks(PI_TICKS, PI_LABELS)
    axes[0, 0].set_ylabel("Classical FFT\n$y$")
    axes[1, 0].set_ylabel("Exact QASM\n$y$")
    fig.colorbar(image, ax=axes, shrink=.75, label=r"$\nabla\cdot\mathbf{u}$")
    fig.savefig(output / "beltrami_fields.pdf", dpi=240)
    plt.close(fig)


def plot_uz_profiles(coords, snapshots, shots, output):
    fig, axes = plt.subplots(1, 3, figsize=(8, 2.62), sharey=True, layout="constrained")
    for ax, (fft, exact, *sampled), (_, _, title) in zip(axes, snapshots, STEPS):
        ax.plot(coords, fft["velocity"][2].mean(axis=0), "--", color="0.3",
                lw=1.6, label="Classical FFT")
        ax.plot(coords, exact["velocity"][2].mean(axis=0), "o", color="#146eb4",
                mfc="none", ms=3.2, markevery=2, label="Exact QASM")
        for index, (count, fields) in enumerate(zip(shots, sampled)):
            marker, color = ((".", "#2a754a"), ("+", "#b74a24"))[index % 2]
            ax.plot(coords, np.nanmean(fields["velocity"][2], axis=0), marker, color=color,
                    ms=4, label=f"{count:,} shots/basis")
        ax.set(title=title, xlabel="$x$", xticks=PI_TICKS, xticklabels=PI_LABELS, xlim=PI_TICKS[::2])
        ax.grid(axis="y", alpha=.22)
    axes[0].set_ylabel(r"$\langle u_z\rangle_y$")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside upper center", ncols=2 + len(shots), fontsize=8, frameon=False)
    fig.savefig(output / "beltrami_uz_profiles.pdf")
    plt.close(fig)


def plot_streamlines(coords, snapshots, mean_density, shots, output):
    fig, axes = plt.subplots(2 + len(shots), 3, figsize=(8, 2.28 * (2 + len(shots)) + .26),
                             sharex=True, sharey=True,
                             layout="constrained")
    closed_coords = np.r_[coords, np.pi]
    span = max(np.abs(fields["rho"] / mean_density - 1).max()
               for series in snapshots for fields in series)
    density_norm = Normalize(1 - span, 1 + span)
    density_cmap = LinearSegmentedColormap.from_list(
        "light_blues", matplotlib.colormaps["Blues"](np.linspace(.03, .46, 128))
    )
    streamline_cmap = LinearSegmentedColormap.from_list(
        "dark_greys", ["#4b5056", "#101418"]
    )
    max_speed = max(np.nanmax(np.hypot(*fields["velocity"][:2]))
                    for series in snapshots for fields in series)
    speed_norm = Normalize(0, max_speed)
    for col, (series, (_, _, title)) in enumerate(zip(snapshots, STEPS)):
        axes[0, col].set_title(title)
        axes[-1, col].set_xlabel("$x$")
        for ax, fields in zip(axes[:, col], series):
            ux, uy = np.pad(fields["velocity"][:2], ((0, 0), (0, 1), (0, 1)), mode="wrap")
            density = np.pad(fields["rho"] / mean_density, ((0, 1), (0, 1)), mode="wrap")
            image = ax.pcolormesh(closed_coords, closed_coords, density, shading="nearest",
                                  cmap=density_cmap, norm=density_norm, rasterized=True)
            ax.streamplot(closed_coords, closed_coords, ux, uy, density=.74,
                          color=np.hypot(ux, uy), cmap=streamline_cmap,
                          norm=speed_norm, linewidth=.9, arrowsize=.8)
            ax.set(aspect="equal", xlim=PI_TICKS[::2], ylim=PI_TICKS[::2])
            ax.set_xticks(PI_TICKS, PI_LABELS)
            ax.set_yticks(PI_TICKS, PI_LABELS)
    labels = ["Classical FFT", "Exact QASM", *(f"QASM ({count:,} shots/basis)" for count in shots)]
    for row, label in zip(axes, labels):
        row[0].set_ylabel(f"{label}\n$y$")
    fig.colorbar(image, ax=axes, shrink=.65, label=r"$\rho/\langle\rho_0\rangle$")
    fig.savefig(output / "beltrami_streamlines.pdf", dpi=240)
    plt.close(fig)


def sampled_errors(sampled, exact, reference, prefix):
    errors = {}
    for label, target in (("exact", exact), ("fft", reference)):
        for key, value, expected in (
            ("rho", sampled["rho"], target["rho"]),
            ("uz", sampled["velocity"][2], target["velocity"][2]),
            ("divergence", sampled["divergence"], target["divergence"]),
        ):
            errors[f"{prefix}_{key}_rmse_vs_{label}"] = float(np.sqrt(np.nanmean((value - expected)**2)))
    return errors


def reproduce(output, shots, seed):
    circuit_dir = output / "qasm"
    results_dir = output / "results"
    figures_dir = output / "figures"
    for folder in (circuit_dir, results_dir, figures_dir):
        folder.mkdir(parents=True, exist_ok=True)
    spacing = 2 * np.pi / GRID
    coords = np.linspace(-np.pi, np.pi, GRID, endpoint=False)
    frequencies = np.fft.fftfreq(GRID, 1 / GRID)
    records = []
    snapshots = []
    initial = initial_fields(coords)
    rho0 = (abs(initial)**2).sum(axis=0)
    weights = (abs(initial)**2).sum(axis=(1, 2))
    for index, (label, time, _) in enumerate(STEPS):
        paths = []
        for component, state in zip(COMPONENTS, initial):
            path = circuit_dir / f"beltrami_{component}_t_{label}.qasm"
            qasm2.dump(compile_circuit(state, time), path)
            paths.append(path)
        run = simulate_flow(paths, weights=weights, bit_order="qiskit", periodic=True)
        component_density = weights[:, None, None] * abs(run["psi"])**2
        jz = component_density[2] - component_density[3]
        fields = diagnostics(spacing, run["rho"], run["Jx"], run["Jy"], jz)
        reference = fft_reference(initial, frequencies, time, spacing)
        errors = {
            f"max_{key}_error": float(np.abs(fields[key] - reference[key]).max())
            for key in ("rho", "velocity", "divergence")
        }
        record = dict(
            time=label, **metrics(fields, rho0),
            **{f"fft_{key}": value for key, value in metrics(reference, rho0).items()},
            **errors,
        )
        samples = []
        sample_data = {}
        for group, count in enumerate(shots):
            sample_seed = seed + index + group * len(STEPS)
            sampled = sample_fields(run["psi"], weights, spacing, count,
                                    np.random.default_rng(sample_seed))
            prefix = "shots" if group == 0 else f"shots_{count}"
            record.update({
                "shots_per_basis" if group == 0 else f"{prefix}_per_basis": count,
                "seed" if group == 0 else f"{prefix}_seed": sample_seed,
                f"{prefix}_valid_uz_points": np.count_nonzero(np.isfinite(sampled["velocity"][2])),
                **sampled_errors(sampled, fields, reference, prefix),
            })
            sample_data.update({
                prefix: count,
                "seed" if group == 0 else f"{prefix}_seed": sample_seed,
                **{f"{prefix}_{key}": value for key, value in sampled.items()},
            })
            samples.append(sampled)
        if not all(np.isclose(result["rho"].sum(), rho0.sum(), rtol=1e-10)
                   for result in (fields, *samples)):
            raise ValueError(f"Mass conservation failed at {label}")
        records.append(record)
        snapshots.append((reference, fields, *samples))
        np.savez_compressed(
            results_dir / f"fields_t_{label}.npz", x=coords, y=coords,
            psi=run["psi"], weights=weights, **fields,
            **{f"fft_{key}": value for key, value in reference.items()},
            **sample_data,
        )
        print(f"{label:9s} {errors}", flush=True)
    with (results_dir / "metrics.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    plot_fields(coords, [pair[:2] for pair in snapshots], rho0.mean(), figures_dir)
    plot_uz_profiles(coords, snapshots, shots, figures_dir)
    plot_streamlines(coords, snapshots, rho0.mean(), shots, figures_dir)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT,
                        help="Directory for QASM, result arrays, metrics, and figures")
    parser.add_argument("--shots", type=int, nargs="+", default=DEFAULT_SHOTS,
                        help="One or more shot counts per measurement basis")
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED, help="Seed for the first output time")
    args = parser.parse_args()
    if any(count < 1 for count in args.shots) or args.seed < 0:
        parser.error("--shots must be positive and --seed must be nonnegative")
    if len(set(args.shots)) != len(args.shots):
        parser.error("--shots must contain distinct counts")
    reproduce(args.output_dir, args.shots, args.seed)


if __name__ == "__main__":
    main()
