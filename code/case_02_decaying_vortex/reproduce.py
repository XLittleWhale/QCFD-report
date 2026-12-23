"""Run the shared QASM engine for all three times and plot the Fig. 3 comparison."""

import argparse
import csv
import sys
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ENGINE = ROOT / "qasm_flow"
STEPS = (
    ("0", 0, "0"),
    ("pi_over_4", np.pi / 4, r"\pi/4"),
    ("pi_over_2", np.pi / 2, r"\pi/2"),
)
EDGES = np.arange(22) * np.pi / 20
CENTERS = (EDGES[:-1] + EDGES[1:]) / 2


def analytic_initial_fields(x, y):
    """Reference fields from S18–S20 for the overlap diagnostic."""
    xx, yy = np.meshgrid(x, y)
    r2 = xx**2 + yy**2
    f = np.exp(-(r2 / 9)**2)
    a = 2 * (xx + 1j * yy) * f / (1 + r2)
    b = 1j * (1 + r2 - 2 * f) / (1 + r2)
    norm = np.sqrt(abs(a)**2 + abs(b)**4)
    return np.array([a / norm, b**2 / norm])


def radial_mean(field, radius):
    return np.array([
        field[(radius >= lower) & (radius < upper)].mean()
        for lower, upper in zip(EDGES[:-1], EDGES[1:])
    ])


def read_reference(source, step, kind):
    if source is not None:
        # Retain support for passing an external QCFluid checkout.
        sys.path.insert(0, str(ROOT))
        from preprocess import read_workbook
        name = "Exp" if kind == "chip" else "Ideal"
        return read_workbook(source / "data_availability" / "Fig3" / f"{name}_t={step}.xlsx")
    with np.load(HERE / "inputs" / f"{kind}_t_{step}.npz") as fields:
        return dict(fields)


def reproduce(reference_repo, output):
    sys.path.insert(0, str(ENGINE))
    from run_flow import simulate_flow

    results, figures = output / "results", output / "figures"
    for directory in (results, figures):
        directory.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(3, 3, figsize=(10, 9), layout="constrained")
    rows = []
    for col, (step, t, title) in enumerate(STEPS):
        paths = [
            HERE / "qasm" / f"vortex_phi_{label}_t_{step}.qasm"
            for label in ("p", "m")
        ]
        result = simulate_flow(paths)
        coord, y_coord = result["x"], result["y"]
        x, y = np.meshgrid(coord, y_coord)
        r = np.hypot(x, y)
        density = result["rho"]
        vx, vy, omega = (result[key] for key in ("ux", "uy", "omega"))
        total_weight = result["weights"].sum()
        weights = result["weights"] / total_weight
        if not (np.isclose(density.sum(), total_weight) and np.isfinite(omega).all()):
            raise ValueError(f"Unexpected density or vorticity for {step}")

        # Evaluate overlaps with the analytic free-evolution reference.
        initial = analytic_initial_fields(coord, y_coord)
        kx = np.fft.fftfreq(len(coord), 1 / len(coord))
        ky = np.fft.fftfreq(len(y_coord), 1 / len(y_coord))
        phase = np.exp(-0.5j * t * (ky[:, None]**2 + kx[None, :]**2))
        target = np.fft.ifft2(np.fft.fft2(initial) * phase)
        fidelities = [
            abs(np.vdot(ref, state))**2 / np.vdot(ref, ref).real
            for ref, state in zip(target, result["psi"])
        ]
        ideal = read_reference(reference_repo, step, "ideal")
        chip = read_reference(reference_repo, step, "chip")
        ideal_omega = ideal["omega_z"]
        chip_rho = chip["density"]
        chip_vx = chip["momentum_x"]/chip_rho
        chip_vy = chip["momentum_y"]/chip_rho
        chip_omega = chip["omega_z"]
        sim_profile = radial_mean(omega, r)
        ideal_profile = radial_mean(ideal_omega, r)
        repeats = np.array([radial_mean(chip[f"omega_z_rep{i}"], r) for i in range(1,6)])
        for ax, (w,u,vv) in zip(axes[:2,col],[(omega,vx,vy),(chip_omega,chip_vx,chip_vy)]):
            im = ax.pcolormesh(coord, y_coord, w,cmap="Blues",vmin=0,vmax=5,shading="nearest")
            flow = ax.streamplot(coord, y_coord, u, vv,color=np.hypot(u,vv),cmap="binary",
                                 norm=matplotlib.colors.Normalize(0,2),linewidth=.7,density=1)
            ax.set(aspect="equal",xlim=(-np.pi,np.pi),ylim=(-np.pi,np.pi))
            ax.set_xticks([-np.pi,0,np.pi],["-π","0","π"])
            ax.set_yticks([-np.pi,0,np.pi],["-π","0","π"])
        axes[0,col].set_title(f"$t={title}$")
        ax = axes[2,col]
        ax.plot(CENTERS,sim_profile,color="#146eb4",label="Simulator")
        ax.plot(CENTERS,ideal_profile,"k--",label="Ideal")
        ax.errorbar(CENTERS,repeats.mean(axis=0),yerr=repeats.std(axis=0,ddof=1),
                    fmt="o",ms=3,mfc="none",color="#287348",label="Chip")
        ax.set(xlim=(0,np.pi),ylim=(-1,13),xlabel="$r$")
        ax.set_xticks([0,np.pi/2,np.pi],["0","π/2","π"])
        np.savez_compressed(results / f"fields_t_{step}.npz", **result,
                            radius=CENTERS, radial_omega=sim_profile,
                            qasm_files=[path.name for path in paths], bit_order="author", shots=0)
        rows.append(dict(time=step,fidelity_plus=fidelities[0],fidelity_minus=fidelities[1],
                         weight_plus=weights[0],weight_minus=weights[1],
                         omega_rmse=np.sqrt(np.mean((omega-ideal_omega)**2)),
                         omega_r=np.corrcoef(omega.ravel(),ideal_omega.ravel())[0,1],
                         radial_peak_sim=sim_profile.max(),radial_peak_ideal=ideal_profile.max(),
                         radial_peak_chip=repeats.mean(axis=0).max()))
    axes[0,0].set_ylabel("Simulator   |   y")
    axes[1,0].set_ylabel("Chip   |   y")
    axes[2,0].set_ylabel("Azimuthal mean vorticity")
    axes[2,2].legend(fontsize=8)
    fig.colorbar(im,ax=axes[:2,:],label="Vorticity",shrink=.75)
    fig.colorbar(flow.lines,ax=axes[:2,:],label="Speed",shrink=.75)
    fig.savefig(figures / "vortex_comparison.png",dpi=220)
    fig.savefig(figures / "vortex_comparison.pdf")
    with (results / "metrics.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Saved {len(rows)} snapshots to {results}")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference_repo", nargs="?", type=Path, default=None,
                        help="QCFluid checkout containing the published Fig. 3 Excel files")
    parser.add_argument("--output-dir", type=Path, default=HERE,
                        help="Directory for the Fig. 3 plot, NPZ files and metrics.csv")
    args = parser.parse_args()
    reproduce(args.reference_repo, args.output_dir)


if __name__ == "__main__":
    main()
