"""命令行入口：从一个时刻的各分量线路重建二维流场。"""

import argparse
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np
from qiskit.exceptions import QiskitError

from circuit_evolution import evolve_qasm, grid_shape
from flow_fields import velocity_and_vorticity
from measurement import component_observables
from paper_cases import component_weights


def simulate_flow(paths, weights=None, *, nx=None, ny=None, shots=None,
                  seed=None, bit_order="author", periodic=False):
    """返回归一化分量末态 psi[j,y,x]、物理权重、坐标和合并后的场。"""
    if isinstance(paths, (str, Path)):
        paths = [paths]
    paths = [Path(path) for path in paths]
    if not paths:
        raise ValueError("至少需要一个 QASM 文件")
    vectors = [evolve_qasm(path, bit_order=bit_order) for path in paths]
    if any(vector.size != vectors[0].size for vector in vectors):
        raise ValueError("同一流场的各分量必须采用相同的网格")
    ny, nx = grid_shape(vectors[0].size, nx, ny)
    psi = np.stack(vectors).reshape(len(paths), ny, nx)
    dx, dy = 2 * np.pi / nx, 2 * np.pi / ny
    x = -np.pi + dx * np.arange(nx)
    y = -np.pi + dy * np.arange(ny)
    weights = component_weights(paths, x, y, weights)

    rho, jx, jy = np.zeros((3, ny, nx))
    rng = np.random.default_rng(seed)
    for state, weight in zip(psi, weights):
        density, current_x, current_y = component_observables(
            state, dx, dy, shots=shots, rng=rng, periodic=periodic
        )
        rho += weight * density
        jx += weight * current_x
        jy += weight * current_y
    ux, uy, omega = velocity_and_vorticity(rho, jx, jy, dx, dy, periodic=periodic)
    return dict(psi=psi, weights=weights, x=x, y=y, rho=rho,
                Jx=jx, Jy=jy, ux=ux, uy=uy, omega=omega)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("qasm", nargs="+", type=Path, help="一个目标时刻的分量 QASM 文件")
    parser.add_argument("--weights", nargs="+", type=float, help="按输入文件顺序给出分量权重")
    parser.add_argument("--nx", type=int, help="x 方向格点数，默认采用正方形网格")
    parser.add_argument("--ny", type=int, help="y 方向格点数")
    parser.add_argument("--bit-order", choices=["author", "qiskit"], default="author",
                        help="格点编号采用的比特位序，默认按作者公开线路")
    parser.add_argument("--shots", type=int, help="每组测量基的采样次数，默认求理想期望值")
    parser.add_argument("--seed", type=int, help="有限采样的随机种子")
    parser.add_argument("-o", "--output", type=Path, default=Path("flow.npz"),
                        help="保存复振幅与流场数组，默认 flow.npz")
    args = parser.parse_args()
    if args.output.suffix.lower() != ".npz":
        parser.error("输出文件应以 .npz 结尾")
    try:
        fields = simulate_flow(args.qasm, args.weights, nx=args.nx, ny=args.ny,
                               shots=args.shots, seed=args.seed, bit_order=args.bit_order)
    except (OSError, ValueError, QiskitError) as error:
        parser.exit(2, f"{parser.prog}: {error}\n")

    metadata = dict(qasm_files=np.array([path.name for path in args.qasm]),
                    bit_order=args.bit_order, shots=args.shots or 0)
    if args.seed is not None:
        metadata["seed"] = args.seed
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=args.output.parent, suffix=".npz", delete=False) as tmp:
        tmp_path = Path(tmp.name)
    try:
        np.savez_compressed(tmp_path, **fields, **metadata)
        tmp_path.replace(args.output)
    finally:
        tmp_path.unlink(missing_ok=True)
    print(f"{args.output} | psi {fields['psi'].shape} | weights {fields['weights']}")


if __name__ == "__main__":
    main()
