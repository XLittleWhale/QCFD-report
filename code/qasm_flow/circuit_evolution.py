"""读取 OpenQASM 2 线路，从全零态演化至给定线路的末态。"""

from pathlib import Path

from qiskit import QuantumCircuit
from qiskit.quantum_info import Statevector


def evolve_qasm(path: Path, *, bit_order="author"):
    """返回一维复振幅。author 按 |q0 q1 …〉排列，qiskit 按 |… q1 q0〉排列。"""
    circuit = QuantumCircuit.from_qasm_file(str(path))
    if bit_order == "author":
        circuit = circuit.reverse_bits()
    elif bit_order != "qiskit":
        raise ValueError("bit_order 应为 author 或 qiskit")
    for instruction in circuit.data:
        if instruction.operation.name in {"measure", "reset"}:
            raise ValueError(f"{path} 含测量或重置，须提供测量前的纯态演化线路")
    return Statevector.from_instruction(circuit).data


def grid_shape(amplitude_count, nx=None, ny=None):
    """由态矢量维数和可选的格点数确定数组形状 (Ny, Nx)。"""
    qubits = amplitude_count.bit_length() - 1
    if nx is None and ny is None:
        if qubits % 2:
            raise ValueError("比特数为奇数，请用 --nx 或 --ny 指定格点数")
        nx = ny = 1 << (qubits // 2)
    if nx is None and ny > 0:
        nx = amplitude_count // ny
    if ny is None and nx is not None and nx > 0:
        ny = amplitude_count // nx
    if any(n is None or n < 2 or n & (n - 1) for n in (nx, ny)):
        raise ValueError("Nx 和 Ny 都应是至少为 2 的二次幂")
    if nx * ny != amplitude_count:
        raise ValueError("Nx × Ny 必须等于态矢量的维数")
    return ny, nx
