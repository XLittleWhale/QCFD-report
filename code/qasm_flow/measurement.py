"""由单个归一化分量重建格点密度和动量密度，数组下标为 [y, x]。"""

from numbers import Integral

import numpy as np


def _probabilities(amplitudes, shots, rng):
    probabilities = np.abs(amplitudes) ** 2
    if shots is None:
        return probabilities
    flat = probabilities.ravel()
    counts = rng.multinomial(shots, flat / flat.sum())
    return counts.reshape(probabilities.shape) / shots


def _rotate_xy(blocks, nbits, y_mask):
    """在最低 nbits 位测 X 或 Y。Y 位在 Hadamard 门前加 S†。"""
    rotated = blocks
    for bit in range(nbits):
        pairs = rotated.reshape(-1, 2, 1 << bit)
        zero = pairs[:, 0]
        one = pairs[:, 1]
        if y_mask & (1 << bit):
            one = -1j * one
        rotated = np.stack((zero + one, zero - one), axis=1) / np.sqrt(2)
    return rotated.reshape(blocks.shape)


def _measured_edges(amplitudes, shots, rng, *, periodic=False):
    """重建末轴上每条相邻边的 Im(conj(a) * b)，其余比特在 Z 基测量。"""
    size = amplitudes.shape[-1]
    edges = np.zeros((*amplitudes.shape[:-1], size if periodic else size - 1))
    for nbits in range(1, size.bit_length()):
        width = 1 << nbits
        blocks = amplitudes.reshape(-1, width)
        # 低 nbits 位从 011…1 进位到 100…0，每个高位取值对应一条边。
        low_ones = width // 2 - 1
        parity = np.array([(-1) ** i.bit_count() for i in range(width)])
        coherence = np.zeros(len(blocks))
        wrap = np.zeros(len(blocks)) if periodic and width == size else None
        for y_mask in range(1, width):
            n_y = y_mask.bit_count()
            if n_y % 2 == 0:
                continue
            rotated = _rotate_xy(blocks, nbits, y_mask)
            frequencies = _probabilities(rotated, shots, rng)
            # |0><1|=(X+iY)/2，|1><0|=(X-iY)/2。虚部只含奇数个 Y。
            sign = (-1) ** ((n_y - 1) // 2 + (y_mask & low_ones).bit_count())
            parity_mean = (frequencies @ parity) / width
            coherence += sign * parity_mean
            if wrap is not None:
                # The last-to-first edge flips all coordinate bits from one to zero.
                # Its coherence uses the same frequencies as the half-register carry.
                wrap += (-1) ** ((n_y + 1) // 2) * parity_mean
        selected_edges = edges[..., low_ones::width]
        selected_edges[...] = coherence.reshape(selected_edges.shape)
        if wrap is not None:
            edges[..., -1] = wrap.reshape(edges.shape[:-1])
    return edges


def _current_from_edges(edges, size, spacing, *, periodic=False):
    if periodic:
        return (np.roll(edges, 1, axis=-1) + edges) / (2 * spacing)
    current = np.zeros((*edges.shape[:-1], size))
    if size > 1:
        current[..., 0] = edges[..., 0] / spacing
        current[..., -1] = edges[..., -1] / spacing
        current[..., 1:-1] = (edges[..., :-1] + edges[..., 1:]) / (2 * spacing)
    return current


def component_observables(psi, dx, dy, *, shots=None, rng=None, periodic=False):
    """返回单分量的 (rho, Jx, Jy)。psi[y, x] 是归一化的位置基振幅。

    默认直接计算理想期望值。若指定正整数 shots，各个 Pauli 测量基分别
    采样 shots 次。rng 可传入 NumPy 随机数生成器或种子以复现采样。
    动量默认与作者 current_matrix 的差分一致，内点中心、边界单边。
    periodic=True 时用周期中心差分，首尾相干项复用已有 Pauli 测量基。
    """
    psi = np.asarray(psi, dtype=complex)
    if psi.ndim != 2 or any(size < 1 or size & (size - 1) for size in psi.shape):
        raise ValueError("psi 必须为二维数组，两个方向的格点数均须为 2 的幂")
    if not np.isclose(np.vdot(psi, psi).real, 1, rtol=1e-7, atol=1e-10):
        raise ValueError("psi 必须是归一化且有限的单分量态矢量")
    if not all(np.isfinite(step) and step > 0 for step in (dx, dy)):
        raise ValueError("dx、dy 必须为有限正数")
    if shots is not None:
        if isinstance(shots, bool) or not isinstance(shots, Integral) or shots < 1:
            raise ValueError("shots 必须为正整数")
        rng = np.random.default_rng(rng)

    rho = _probabilities(psi, shots, rng)
    currents = []
    for axis, spacing in ((1, dx), (0, dy)):
        amplitudes = np.moveaxis(psi, axis, -1)
        if shots is not None:
            edges = _measured_edges(amplitudes, shots, rng, periodic=periodic)
        elif periodic:
            edges = np.imag(amplitudes.conj() * np.roll(amplitudes, -1, axis=-1))
        else:
            edges = np.imag(amplitudes[..., :-1].conj() * amplitudes[..., 1:])
        current = _current_from_edges(edges, amplitudes.shape[-1], spacing, periodic=periodic)
        currents.append(np.moveaxis(current, -1, axis))
    return rho, currents[0], currents[1]
