"""图 2、3 的分量权重。未知线路的物理归一化由调用者给定。"""

import re

import numpy as np


def vortex_weights(x, y):
    """按补充材料式 (S18)–(S20) 在物理网格计算 S+、S−。"""
    xx, yy = np.meshgrid(x, y)
    r2 = xx**2 + yy**2
    decay = np.exp(-((r2 / 9) ** 2))
    u = 2 * (xx + 1j * yy) * decay / (1 + r2)
    v = 1j * (r2 + 1 - 2 * decay) / (1 + r2)
    plus_density = np.abs(u) ** 2
    minus_density = np.abs(v) ** 4
    norm = plus_density + minus_density
    return {"p": np.sum(plus_density / norm), "m": np.sum(minus_density / norm)}


def component_weights(paths, x, y, weights):
    if weights is not None:
        values = np.asarray(weights, dtype=float)
        if values.shape != (len(paths),) or not np.all(np.isfinite(values) & (values >= 0)):
            raise ValueError("请为每条 QASM 按相同顺序给出一个有限非负权重")
        return values

    pattern = r"(diverging_flow|vortex_phi_[pm])_t[=_](0|pi_over_4|pi_over_2)\.qasm"
    cases = [re.fullmatch(pattern, path.name) for path in paths]
    if any(case is None for case in cases):
        if len(paths) == 1:
            return np.ones(1)
        raise ValueError("多条自定义线路需要用 --weights 指定各分量的物理权重")

    if len(x) != 32 or len(y) != 32:
        raise ValueError("论文线路的默认权重对应 32×32 网格")
    components = [case[1] for case in cases]
    if len(set(components)) != len(paths) or len({case[2] for case in cases}) != 1:
        raise ValueError("合并论文线路时请选择同一时刻的不同分量")
    if "diverging_flow" in components:
        if len(paths) != 1:
            raise ValueError("发散流是单分量算例")
        return np.ones(1)  # 图 2 发布的是总和为 1 的格点概率。
    weight = vortex_weights(x, y)
    return np.array([weight[component[-1]] for component in components])
