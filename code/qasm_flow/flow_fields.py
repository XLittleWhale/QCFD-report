"""用密度和动量密度恢复速度与二维标量涡量。"""

import numpy as np


def velocity_and_vorticity(rho, jx, jy, dx, dy, *, periodic=False):
    """真空格点的速度及依赖未定义速度的涡量记为 NaN。"""
    ux = np.full(rho.shape, np.nan)
    uy = np.full(rho.shape, np.nan)
    np.divide(jx, rho, out=ux, where=rho > 0)
    np.divide(jy, rho, out=uy, where=rho > 0)
    if periodic:
        duy_dx = (np.roll(uy, -1, axis=1) - np.roll(uy, 1, axis=1)) / (2 * dx)
        dux_dy = (np.roll(ux, -1, axis=0) - np.roll(ux, 1, axis=0)) / (2 * dy)
    else:
        duy_dx = np.gradient(uy, dx, axis=1)
        dux_dy = np.gradient(ux, dy, axis=0)
    omega = duy_dx - dux_dy
    omega[rho <= 0] = np.nan
    return ux, uy, omega
