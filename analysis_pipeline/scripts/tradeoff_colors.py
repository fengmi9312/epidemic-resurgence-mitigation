"""Color fixed-intensity trade-off plots by the withdrawal threshold."""

import numpy as np


def reproduction_color_scale(reff):
    from matplotlib import colormaps
    from matplotlib.colors import TwoSlopeNorm

    # Leave room to read both regimes even for samples concentrated just above 1.
    lower = min(0.9, float(np.min(reff)))
    upper = max(1.1, float(np.max(reff)))
    return colormaps["managua"], TwoSlopeNorm(vcenter=1.0, vmin=lower, vmax=upper)


def mark_reproduction_threshold(colorbar):
    # Keep distances on the colorbar proportional to the reproduction number.
    colorbar.ax.set_yscale("linear")
    lower, upper = colorbar.mappable.get_clim()
    step = 0.1 if upper - lower <= 0.6 else 0.5
    indices = np.arange(np.ceil((lower - 1e-10) / step), np.floor((upper + 1e-10) / step) + 1)
    ticks = np.unique(np.r_[np.round(indices * step, 1), 1.0])
    colorbar.set_ticks(ticks, labels=[f"{tick:.1f}" for tick in ticks])
    colorbar.minorticks_off()
    for tick, label in zip(ticks, colorbar.ax.get_yticklabels(), strict=True):
        if tick == 1.0:
            label.set_fontweight("bold")
