"""Draw examples/demo.png: one baseline, seven transformations into (0, 1).

Run from the package folder:  python examples/make_demo.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import unit_transform_dist as utd

OUT = Path(__file__).with_name("demo.png")

# (0, inf) maps share a Gamma(2.5) baseline; real-line maps use N(0, 0.8)
PANELS = [
    ("unit", "gamma", (2.5,), 1.0),
    ("rational", "gamma", (2.5,), 1.0),
    ("exponential", "gamma", (2.5,), 0.6),
    ("tanh", "gamma", (2.5,), 0.6),
    ("logit", "norm", (), 0.8),
    ("probit", "norm", (), 0.8),
    ("cloglog", "norm", (), 0.8),
]

y = np.linspace(0.001, 0.999, 999)
fig, axes = plt.subplots(2, 4, figsize=(12, 5.6), sharex=True)
for ax, (tr, base, shp, scale) in zip(axes.flat, PANELS):
    d = utd.make_unit_transform(base, shp, base_scale=scale, transform=tr)
    sample = d.rvs(size=4000, random_state=1)
    ax.hist(sample, bins=40, range=(0, 1), density=True, color="#cfe3f3", edgecolor="white")
    ax.plot(y, d.pdf(y), color="#1f5f99", lw=2)
    t = utd.get_transformation(tr)
    label = f"{base}({', '.join(str(s) for s in shp)}" + (", " if shp else "") + f"scale={scale})"
    ax.set_title(f"{tr}:  {t.formula}\nX ~ {label}", fontsize=9)
    ax.set_ylim(bottom=0)
    ax.spines[["top", "right"]].set_visible(False)

ax = axes.flat[-1]
ax.axis("off")
ax.text(0.0, 0.5, "Curve: density of Y = g(X)\nBars: 4000 draws from rvs()\n\n"
        "One scipy.stats baseline,\nseven maps into (0, 1)",
        transform=ax.transAxes, fontsize=10, va="center")
for ax in axes[1]:
    ax.set_xlabel("y")
fig.tight_layout()
fig.savefig(OUT, dpi=130)
print(f"wrote {OUT}")
