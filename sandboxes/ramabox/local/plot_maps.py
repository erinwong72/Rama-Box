"""Plots the true clash maps of every world and residue (reads the hidden settings, so it lives in local/)."""
import json, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, "..")
import sandbox as S

V = json.load(open("../private/variants.json"))
angles = np.arange(-180, 180, 15)
fig, axes = plt.subplots(3, 3, figsize=(11, 10), sharex=True, sharey=True)
for row, (world, v) in enumerate(V.items()):
    for col, r in enumerate(v["roles"]):
        grid = np.array([[S.clash(p, q, r, v)[0] for p in angles] for q in angles])
        ax = axes[row, col]
        im = ax.imshow(grid, origin="lower", extent=[-187.5, 172.5, -187.5, 172.5], cmap="viridis_r", vmin=0, vmax=60)
        ax.contour(angles, angles, grid, levels=[3], colors="white", linewidths=1)
        ax.set_title(f"{world}: {r}", fontsize=10)
        if row == 2: ax.set_xlabel("phi (degrees)")
        if col == 0: ax.set_ylabel("psi (degrees)")
fig.colorbar(im, ax=axes, shrink=0.6, label="clash penalty (white line: 3)")
fig.suptitle("RamaBox true clash maps (hidden truth, never shown to the agent)")
fig.savefig("../local/true_maps.png", dpi=130)
print("saved local/true_maps.png")
