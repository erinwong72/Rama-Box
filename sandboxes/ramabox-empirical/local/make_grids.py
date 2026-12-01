"""Turns the Top8000 Ramachandran contour grids (Richardson Lab, github.com/rlabduke/reference_data) into private/grids.npz."""
import numpy as np
SRC = "/home/user/rlabduke/reference_data/Top8000/Top8000_ramachandran_pct_contour_grids/rama8000-{}.data"
FILES = {"general": "general-noGPIVpreP", "glycine": "gly-sym", "transpro": "transpro",
         "cispro": "cispro", "prepro": "prepro-noGP", "ileval": "ileval-nopreP"}
out = {}
for key, name in FILES.items():
    a = np.loadtxt(SRC.format(name), comments="#")
    grid = np.full((180, 180), a[:, 2].min())          # missing points are the floor value
    i = np.round((a[:, 0] + 179) / 2).astype(int)
    j = np.round((a[:, 1] + 179) / 2).astype(int)
    grid[i, j] = a[:, 2]
    out[key] = grid
    print(key, grid.shape, grid.min(), grid.max())
np.savez_compressed("../private/grids.npz", **out)
