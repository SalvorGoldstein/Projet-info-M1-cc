import glob
import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FFMpegWriter
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from scipy import ndimage
from skimage import measure

def oscillons(rho, a, dx, m=1.0, Mpl=1.0):
    peaks = (rho == ndimage.maximum_filter(rho, size=3, mode="wrap")) & (rho > 4.0 * rho.mean())
    pts = sorted(zip(*np.nonzero(peaks)), key=lambda p: -rho[p])
    used = np.zeros(rho.shape, dtype=bool)
    found = []
    for p in pts:
        lab, _ = ndimage.label(rho > 0.05 * rho[p])
        region = lab == lab[p]
        if region.sum() > 0.1 * rho.size or (region & used).any():
            continue
        used |= region
        M = rho[region].sum() * a**3 * dx**3
        found.append((p, m * M / Mpl**2))
    return found

def movie(N, dx=0.25, Mcr=0, level=None, output="oscillons.mp4"):
    files = glob.glob("data/phi*.dat")
    files.sort(key=lambda f: int(re.findall(r"\d+", f)[0]))
    tdata = np.loadtxt("data/time.dat", ndmin=2)

    fig = plt.figure()
    ax = fig.add_subplot(111, projection="3d")
    writer = FFMpegWriter(fps=10)

    with writer.saving(fig, output, dpi=150):
        for f, row in zip(files, tdata):
            t, a = row[0], row[2]
            rho = np.loadtxt(f)[:, 4].reshape(N, N, N)
            delta = rho / rho.mean() - 1
            lv = level if level is not None else delta.min() + 0.7 * (delta.max() - delta.min())

            osc = oscillons(rho, a, dx)
            masses = [M for _, M in osc]
            Mmax = max(masses) if masses else 0.0
            bh = [p for p, M in osc if M > Mcr]
            print("t", round(t, 1), "oscillons", len(osc), "max mass", round(Mmax, 3), "BH candidates", len(bh))

            ax.clear()
            ax.set_xlim(0, N)
            ax.set_ylim(0, N)
            ax.set_zlim(0, N)
            if delta.min() < lv < delta.max():
                verts, faces, _, _ = measure.marching_cubes(delta, level=lv)
                ax.add_collection3d(Poly3DCollection(verts[faces], facecolor="yellow", edgecolor="none"))
            for p in bh:
                ax.scatter(p[0], p[1], p[2], c="red", s=80)
            title = "t = " + str(round(t, 1)) + "   max M = " + str(round(Mmax, 2))
            if bh:
                title += "   BLACK HOLE CANDIDATE"
            ax.set_title(title)
            writer.grab_frame()
            plt.show()

movie(64)