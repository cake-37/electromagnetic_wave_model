
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation


rows = [l.replace(",", "").split() for l in open("out.txt")]
data = np.array(rows, dtype=float)

E = data[:, 0::2]
H = data[:, 1::2]


N, f, c0, j_metal = np.loadtxt("config.txt")
N = int(N)
j_metal = int(j_metal)

dx = c0 / f / N

j_metal = 150

Ex = np.arange(E.shape[1]) * dx
Hx = (np.arange(H.shape[1]) + 0.5) * dx


fig, (axE, axH) = plt.subplots(
    2, 1,
    sharex=True,
    figsize=(9, 6)
)

lineE, = axE.plot(Ex, E[0])
lineH, = axH.plot(Hx, H[0])

axE.axvline(j_metal * dx, color="r", ls="--")
axH.axvline(j_metal * dx, color="r", ls="--")

axE.set_ylim(-1.2, 1.2)
axH.set_ylim(-1.2 / 377, 1.2 / 377)

axE.set_ylabel("E, В/м")
axH.set_ylabel("H, А/м")
axH.set_xlabel("x, м")

axE.grid()
axH.grid()

def update(k):
    lineE.set_ydata(E[k])
    lineH.set_ydata(H[k])

    axE.set_title(f"Шаг времени: {k}")

    return lineE, lineH

ani = FuncAnimation(
    fig,
    update,
    frames=len(E),
    interval=40,
    blit=False
)

plt.tight_layout()
plt.show()
