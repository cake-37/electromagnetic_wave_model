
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

axE.set_ylim(-100, 100)
axH.set_ylim(-100 / 377, 100 / 377)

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

pml_size = 40 
src_pos = 45

#выделение PML и позиции источника
for ax in (axE, axH):
    ax.axvspan(0, pml_size * dx, color='gray', alpha=0.2, label='PML')
    ax.axvspan((N - pml_size) * dx, N * dx, color='gray', alpha=0.2)
    ax.axvline(src_pos * dx, color='green', linestyle=':', label='Источник')

ani = FuncAnimation(
    fig,
    update,
    frames=len(E),
    interval=40,
    blit=False
)

plt.tight_layout()
plt.show()
