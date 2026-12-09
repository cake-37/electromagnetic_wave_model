import matplotlib.pyplot as plt
import numpy as np

t, W_vac, W_metal, Q_heat, P_loss = np.loadtxt("energy.txt", unpack=True)

t_ns = t * 1e9
W_vac_uJ = W_vac * 1e6
W_metal_uJ = W_metal * 1e6
Q_heat_uJ = Q_heat * 1e6

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9, 6), sharex=True)

# энергия системы в текущий момент времени
ax1.plot(
    t_ns,
    W_vac_uJ,
    label="Энергия поля в вакууме $W_{vac}$",
    color="royalblue",
    lw=2,
)
ax1.plot(
    t_ns,
    W_metal_uJ ,
    label="Энергия в скин-слое $W_{metal}$",
    color="darkorange",
    lw=2,
)
ax1.set_ylabel("Энергия, мкДж/м²")
ax1.set_title("Баланс энергии при скин-эффекте")
ax1.legend(loc="upper left")
ax1.grid(True, alpha=0.3)

# выделившееся тепло в скин-слое
ax2.plot(
    t_ns,
    Q_heat_uJ,
    label="Выделившееся тепло $Q = \\int \\sigma E^2 dx dt$",
    color="crimson",
    lw=2,
)
ax2.set_xlabel("Время t, нс")
ax2.set_ylabel("Тепловая энергия, мкДж/м²")
ax2.legend(loc="upper left")
ax2.grid(True, alpha=0.3)

plt.tight_layout()
plt.show()
