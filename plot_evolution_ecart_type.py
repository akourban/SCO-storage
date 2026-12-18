import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt("historique_etyrel.csv", delimiter=",", skiprows=1, ndmin=2)

npas = data[:, 0]
nbre_d = data[:, 1]
etyrel = data[:, 2]

plt.figure(figsize=(8, 5))

for val in np.unique(npas):
    mask = (npas == val)
    x = nbre_d[mask]
    y = etyrel[mask]

    ordre = np.argsort(x)
    plt.plot(x[ordre], y[ordre], marker="o", label=f"NPAS_MC = {int(val)}")

plt.xscale("log")
plt.yscale("log")
plt.ylim(1e-2, 2.0)
plt.xlabel("NBRE_D")
plt.ylabel("Écart-type relatif")
plt.title("Évolution de l'écart-type relatif")
plt.grid(True, which="both", linestyle="--", alpha=0.5)
plt.legend()

plt.savefig("evolution_etyrel.png")
plt.show()