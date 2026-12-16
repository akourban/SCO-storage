import numpy as np
import matplotlib.pyplot as plt

err_rel = np.loadtxt("erreurs_apres.csv", delimiter=",", skiprows=1, usecols=5) * 100

plt.figure(figsize=(5, 5))  

plt.boxplot(err_rel, showmeans=True, whis=(0, 100))
plt.xticks([1], ["MCES vs Dyprosco (4x4)"])
plt.ylabel("Erreur relative (%)")
plt.title("Distribution de l'erreur relative (514 états)")
plt.grid(axis="y")

plt.savefig("boxplot_mces_4x4.png", bbox_inches="tight", dpi=150)
plt.show()