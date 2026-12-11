### Explication au regard de l'article de J. Linares des étapes du MCES et des variables du code source

Les étapes 3 à 6 sont répétées `NBRE_D` fois (un « Monte Carlo stage » par répétition).

#### Les étapes du code

1. **Préparation** : `ligcol` associe chaque numéro de site à sa ligne et sa colonne. `init_config` tire chaque spin à −1 ou +1 (probabilité 1/2), puis calcule `nhs`, `s` et `nhsc`.
2. **Initialisation du biais** : `init_densite` pose `d = 1` partout.
3. **Remise à zéro** : toutes les cases de `h` repassent à 1.
4. **Monte Carlo stage** : on répète `NPAS_MC` fois : tirer un site, calculer l'état proposé (`nhsnew`, `snew`, `nhscnew`), accepter le retournement avec la probabilité min(1, `d[idx]` / `d[idx_new]`), puis ajouter 1 à `h` pour l'état courant.
5. **Platitude** : on calcule l'écart-type relatif `etyrel` de `h`. Il est seulement affiché ; la boucle s'arrête après `NBRE_D` stages.
6. **Correction de d** : `d = d × h` (équation d_{i+1} ∝ d_i · H_i), puis normalisation pour que la somme de `d` vaille 2^N.
7. **Sauvegarde** : `imprimer` écrit les cases où `d != 1` dans `output4_4.csv`.

#### Les variables principales

| Variable | Rôle |
| --- | --- |
| `tab` | Spins ±1, entourés d'un cadre de zéros |
| `nhs` | Nombre de spins +1 ; m = 2·`nhs` − N |
| `s` | Somme des produits σᵢσⱼ sur les paires de voisins |
| `nhsc` | Nombre de spins +1 sur le bord de la grille |
| `d` | Densité d'états d(`nhs`, `s`, `nhsc`), rangée dans un tableau 1D |
| `h` | Histogramme du stage courant (et non le champ h de l'article) |
| `NPAS_MC`, `NBRE_D` | Tentatives par stage et nombre de stages |

Les fonctions `size_2D`, `index_2D` et `indice_etat` convertissent (`nhs`, `s`, `nhsc`) en une position dans le tableau 1D.