
# Optimisation du stockage de donnée d'un code Monte-Carlo pour le calcul de la densité d'état à transition de spin

## Composition du groupe
### Etudiants
+ Santiago Vargas Triana, 
+ Anissa Kourban Houssen Fassy  
### Encadrant  
+ Thomas Dufaud

## Description

On s’intéresse à la simulation numérique des nano-matériaux à transition de spin (SCO), et plus particulièrement au calcul de la densité d’état de tels matériaux par une méthode de Monte Carlo.

Le projet consiste dans un premier temps à porter une solution de stockage de donnée développée pour le code Dyprosco dans un code MCES pour la simulation de matériaux 2D.  Puis on proposera une solution pour le stockage de tableaux de densité d’état dans le cas de matériaux 3D. Au second semestre on adaptera ces solutions à la version parallèle du code MCES. 

## Compilation

Depuis la racine du projet :

```bash
mkdir build
cmake -B build
cmake --build build
```

## Exécution

Depuis la racine du projet :
```bash
./build/mces
```


