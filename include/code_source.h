#ifndef CODE_SOURCE_H
#define CODE_SOURCE_H

#include <stdio.h>
#include <math.h>
#include <stdlib.h>

#define NL 4
#define NC 4
#define NSITES NL*NC

#define nhsc_max (NC*2+(NL-2)*2)
#define S_MAX   (NL*(NC-1)+NC*(NL-1))



#define NBRE_D 500
#define NPAS_MC 60000
#define ETYREL 0.01

extern int nhs,s,nhsc;
extern int sizeC, smax, size2D;
extern double etyrel;

extern double *d;
extern int tab[NL+2][NC+2], lig[NSITES+1], col[NSITES+1];

void init_config();
void init_densite();
void ligcol();
void montecarlo();
void imprimer();
int size_2D(int n1, int n2, int sizeC);
int index_2D(int m, int s, int c, int n, int sizeC, int smax, int size2D);
int indice_etat(int m, int s, int c);

#endif 

// Faire un historique des ecarts types trouvé et ensuite faire un graphique
// pour en montrer l'évolution
