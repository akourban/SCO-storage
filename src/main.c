#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include "code_source.h"
#include "comparaison.h"
#define SEED 50

int main(){
  int i,j,k;
  srand(SEED);

  sizeC = nhsc_max+1;
  if (sizeC < NC + 2 * NL) sizeC = NC + 2 * NL;

  smax = S_MAX;
  if (smax % 4!=0) smax += 4 -(smax % 4);

  size2D = size_2D(NL,NC, sizeC);

  d = malloc((size_t)size2D * sizeof(*d));
  if (d==NULL){
    fprintf(stderr, "erreur lors du malloc de d\n");
    exit(1);
  }

 	init_config();
  init_densite();
  ligcol();

  montecarlo();
  imprimer();
  comparer_dyprosco("output-original-4x4.csv", "erreurs_avant.csv",etyrel);
  free(d);
  printf ( "FIN \n");

  return 0;
}