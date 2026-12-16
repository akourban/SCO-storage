#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "code_source.h"
#include "comparaison.h"

static int compare_double(const void *a, const void *b) {
    double da = *(const double *)a;
    double db = *(const double *)b;

    if (da < db) return -1;
    if (da > db) return 1;
    return 0;
}

void comparer_dyprosco(const char *file, const char *fichier_csv) {
    FILE *f = fopen(file, "r");
    if (f == NULL) {
        fprintf(stderr, "Le fichier %s n'existe pas ou le nom est incorrect\n", file);
        return;
    }

    FILE *csv = fopen(fichier_csv, "w");
    if (csv == NULL) {
        fprintf(stderr, "Impossible de creer le fichier %s\n", fichier_csv);
        fclose(f);
        return;
    }
    fprintf(csv, "M,s,C,exact,mces,err_rel\n");

    double *tab_err_rel = malloc(size2D * sizeof(double));
    if (tab_err_rel == NULL) {
        fprintf(stderr, "Erreur d'allocation memoire\n");
        fclose(f);
        fclose(csv);
        return;
    }

    int M, s_val, C;
    int nb_erreurs = 0;
    double x;
    double somme_diff2 = 0.0, somme_x2 = 0.0;
    double somme_err_abs = 0.0, somme_err_rel = 0.0;
    char ligne[256];

    while (fgets(ligne, sizeof(ligne), f) != NULL) {
        if (sscanf(ligne, "%d %d %d %lf", &M, &s_val, &C, &x) != 4)
            continue;

        int m = (M + NSITES) / 2;
        int c = (C + nhsc_max) / 2;
        int idx = indice_etat(m, s_val, c);

        double x_chapeau = 0.0;
        if (idx >= 0 && idx < size2D && d[idx] != 1.0) {
            x_chapeau = d[idx];
        }

        double erreur = x - x_chapeau;
        double err_rel = 0.0;
        if (x != 0.0) {
            err_rel = fabs(erreur) / fabs(x);
        }

        somme_err_abs += fabs(erreur);
        somme_err_rel += err_rel;
        somme_diff2 += erreur * erreur;
        somme_x2 += x * x;

        if (nb_erreurs < size2D) {
            tab_err_rel[nb_erreurs] = err_rel;
        }
        nb_erreurs++;

        fprintf(csv, "%d,%d,%d,%.6f,%.6f,%.8f\n", M, s_val, C, x, x_chapeau, err_rel);
    }

    fclose(f);
    fclose(csv);

    if (nb_erreurs > 0 && somme_x2 > 0.0) {
        qsort(tab_err_rel, nb_erreurs, sizeof(double), compare_double);

        double mediane;
        if (nb_erreurs % 2 == 1) {
            mediane = tab_err_rel[nb_erreurs / 2];
        } else {
            mediane = 0.5 * (tab_err_rel[nb_erreurs / 2 - 1] + tab_err_rel[nb_erreurs / 2]);
        }

        double err_avant = sqrt(somme_diff2) / sqrt(somme_x2);

        printf("Etats compares            : %d\n", nb_erreurs);
        printf("Erreur avant (L2)         : %.6f (%.3f %%)\n", err_avant, err_avant * 100.0);
        printf("Erreur absolue moyenne    : %.6f\n", somme_err_abs / nb_erreurs);
        printf("Erreur relative moyenne   : %.3f %%\n", (somme_err_rel / nb_erreurs) * 100.0);
        printf("Erreur relative mediane   : %.3f %%\n", mediane * 100.0);
        printf("Erreur relative min       : %.4f %%\n", tab_err_rel[0] * 100.0);
        printf("Erreur relative max       : %.3f %%\n", tab_err_rel[nb_erreurs - 1] * 100.0);
    }

    free(tab_err_rel);
}