/* 28 fev 2017 entropic sampling version modifée:
"s" garder comme (s+S_MAX)/2 for 2D rectangular NLxNC avec NC>=NL
(nhs,s,nhsc) en travaillant avec un réseau (NL+2)*(NC+2) */
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include "code_source.h"

int nhs,s,nhsc;
int sizeC, smax, size2D;

double *d = NULL;
int tab[NL+2][NC+2], lig[NSITES+1], col[NSITES+1];


int size_2D(int n1, int n2, int sizeC){
  int n, smax, ll, rs;
  n = n1*n2;
  if (sizeC<n2+2*n1) sizeC = n2+2*n1; // default value of sizeC for algorithm
  smax = n1*(n2-1)+n2*(n1-1);
  rs=smax%4;
  if (rs!=0) smax=smax+(4-rs);//necessary for even number n
  
  if (n%2 == 0){
    ll = n/2-1;
    return 4*ll*(ll+1)*sizeC + smax*sizeC + (n+1)*sizeC ;
  }
  else {
    ll = (n-1)/2-1; 
    return 4*ll*(ll+1)*sizeC + 2*smax*sizeC + (n+1)*sizeC;
  }
}

int index_2D(int m, int s, int c, int n, int sizeC, int smax, int size2D){
  int k;
  int sizeP1, ll;
  int ii,kk;
  
  if (s==0){
    k = size2D - (n+1)*sizeC + m*sizeC + c ;
  } else {
    if (n%2 == 0){
      ll = n/2-1;
      sizeP1 = 2*ll*(ll+1)*sizeC;
      if (m < (n/2)+1){
        if ((s<=4*m)&&(s<=smax)){ 
          k = 2*(m-1)*((m-1)+1)*sizeC + (s-1)*sizeC + c;
        } else {
          k = -1;
        }
      } else {
        ii = (m-1-n/2);
        kk = 2*(ll*(ll+1)-(ll-ii)*(ll-ii+1));

        if (s<=4*(n-m)){
          k = sizeP1 + (smax)*sizeC + kk*sizeC + (s-1)*sizeC + c;
        } else {
          k=-1;
	      }
      }
    } else {
      ll = (n-1)/2-1;
      sizeP1 = 2*ll*(ll+1)*sizeC;
      sizeP1 += smax*sizeC;
      if (m <= (n-1)/2){
        if ((s<=4*m)&&(s<=smax)){
          k = 2*(m-1)*((m-1)+1)*sizeC + (s-1)*sizeC + c;
        } else {
	        k=-1;
        }
      } else if (m == (n-1)/2+1) {
        if (s<=smax){
          k = sizeP1 + (s-1)*sizeC + c;
        }
        else{
          k=-1;
        }
      } else {
        ii = (m-2-(n-1)/2);
        kk = 2*(ll*(ll+1)-(ll-ii)*(ll-ii+1));
        if (s<=4*(n-m)){
          k = sizeP1 + smax*sizeC + kk*sizeC + (s-1)*sizeC + c;
        } else {
          k=-1;
        }
      }
    }
    //if (k>=(size2D-(n+1)*sizeC)) fprintf(stderr, "ERROR out of triangle %d > %d \n",k, size2D-(n+1)*sizeC);
  }
  //if (k==-1) fprintf(stderr, "ERROR out of triangle %d = (%d,%d,%d)  \n",k,m,s,c);
  return k;
}

static int indice_etat(int m, int s, int c){
  if (m<0||m>NSITES||s<-S_MAX||s>S_MAX||(S_MAX-s)%2!=0||c<0||c>=sizeC){
    return -1;
  }

  int ss = (S_MAX-s)/2;
  int k = index_2D(m, ss,c, NSITES,sizeC,smax,size2D);
  
  if (k >= 0 && k < size2D){
    return k;
  } else {
    return -1;
  }
}

void init_config(){
  int i,j,s_v;
  nhs=0;
  s=0;
  nhsc=0;

  for (size_t i=0;i<=NL+1;i++)
    for (size_t j=0;j<=NC+1;j++)
      tab[i][j]=0;

  for (size_t i=1;i<=NL;i++)
    for (size_t j=1;j<=NC;j++){
      tab[i][j]=-1;

      if (((double)rand()/(RAND_MAX+1.)) >= 0.5){
        tab[i][j]=1;
        nhs++;
      }
    }
    for (size_t i=1;i<=NL;i++)
      for (size_t j=1;j<=NC;j++){
        s_v=tab[i+1][j]+tab[i-1][j]+tab[i][j+1]+tab[i][j-1];
        s=s+tab[i][j]*s_v ;
      }
      
      s=s/2;

    for (size_t j=1;j<=NC;j++){
      if (tab[1][j] == 1) nhsc ++;
      if (tab[NL][j] == 1) nhsc++;  
    }

    for (size_t i=2;i<=NL-1;i++){
      if (tab[i][1]==1) nhsc++;
      if (tab[i][NC] ==1) nhsc++;
    }

    for (size_t i=0;i<=NL+1;i++){
      printf (" \n ");
      for (size_t j=0;j<=NC+1;j++)
        printf( "%3d ", tab[i][j]);
    }
 }

void init_densite(){
   int i,j,k;
   for (size_t msc=0; msc < size2D; msc++){
    d[msc] = 1.;
   }
}

void ligcol(){
  int i,j,k,ii;
  ii=1;
  for (size_t i=1;i<=NL;i++){
    for (size_t j=1;j<=NC;j++){
      lig[ii]=i;
      col[ii]=j;
      ii++;
    }
  }
}

void imprimer(){
  int i,j,k,n1=0,msc;
  FILE *sortie;

  sortie=fopen("r6_6_mod.dat","w+");

  if (sortie==NULL){
    printf("erreur à l'ouverture");
    exit(1);
  }

  for (size_t i=0;i<=NSITES;i++)
    for (size_t j=0;j<=S_MAX;j++)
      for (size_t k=0;k<=nhsc_max;k++){
        msc=index_2D(i,j,k,NSITES,sizeC,smax,size2D);
        if (msc>=0 && msc<size2D && d[msc]!=1.)
          n1++;
      }

  fprintf(sortie,"%d\n",n1);
  printf(" \n nombre de lignes de densité %d\n",n1);

  for (size_t i=0;i<=NSITES;i++)
    for (size_t j=0;j<=S_MAX;j++)
      for (size_t k=0;k<=nhsc_max;k++){
        msc=index_2D(i,j,k,NSITES,sizeC,smax,size2D);
        if (msc>=0 && msc<size2D && d[msc]!=1.){
          fprintf(sortie," %zu %zu %zu %zu %zu %zu %15.3f\n ",
                  i,S_MAX-2*j,k,2*i-NSITES,S_MAX-2*j,
                  2*k-nhsc_max,d[msc]);
        }
      }

  msc=indice_etat(NSITES,S_MAX,nhsc_max);
  if (msc>=0)
    printf("%d %d %15.3f\n",NSITES,S_MAX,d[msc]);

  fclose(sortie);
}

 void montecarlo (){
  int icount=1,i,j,k,is_v,snew,nhsnew,nhscnew,nbre;
  int nrun, irun;
  double r,proba;
  double *h= malloc((size_t)size2D * sizeof(*h));
  if (h==NULL){
    fprintf(stderr,"erreur lors du malloc de h\n");
    exit(1);
  }
  double moycarr,carmoy,ety,etyrel,som_h,scar_h,nval,moy,som_d;

  printf("\navant while nhs, s, nhsc \n %d %d %d ",nhs,s,nhsc);

  while (icount<= NBRE_D){
    /* RAZ de l'histogramme h */
    for (size_t msc=0; msc < size2D; msc++){
      h[msc]=1.;
    }

     /* NPAS_MC*NSITES pas pour construire h[][] en utilisant d[][] */
      /*if (icount==1)
         nrun=NPAS_MC*NSITES*10;
        else
        */
    nrun=NPAS_MC;

    for (irun=1;irun<=nrun;irun++){
      nbre=1+rand()/(RAND_MAX+1.) *(NSITES-1+1);/* nbre au hazard entre 0 et NSITES-1 */
      i=lig[nbre];
      j=col[nbre];
      /*printf (" nbre: %d  i: %d  j: %d \n",nbre, i, j);  */


      is_v=tab[i+1][j]+tab[i-1][j]+tab[i][j+1]+tab[i][j-1];
      snew=s-2*is_v*tab[i][j];
      nhsnew=nhs-tab[i][j];
      nhscnew=nhsc;
      if (i==1 || i==NL){
        nhscnew=nhsc-tab[i][j] ;
      }else if (j==1 || j==NC){
        nhscnew=nhsc-tab[i][j] ;
      }

      int idx = indice_etat(nhs,s,nhsc);
      int idx_new = indice_etat(nhsnew,snew,nhscnew);

      if (idx<0 ||idx_new<0){
        fprintf(stderr, "hors limite\n");
        free(h);
        exit(1);
      }
      
      if (d[idx] >= d[idx_new]){
        tab[i][j]=-tab[i][j];
        nhs=nhsnew;
        s=snew;
        nhsc=nhscnew;
        idx = idx_new;
      }else{
        proba=d[idx]/d[idx_new] ;
        r=(double)rand()/(RAND_MAX+1.) ;
        if ( r < proba ){
          tab[i][j]=-tab[i][j];
          nhs=nhsnew;
          s=snew;
          nhsc=nhscnew;
          idx = idx_new;
        }
      }
      h[idx] +=1.;
    }

         /* on regarde h */
    som_h=0.;
    scar_h=0.;
    nval=0.;
    for (size_t msc=0; msc < size2D; msc++){
      if (h[msc]!=1){
        nval++;
        som_h+=h[msc];
        scar_h+=h[msc]*h[msc];
      }
    }

    moy=som_h/nval;
    moycarr=scar_h/nval;
    carmoy=moy*moy;
    ety=moycarr-carmoy;
    etyrel=sqrt(fabs(ety))/moy;
    printf("\n étape n°%d, écart-type relatif=%lf \n",icount,etyrel);
    som_d=0;


    /* on améliore d */
    for (size_t msc=0; msc < size2D; msc++){
      d[msc]*=h[msc];
      if (d[msc]!=1){
        som_d+=d[msc];
      }
    }

    for (size_t msc=0; msc < size2D; msc++){
      if (d[msc]!=1){
        d[msc]=d[msc]/som_d;
        d[msc] = d[msc]*pow(2,NSITES);
      }
    }

    icount+=1;
  }
  free(h);
}
