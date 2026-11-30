/*
Copyright ESIEE (2009) 

m.couprie@esiee.fr

This software is an image processing library whose purpose is to be
used primarily for research and teaching.

This software is governed by the CeCILL  license under French law and
abiding by the rules of distribution of free software. You can  use, 
modify and/ or redistribute the software under the terms of the CeCILL
license as circulated by CEA, CNRS and INRIA at the following URL
"http://www.cecill.info". 

As a counterpart to the access to the source code and  rights to copy,
modify and redistribute granted by the license, users are provided only
with a limited warranty  and the software's author,  the holder of the
economic rights,  and the successive licensors  have only  limited
liability. 

In this respect, the user's attention is drawn to the risks associated
with loading,  using,  modifying and/or developing or reproducing the
software by the user in light of its specific status of free software,
that may mean  that it is complicated to manipulate,  and  that  also
therefore means  that it is reserved for developers  and  experienced
professionals having in-depth computer knowledge. Users are therefore
encouraged to load and test the software's suitability as regards their
requirements in conditions enabling the security of their systems and/or 
data to be ensured and,  more generally, to use and operate it in the 
same conditions as regards security. 

The fact that you are presently reading this means that you have had
knowledge of the CeCILL license and that you accept its terms.
*/
/* Repris de Pink, hugues-talbot/pink@ec220f1ee8887220d7b8fb36c79cb2720843f9c3, src/lib/mcfah.c */
/* pink26: string literals translated into US English */
/* 
   Librairie mcfah :

   fonctions pour la gestion d'une file d'attente hierarchique

   Michel Couprie 1996
*/

/* un point d'une image F est reperee par son index */
/* dans le tableau mono-dimension ou les valeurs sont rangees */
/* par ligne, puis par colonne */

/* d'apres F. Meyer: "Un Algorithme Optimal de Ligne de Partage des Eaux" */

/* traitement des points "attardes" (ceux dont le niveau d'immersion a */
/* ete depasse: on utilise la variante suggeree par F. Meyer consistant */
/* a gerer une file speciale pour ces cas d'urgence, file plus prioritaire */
/* que toutes */

#include <stdio.h>
#include <stdint.h>
#include <sys/types.h>
#include <stdlib.h>
#include <mcfah.h>
#include "legacy_guard.h" /* pink26: abort hook */

/* #define TESTFah */
/* #define VERBOSE */

/* ==================================== */
Fah * CreeFahVide(
  index_t taillemax)
/* ==================================== */
{
  index_t i;
  Fah * L = (Fah *)calloc(1,4 * sizeof(index_t) + 
                          (NPRIO+4)*sizeof(FahElt *) + 
                          taillemax*sizeof(FahElt));
  if (L == NULL)
  {   fprintf(stderr, "CreeFahVide() : malloc failed\n");
      return NULL;
  }
  L->Max = taillemax;
  L->Util = 0;
  L->Maxutil = 0;
  L->Niv = 0;
  for (i = 0; i < taillemax - 1; i++)
    L->Elts[i].Next = &(L->Elts[i+1]);
  L->Elts[taillemax - 1].Next = NULL;
  L->Libre = &(L->Elts[0]);
  for (i = 0; i < NPRIO; i++)
    L->Tete[i]= NULL;
  L->Queue = NULL;
  L->QueueUrg = NULL;
  L->TeteUrg = NULL;
  return L;
} /* CreeFahVide() */

/* ==================================== */
void FahFlush(
  Fah * L)
/* ==================================== */
{
  index_t i;
  L->Niv = 0;
  L->Util = 0;
  for (i = 0; i < L->Max - 1; i++)
    L->Elts[i].Next = &(L->Elts[i+1]);
  L->Elts[L->Max - 1].Next = NULL;
  L->Libre = &(L->Elts[0]);
  for (i = 0; i < NPRIO; i++)
    L->Tete[i]= NULL;
  L->Queue = NULL;
  L->QueueUrg = NULL;
  L->TeteUrg = NULL;
} /* FahFlush() */

/* ==================================== */
int32_t FahVide(
  Fah * L)
/* ==================================== */
{
  return ((L->QueueUrg == NULL) && (L->Queue == NULL));
} /* FahVide() */

/* ==================================== */
int32_t FahVideUrg(
  Fah * L)
/* ==================================== */
{
  return (L->QueueUrg == NULL);
} /* FahVideUrg() */

/* ==================================== */
int32_t FahVideNiveau(
  Fah * L,
  int32_t niv)
/* ==================================== */
{
  printf("FahVideNiveau: meaningless with the impure version of mcfah\n");
  /* pink26: exit() replaced by the abort hook (see legacy_guard.h) */
  P26_LEGACY_ABORT("FahVideNiveau: meaningless with the impure version of mcfah");
} /* FahVideNiveau() */

/* ==================================== */
int32_t FahNiveau(
  Fah * L)
/* ==================================== */
{
  if ((L->QueueUrg == NULL) && (L->Queue == NULL))
  {
    fprintf(stderr, "error: empty Fah\n");
    /* pink26: exit() replaced by the abort hook (see legacy_guard.h) */
    P26_LEGACY_ABORT("error: empty Fah");
  }
  return L->Niv;
} /* FahNiveau() */

/* ==================================== */
index_t FahPop(
  Fah * L)
/* ==================================== */
{
  index_t V;
  FahElt * FE;
  if ((L->QueueUrg == NULL) && (L->Queue == NULL))
  {
    fprintf(stderr, "error: empty Fah\n");
    /* pink26: exit() replaced by the abort hook (see legacy_guard.h) */
    P26_LEGACY_ABORT("error: empty Fah");
  }

  L->Util--;
  if (L->QueueUrg != NULL)
  {
    V = L->QueueUrg->Point;
    FE = L->QueueUrg->Next;
    L->QueueUrg->Next = L->Libre;
    L->Libre = L->QueueUrg;
    L->QueueUrg = FE;
    if (L->QueueUrg == NULL) L->TeteUrg = NULL;
    return V;
  }

  if (L->Queue == L->Tete[L->Niv]) /* on se prepare a effacer le dernier */
  {                                /* element du niveau courant: il faut */
    L->Tete[L->Niv] = NULL;        /* annuler le pointeur de tete */
    do (L->Niv)++;                 /* et incrementer le niveau */
    while ((L->Niv < NPRIO)          
            && (L->Tete[L->Niv] == NULL));
  }
  V = L->Queue->Point;
  FE = L->Queue->Next;
  L->Queue->Next = L->Libre;
  L->Libre = L->Queue;
  L->Queue = FE;
  return V;
} /* FahPop() */
  
/* ==================================== */
index_t FahFirst(
  Fah * L)
/* ==================================== */
{
  if ((L->QueueUrg == NULL) && (L->Queue == NULL))
  {
    fprintf(stderr, "error: empty Fah\n");
    /* pink26: exit() replaced by the abort hook (see legacy_guard.h) */
    P26_LEGACY_ABORT("error: empty Fah");
  }

  if (L->QueueUrg != NULL) return L->QueueUrg->Point;
  return L->Queue->Point;
} /* FahFirst() */
  
/* ==================================== */
void FahPush(
  Fah * L,
  index_t Po,
  int32_t Ni)
/* ==================================== */
{
  if (L->Libre == NULL)
  {
    fprintf(stderr, "error: full Fah\n");
    /* pink26: exit() replaced by the abort hook (see legacy_guard.h) */
    P26_LEGACY_ABORT("error: full Fah");
  }
  if (Ni >= NPRIO)
  {
    fprintf(stderr, "error: level = %d; max allowed = %d\n", Ni, NPRIO-1);
    /* pink26: exit() replaced by the abort hook (see legacy_guard.h) */
    P26_LEGACY_ABORT("error: bad Fah level");
  }

  L->Util++;
  if (L->Util > L->Maxutil) L->Maxutil = L->Util;
  if (L->Queue == NULL)    /* insertion dans une Fah vide */
  {
    L->Queue = L->Libre;
    L->Libre = L->Libre->Next;
    L->Queue->Point = Po;
    L->Niv = Ni;
    L->Queue->Next = NULL;
    L->Tete[Ni] = L->Queue;
  } /* if Fah Vide */
  else if (Ni < L->Niv)         /* si niveau depasse alors liste d'urgence */
  {
    if (L->QueueUrg == NULL)    /* insertion dans une liste d'urgence vide */
    {
      L->QueueUrg = L->Libre;
      L->Libre = L->Libre->Next;
      L->QueueUrg->Point = Po;
      L->QueueUrg->Next = NULL;
      L->TeteUrg = L->QueueUrg;
    } /* if L->QueueUrg */
    else
    {
      FahElt * FE = L->TeteUrg->Next;
      L->TeteUrg->Next = L->Libre;
      L->Libre = L->Libre->Next;
      L->TeteUrg = L->TeteUrg->Next;
      L->TeteUrg->Next = FE;
      L->TeteUrg->Point = Po;      
    }
  } /* fin traitement des cas d'urgence */
  else if (L->Tete[Ni] != NULL)   /* insertion dans la liste de niveau Ni */
  {
    FahElt * FE = L->Tete[Ni]->Next;
    L->Tete[Ni]->Next = L->Libre;
    L->Libre = L->Libre->Next;
    L->Tete[Ni] = L->Tete[Ni]->Next;
    L->Tete[Ni]->Next = FE;
    L->Tete[Ni]->Point = Po;      
  }
  else /* (L->Tete[Ni] == NULL) */
  {
    FahElt * FE;
    int32_t NiPrec = Ni;
    while ((NiPrec >= 0) && (L->Tete[NiPrec] == NULL)) NiPrec--; 
    if (NiPrec < 0)
    {
      fprintf(stderr, "error: Fah has no previous level\n");
      /* pink26: exit() replaced by the abort hook (see legacy_guard.h) */
      P26_LEGACY_ABORT("error: Fah has no previous level");
    }
    L->Tete[Ni] = L->Libre;
    L->Libre = L->Libre->Next;
    L->Tete[Ni]->Point = Po;
    FE = L->Tete[NiPrec]->Next;
    L->Tete[NiPrec]->Next = L->Tete[Ni];
    L->Tete[Ni]->Next = FE;
  }
} /* FahPush() */

/* ==================================== */
void FahTermine(
  Fah * L)
/* ==================================== */
{
#ifdef VERBOSE
  printf("Fah: usage rate: %g\n", (double)L->Maxutil / (double)L->Max);
#endif
  free(L);
} /* FahTermine() */

/* ==================================== */
void FahPrint(
  Fah * L)
/* ==================================== */
{
  int32_t i;
  FahElt * FE;
  if (FahVide(L)) {printf("[]\n"); return;}
  FE = L->QueueUrg;
  if (FE != NULL)
  {
    printf("Urg [ ");
    for (;FE != NULL; FE = FE->Next)
#ifdef MC_64_BITS
      printf("%lld ", (long long)FE->Point); /* pink26: cast, index_t is long on LP64 Linux */
#else
      printf("%d ", FE->Point);
#endif
    printf(" ]\n");
  }
  FE = L->Queue;
  for (i = L->Niv; i < NPRIO; i++)
    if (L->Tete[i] != NULL) 
    {
      printf("%d [ ", i);
      for (;FE != L->Tete[i]; FE = FE->Next)
#ifdef MC_64_BITS
        printf("%lld ", (long long)FE->Point); /* pink26: cast, index_t is long on LP64 Linux */
#else
        printf("%d ", FE->Point);
#endif
#ifdef MC_64_BITS
      printf("%lld ]\n", (long long)FE->Point); /* pink26: cast, index_t is long on LP64 Linux */
#else
      printf("%d ]\n", FE->Point);
#endif
      FE = FE->Next;
    }
} /* FahPrint() */

#ifdef TESTFah
void main()
{
  Fah * L = CreeFahVide(5);
  char r[80];
  int32_t p, n;

  do
  {
    printf("command (qUIT, PuSH, PoP, pRINT, v: test empty) > ");
    scanf("%s", r);
    switch (r[0])
    {
      case 'u':
        printf("level > ");
        scanf("%d", &n);
        printf("value > ");
        scanf("%d", &p);
        FahPush(L, p, n);
        break;
      case 'o': 
        printf("pop: %d\n", FahPop(L));
        break;
      case 'p': FahPrint(L); break;
      case 'v': 
        printf("empty: %d\n", FahVide(L));
        break;
      case 'q': break;
    }
  } while (r[0] != 'q');
  FahTermine(L);
}
#endif


