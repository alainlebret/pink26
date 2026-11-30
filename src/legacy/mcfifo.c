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
/* Repris de Pink, hugues-talbot/pink@ec220f1ee8887220d7b8fb36c79cb2720843f9c3, src/lib/mcfifo.c */
/* pink26: string literals translated into US English */
/* 
   Librairie mcfifo :

   fonctions pour la gestion d'une liste fifo

   Michel Couprie 1996
*/

#include <stdio.h>
#include <stdint.h>
#include <sys/types.h>
#include <stdlib.h>
#include <string.h>
#include <mcfifo.h>
#include "legacy_guard.h" /* pink26: abort hook */

/* ==================================== */
Fifo * CreeFifoVide(
  index_t taillemax)
/* ==================================== */
{
  Fifo * L = (Fifo *)calloc(1,sizeof(Fifo) + sizeof(index_t) * taillemax); /* sic (+1) */
  if (L == NULL)
  {   
#ifdef MC_64_BITS
    fprintf(stderr, "CreeFifoVide() : malloc failed : %lld bytes\n", (long long)(sizeof(Fifo) + sizeof(index_t) * taillemax)); /* pink26: cast, index_t is long on LP64 Linux */
#else
    fprintf(stderr, "CreeFifoVide() : malloc failed : %ld bytes\n", sizeof(Fifo) + sizeof(index_t) * taillemax);
#endif
    return NULL;
  }
  L->Max = taillemax+1;
  L->In = 0;
  L->Out = 0;
  return L;
}

/* ==================================== */
void FifoFlush(
  Fifo * L)
/* ==================================== */
{
  L->In = 0;
  L->Out = 0;
}

/* ==================================== */
int32_t FifoVide(
  Fifo * L)
/* ==================================== */
{
  return (L->In == L->Out);
}

/* ==================================== */
index_t FifoPop(
  Fifo * L)
/* ==================================== */
{
  index_t V;
  if (L->In == L->Out)
  {
    fprintf(stderr, "error: empty fifo\n");
    /* pink26: exit() replaced by the abort hook (see legacy_guard.h) */
    P26_LEGACY_ABORT("empty Fifo");
  }
  V = L->Pts[L->Out];
  L->Out = (L->Out + 1) % L->Max;
  return V;
}

/* ==================================== */
void FifoPushFirst(
  Fifo * L,
  index_t V)
/* ==================================== */
{
  L->Out = (L->Out - 1) % L->Max;
  L->Pts[L->Out] = V;
  if (L->In == L->Out)
  {
    fprintf(stderr, "error: full fifo\n");
    /* pink26: exit() replaced by the abort hook (see legacy_guard.h) */
    P26_LEGACY_ABORT("Fifo full");
  }
}
  
/* ==================================== */
void FifoPush(
  Fifo * L,
  index_t V)
/* ==================================== */
{
  L->Pts[L->In] = V;
  L->In = (L->In + 1) % L->Max;
  if (L->In == L->Out)
  {
    fprintf(stderr, "error: full fifo\n");
    /* pink26: exit() replaced by the abort hook (see legacy_guard.h) */
    P26_LEGACY_ABORT("Fifo full");
  }
}

/* ==================================== */
void FifoPrint(
  Fifo * L)
/* ==================================== */
{
  index_t i;
  if (FifoVide(L)) {printf("[]\n"); return;}
#ifdef MC_64_BITS
  printf("Fifo size: %lld \n",(long long)FifoTaille(L)); /* pink26: cast, index_t is long on LP64 Linux */
#else
  printf("Fifo size: %d \n",FifoTaille(L));
#endif
#ifdef MC_64_BITS
  printf("Max = %lld ; Out = %lld ; In = %lld\n", (long long)L->Max, (long long)L->Out, (long long)L->In); /* pink26: cast, index_t is long on LP64 Linux */
#else
  printf("Max = %d ; Out = %d ; In = %d\n", L->Max, L->Out, L->In);
#endif
  printf("[ ");
  for (i = L->Out; i != L->In; i = (i+1) % L->Max)
#ifdef MC_64_BITS
  printf("%lld ", (long long)L->Pts[i]); /* pink26: cast, index_t is long on LP64 Linux */
#else
  printf("%d ", L->Pts[i]);
#endif
  printf("]\n");
}

/* ==================================== */
void FifoTermine(
  Fifo * L)
/* ==================================== */
{
  free(L);
}

/* ==================================== */
index_t FifoTaille(
  Fifo * L)
/* ==================================== */
{
  if (L->In < L->Out)
     return (L->Max - (L->Out-L->In));
  else
     return (L->In - L->Out);
}

#ifdef TESTFIFO
void main()
{
  Fifo * L = CreeFifoVide(3);
  FifoPrint(L);
  if (FifoVide(L)) printf("FifoVide YES\n");
  FifoPush(L,1);
  FifoPrint(L);
  if (!FifoVide(L)) printf("FifoVide NO\n");
  FifoPush(L,2);
  FifoPrint(L);
  FifoPush(L,3);
  FifoPrint(L);
  printf("FifoPop %d expected 1\n", FifoPop(L));
  FifoPrint(L);
  FifoPushFirst(L,225);
  FifoPrint(L);
  printf("FifoPop %d expected by christophe 225\n", FifoPop(L));
  FifoPrint(L);
  FifoPush(L,4);
  FifoPrint(L);
  printf("FifoPop %d expected 2\n", FifoPop(L));
  FifoPrint(L);
  printf("FifoPop %d expected 3\n", FifoPop(L));
  FifoPrint(L);
  printf("FifoPop %d expected 4\n", FifoPop(L));
  FifoPrint(L);
  if (FifoVide(L)) printf("FifoVide YES\n");
}
#endif


