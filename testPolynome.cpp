/* completer l'appel des headers et de la directive using, au besoin */
#include <iostream>
#include "FTVector.h"
#include "Polynome.h"

using namespace std;

void testProdPol(FTVector V1, FTVector V2)
{
   Polynome P1(V1), P2(V2);
   Polynome P1P2n(P1.prodNaif(P2));
   Polynome P2P1n(P2.prodNaif(P1));
   Polynome P1P2(P1*P2);
   Polynome P2P1(P2*P1);
   Polynome P1P2p(prod2PolyFFT(P1,P2));
   Polynome P2P1p(prod2PolyFFT(P2,P1));
   //
   // Ajouter des appels de fonctions permettant la validation du resultat,
   // notamment des fonctions d'affichage des polynomes.
   //
}


int main()
{
   //--> construire deux vecteurs V1 et V2 de longueur 16
   //    selon vos outils de la classe FTVector.
   FTVector V1(...), V2(...);
   testProdPol(V1,V2);
   //
   //--> construire deux vecteurs V3 et V4 de longueur 11
   //    selon vos outils de la classe FTVector.
   FTVector V3(...), V4(...);
   testProdPol(V3,V4);
   //
}