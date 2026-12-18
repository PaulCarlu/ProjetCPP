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
   //Polynome P1P2(P1*P2);
   //Polynome P2P1(P2*P1);
   Polynome P1P2p(prod2PolyFFT(P1,P2));
   Polynome P2P1p(prod2PolyFFT(P2,P1));
   //
   // Ajouter des appels de fonctions permettant la validation du resultat,
   // notamment des fonctions d'affichage des polynomes.
   //
}


int main()
{
   FTVector U(4);
   U.modif(0,1);
   U.modif(1,1);
   U.modif(2,1);
   U.modif(3,1);

   FTVector V(4);
   V.modif(0,2);
   V.modif(1,2);
   V.modif(2,2);
   V.modif(3,2);

   Polynome P1(U), P2(V);
   Polynome P2P1p(prod2PolyFFT(P1,P2));
   P2P1p.affiche("P1*P2");
}