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
   P1P2n.affiche("P1P2n");
   P2P1n.affiche("P2P1n");
   P1P2.affiche("P1P2");
   P2P1.affiche("P2P1");
   P1P2p.affiche("P1P2p");
   P2P1p.affiche("P2P1p");
}

int main()
{
    FTVector U(4);
    U.modif(0,1);
    U.modif(1,2);
    U.modif(2,3);
    U.modif(3,4);

    FTVector V(4);
    V.modif(0,1);
    V.modif(1,2);
    V.modif(2,3);
    V.modif(3,4);

    testProdPol(U,V);

   /*
   //--> construire deux vecteurs V1 et V2 de longueur 16
   //    selon vos outils de la classe FTVector.
   FTVector V1(16), V2(16);
   testProdPol(V1,V2);
   //
   //--> construire deux vecteurs V3 et V4 de longueur 11
   //    selon vos outils de la classe FTVector.
   FTVector V3(11), V4(11);
   testProdPol(V3,V4);
   //
   */
}