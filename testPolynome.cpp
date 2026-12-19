/* completer l'appel des headers et de la directive using, au besoin */
#include <iostream>
#include "FTVector.h"
#include "Polynome.h"

using namespace std;

// Écart maximum (en module) entre deux polynômes
double ecartMax(const Polynome& A, const Polynome& B)
{
   if (A.size() != B.size()) return -1.0;   // tailles différentes : erreur
   double m = 0.0;
   for (size_t i = 0; i < A.size(); i++) {
      Complexe d = A[i] - B[i];
      double e = d.norm();
      if (e > m) m = e;
   }
   return m;
}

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

   // Validation
   cout << "ecart naif P1P2 / naif P2P1 (commutativite) : " << ecartMax(P1P2n, P2P1n) << endl;
   cout << "ecart naif / FFT (P1*P2)                    : " << ecartMax(P1P2n, P1P2)  << endl;
   cout << "ecart naif / FFT (P2*P1)                    : " << ecartMax(P1P2n, P2P1)  << endl;
   cout << "ecart naif / prod2PolyFFT                   : " << ecartMax(P1P2n, P1P2p) << endl;
   cout << "-----------------------------------------" << endl;
}

int main()
{  
   // Test 1 
   // P,Q = 1 + 2x + 3x2 + 4x3
   // attendu : 1 + 4x + 10x2 + 20x3 + 25x4 + 24x5 + 16x6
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

   cout << "=== Test 1 : polynome réel ===" << endl;
   cout << "attendu : 1 4 10 20 25 24 16" << endl;
   testProdPol(U,V);

   // Test 2 : coefficients complexes, calcul à la main
   // P = (1+i) + (2-i)x,  Q = i + (1+i)x
   // attendu : (-1+i), (1+4i), (3+i)
   FTVector A(2), B(2);
   A.modif(0, Complexe(1, 1));  A.modif(1, Complexe(2, -1));
   B.modif(0, Complexe(0, 1));  B.modif(1, Complexe(1, 1));
   cout << "=== Test 2 : produit complexe ===" << endl;
   cout << "attendu : (-1+i) (1+4i) (3+i)" << endl;
   testProdPol(A, B);

   // Test 3 : (1 + ix)(1 - ix) = 1 + x^2
   // attendu : 1, 0, 1
   FTVector C(2), D(2);
   C.modif(0, Complexe(1, 0));  C.modif(1, Complexe(0, 1));
   D.modif(0, Complexe(1, 0));  D.modif(1, Complexe(0, -1));
   cout << "=== Test 3 : (1+ix)(1-ix) ===" << endl;
   cout << "attendu : 1 0 1" << endl;
   testProdPol(C, D);

   // Test 4 : longueur 16 (puissance de 2), tous les coefficients à 1
   // attendu : 1, 2, ..., 15, 16, 15, ..., 2, 1  (31 coefficients)
   FTVector V1(16), V2(16);
   for (int k = 0; k < 16; k++) {
       V1.modif(k, Complexe(1, 0));
       V2.modif(k, Complexe(1, 0));
   }
   cout << "=== Test 4 : longueur 16, coefficients 1 ===" << endl;
   cout << "attendu : 1 2 ... 16 ... 2 1" << endl;
   testProdPol(V1, V2);

   // Test 5 : longueur 11 (pas une puissance de 2), tous les coefficients à 1
   // attendu : 1, 2, ..., 10, 11, 10, ..., 2, 1  (21 coefficients)
   FTVector V3(11), V4(11);
   for (int k = 0; k < 11; k++) {
       V3.modif(k, Complexe(1, 0));
       V4.modif(k, Complexe(1, 0));
   }
   cout << "=== Test 5 : longueur 11, coefficients 1 ===" << endl;
   cout << "attendu : 1 2 ... 11 ... 2 1" << endl;
   testProdPol(V3, V4);

   // Test 6 : longueur 11, coefficients complexes quelconques
   FTVector V5(11), V6(11);
   for (int k = 0; k < 11; k++) {
       V5.modif(k, Complexe(k, 1));
       V6.modif(k, Complexe(1, -k));
   }
   cout << "=== Test 6 : longueur 11, coefficients complexes ===" << endl;
   testProdPol(V5, V6);

   // Test : complexité algorithmique
   extern int compteurMul;
   cout << "m\tnaif\tnaif/m^2\tFFT\tattendu" << endl;
   for (int k = 1; k <= 10; k++) {
      int m = 1 << k;
      FTVector v(m);
      for (int i = 0; i < m; i++) v.modif(i, Complexe(1, 0));
      Polynome P(v), Q(v);

      compteurMul = 0;
      Polynome R1 = P.prodNaif(Q);
      int cNaif = compteurMul;

      compteurMul = 0;
      Polynome R2 = P * Q;
      int cFFT = compteurMul;

      int attendu = 3LL * m * (k + 1) + 2LL * m;
      cout << m << "\t" << cNaif << "\t" << (double)cNaif / ((double)m * m)
           << "\t\t" << cFFT << "\t" << attendu << endl;
   }
}