#include "Polynome.h"

Polynome Polynome::prodNaif(const Polynome& P) {
    int taille = this->size() + P.size();
    FTVector coefProd(taille);

    for (int i=0; i<taille; i++) {
        Complexe ci = Complexe(0,0);
        for (int k=0; k<i; k++) {
            ci += (*this)[k] * P[i-k];
        }
        coefProd[i] = ci;
    }

    return Polynome(coefProd);
}

Polynome Polynome::operator*(const Polynome& Q) {
    // Recherche de la plus petite puissance de 2 n tq n >= deg this + deg Q + 1
    int taille = (this->size() + Q.size()) - 1;   // deg P + deg Q + 1
    int n = 1;
    while (n < taille) n *= 2;

    FTVector Ptilde(coefPoly, n), PQilde(Q.coefPoly, n), prod(n);
    Ptilde = Ptilde.FFT();
    PQilde = PQilde.FFT();
    for (int i = 0; i < n; i++)
        prod[i] = Ptilde[i] * PQilde[i];

    prod = prod.IFT();
    prod.resize(taille);

    return Polynome(prod);
}