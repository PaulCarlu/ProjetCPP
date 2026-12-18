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