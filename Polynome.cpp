#include "Polynome.h"
#include <iostream>

using namespace std;

// FONCTION : produit de polynome de façon "naïve"
Polynome Polynome::prodNaif(const Polynome& Q) const {
    size_t taille = this->size() + Q.size() - 1;
    FTVector coefProd(taille);
    coefProd.init(Complexe(0,0));

    for (size_t i=0; i < this->size(); i++) {
        for (size_t j=0; j < Q.size(); j++) {
            coefProd[i+j] += (*this)[i] * Q[j];
            compteurMul++;
        }
    }

    return Polynome(coefProd);
}

// FONCTION : produit de polynome en utilisant la FFT
Polynome Polynome::operator*(const Polynome& Q) const {
    // Recherche de la plus petite puissance de 2 n tq n >= deg this + deg Q + 1
    size_t taille = (this->size() + Q.size()) - 1;   // deg P + deg Q + 1
    size_t n = 1;
    while (n < taille) n *= 2;

    FTVector Ptilde(*this), Qtilde(Q), prod(n);
    Ptilde.resize(n, Complexe(0,0));
    Ptilde = Ptilde.FFT();
    Qtilde.resize(n, Complexe(0,0));
    Qtilde = Qtilde.FFT();

    for (size_t i = 0; i < n; i++) {
        prod[i] = Ptilde[i] * Qtilde[i];
        compteurMul++;
    }
    prod = prod.IFFT();
    prod.resize(taille);

    return Polynome(prod);
}

// FONCTION externe : produit de polynome en utilisant la FFT 
Polynome prod2PolyFFT(const Polynome& P, const Polynome& Q) { return P*Q; }