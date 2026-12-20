#ifndef POLYNOME_H
#define POLYNOME_H

#include "FTVector.h"

class Polynome : public FTVector {
public :
    /* Constructeur */
    Polynome(FTVector& V): FTVector(V) {}
    Polynome(int N): FTVector(N) {}

    /* Produit de polynome */
    Polynome operator*(const Polynome&) const;  // Produit de polynome utilisant la FFT
    Polynome prodNaif(const Polynome&) const;   // Produit de polynome de façon "naïve"
};

// Produit de polynome utilisant la FFT (fonction externe)
extern Polynome prod2PolyFFT(const Polynome&, const Polynome&);

#endif // POLYNOME_H