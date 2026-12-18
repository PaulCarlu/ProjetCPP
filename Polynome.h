#ifndef POLYNOME_H
#define POLYNOME_H

#include "FTVector.h"

class Polynome : public FTVector {
public :
    Polynome(FTVector& V): FTVector(V) {}
    // Produit de polynome utilisant la FFT
    Polynome operator*(const Polynome&) const;
    // Produit de polynome de façon "naïve"
    Polynome prodNaif(const Polynome&);
};

// Produit de polynome utilisant la FFT (fonction externe)
extern Polynome prod2PolyFFT(const Polynome&, const Polynome&);

#endif // POLYNOME_H