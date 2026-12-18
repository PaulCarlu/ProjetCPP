#ifndef POLYNOME_H
#define POLYNOME_H

#include "FTVector.h"

class Polynome : public FTVector {
private :
    FTVector coefPoly;
public :
    Polynome(FTVector& V):coefPoly(V) {}

    Polynome operator*(const Polynome&);

    Polynome prodNaif(const Polynome&);
};

extern Polynome prod2PolyFFT(const Polynome&, const Polynome&);

#endif // POLYNOME_H