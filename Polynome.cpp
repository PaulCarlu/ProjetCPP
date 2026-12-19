#include "Polynome.h"
#include <iostream>

using namespace std;

Polynome Polynome::prodNaif(const Polynome& P) {
    int taille = this->size() + P.size() - 1;
    FTVector coefProd(taille);
    coefProd.init(Complexe(0,0));

    for (int i=0; i < this->size(); i++) {
        for (int j=0; j < P.size(); j++) {
            coefProd[i+j] += (*this)[i] * P[j];
            compteurMul++;
        }
    }

    return Polynome(coefProd);
}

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

Polynome prod2PolyFFT(const Polynome& P, const Polynome& Q) { return P*Q; }

/*
Polynome prod2PolyFFT(const Polynome& P, const Polynome& Q){
    size_t N=1;
    while (N < P.size() + Q.size() - 1){
        N = N*2;
    }
    
    FTVector p(P), q(Q);
    p.resize(N, Complexe(0,0));
    q.resize(N, Complexe(0,0));
    FTVector y(N);

    FTVector ptilde = p.FFT();
    FTVector qtilde = q.FFT();

    for(int i=0; i<N; i++){
        y[i] = ptilde[i]*qtilde[i];
    }

    FTVector ytilde = y.IFT();
    Polynome Prod(ytilde);

    return Prod;
}
*/