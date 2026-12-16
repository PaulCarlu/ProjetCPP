#ifndef FTVECTOR_H
#define FTVECTOR_H_H
#include <vector>
#include "Complexe.h"


class FTvector : public std::vector<Complexe> {

private :
    int N;
    static const double pi;

    // Test si l'entier en argument est une puissance de 2
    bool is_power_of_2(int n) { return n > 1 && !(n & (n-1)); }
public :
    FTvector(int N=0);

    FTvector DFT(); // Transformée de Fourier directe
    FTvector IFT(); // Transformée de Fourier inverse
    FTvector FFT(); // Transformée de Fourier rapide

    void init(const Complexe& z);
    void affiche(const char* str) const;
    void modif(int k, const Complexe& z);
};

#endif // FTVector_H