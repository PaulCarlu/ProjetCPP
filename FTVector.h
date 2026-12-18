#ifndef FTVECTOR_H
#define FTVECTOR_H
#include <vector>
#include "Complexe.h"


class FTVector : public std::vector<Complexe> {

private :
    int N;
    static const double pi;

    // Test si l'entier en argument est une puissance de 2
    bool is_power_of_2(int n) { return n > 1 && !(n & (n-1)); }
public :
    FTVector(int N=0);

    FTVector DFT(); // Transformée de Fourier directe
    FTVector IFT(); // Transformée de Fourier inverse
    FTVector FFT(); // Transformée de Fourier rapide

    void init(const Complexe& z);
    void affiche(const char* str) const;
    void modif(int k, const Complexe& z);
};

#endif // FTVECTOR_H