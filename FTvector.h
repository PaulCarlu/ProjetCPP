#ifndef FTVECTOR_H
#define FTVECTOR_H_H
#include <vector>
#include "Complexe.h"


class FTvector : public std::vector<Complexe> {

private :
    int N;
    static double pi;
public :
    FTvector(int N=0);

    FTvector DFT();
    FTvector IFT();
    FTvector FFT();

    void init(const Complexe& z);
    void affiche(const char* str) const;
    void modif(int k, const Complexe& z);
    // Test si l'entier en argument est une puissance de 2
    bool is_power_of_2(int n) { return n > 0 && !(n & (n-1)); }
};

#endif // FTVector_H