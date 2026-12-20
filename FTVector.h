#ifndef FTVECTOR_H
#define FTVECTOR_H

#include <vector>
#include "Complexe.h"

// Pour complexité algorithmique (compteur multiplication)
extern int compteurMul;

class FTVector : public std::vector<Complexe> {
private :
    static const double pi;

    // Test si l'entier en argument est une puissance de 2
    bool is_power_of_2(int n) {return n > 1 && !(n & (n-1));}
public :
    /* Constructeur */
    FTVector(int N=0): std::vector<Complexe>(N) {}

    /* Transformées de Fourier */
    FTVector DFT();  // Transformée de Fourier discrète
    FTVector IDFT(); // Transformée de Fourier discrète inverse
    FTVector FFT();  // Transformée de Fourier rapide
    FTVector IFFT(); // Transformée de Fourier rapide inverse

    /* Fonctions membres */
    void init(const Complexe& z);         // Initialise un vecteur avec le complexe z
    void affiche(const char* str) const;  // Affiche un vecteur de complexe
    void modif(int k, const Complexe& z); // Modifie le complexe en indice k du vecteur à la valeur z
};

#endif // FTVECTOR_H