#include <iostream>
#include <cmath>
#include "FTVector.h"
#include "Complexe.h"

using namespace std;

// Pour complexité (multiplication)
int compteurMul = 0;

// Constante PI
const double FTVector::pi = 2*asin(1.0);

/* Transformées de Fourier */
// FONCTION : transformée de Fourier discrète
FTVector FTVector::DFT(){
    int N = size();
    FTVector U(N); 
    U.init(Complexe(0,0));

    for(int k=0; k<N; k++){
        for(int j = 0; j<N; j++){
            Complexe c(0,-2*pi*j*k/N);
            U[k] += (*this)[j]*(c.expC());
            compteurMul++;
        }
    }
    return U;
}

// FONCTION : transformée de Fourier discrète inverse
FTVector FTVector::IDFT() {
    int N = size();
    FTVector u(N); 
    u.init(Complexe(0,0));

    for(int j=0; j<N; j++){
        for(int k=0; k<N; k++){
            Complexe c(0,2*pi*j*k/N);
            u[j] += (*this)[k]*(c.expC());
        }
        u[j]/=N;
    }
    return u;
}

// FONCTION : transformée de Fourier rapide
FTVector FTVector::FFT() {
    int N = size();
    FTVector U(N);

    // Si N = 1, la DFT/FFT est l'élément lui-même
    if (N==1) return *this;

    // Si N n'est pas une puissance de 2, utiliser la DFT classique
    if (!is_power_of_2(N)) {
        U = (*this).DFT();
        return U;
    }

    // Si N est une puissance de 2, appel récursif de la FFT
    int M = N/2;
    FTVector Upair(M), Uimpair(M);
    for (int j=0; j<M; j++) {
        Upair[j] = (*this)[j] + (*this)[M+j];
        Complexe c(0,-pi*j/M);
        Uimpair[j] = ((*this)[j] - (*this)[M+j])*c.expC();
        compteurMul++;
    }
    Upair = Upair.FFT();
    Uimpair = Uimpair.FFT();

    for (int j=0; j<M; j++) {
        U[2*j] = Upair[j];
        U[2*j+1] = Uimpair[j];
    }

    return U; 
}

// FONCTION : transformée de Fourier rapide inverse
FTVector FTVector::IFFT() {
    FTVector V(*this);
    size_t N = V.size();
    for (size_t i = 0; i < N; i++) {
        V[i] = V[i].conjugate();
    }
    V = V.FFT();
    for (size_t i = 0; i < N; i++) { 
        V[i] = V[i].conjugate() / (int)N; 
    }
    return V;
}

/* Fonctions membres */
// FONCTION : initialise un vecteur avec le complexe z
void FTVector::init(const Complexe& z){
    for(vector<Complexe>::iterator U_it = begin(); U_it<end(); U_it++){
        *U_it=z;
    }
}

// FONCTION : affiche un vecteur de complexe
void FTVector::affiche(const char* str) const{
    cout << str << endl;
    for(vector<Complexe>::const_iterator U_it = begin(); U_it<end(); U_it++){
        (*U_it).affiche();
    }
    cout << endl;
}

// FONCTION : modifie le complexe en indice k du vecteur à la valeur z
void FTVector::modif(int k, const Complexe& z){
    if (k < 0 || k >= size()) {
        cout << "Indice non valide pour la modification du vecteur" << endl;
        exit(1);
    }
    (*this)[k]=z;
}