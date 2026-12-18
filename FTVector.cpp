#include <iostream>
#include <cmath>
#include "FTVector.h"
#include "Complexe.h"

using namespace std;

const double FTVector::pi = 2*asin(1.0);

FTVector::FTVector(int N): std::vector<Complexe>(N), N(N) {}

FTVector::FTVector(const FTVector& V, int k)
: std::vector<Complexe>(V), N(k)
{
    this->resize(k);
    if (k > V.N) init(V.N, k);
}

FTVector FTVector::DFT(){
    N = size();
    FTVector U(N); 
    U.init(Complexe(0,0));

    for(int k=0; k<N; k++){
        for(int j = 0; j<N; j++){
            Complexe c(0,-2*pi*j*k/N);
            U[k] += (*this)[j]*(c.expC());
        }
    }
    return U;
}

FTVector FTVector::IFT() {
    N = size();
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

FTVector FTVector::FFT() {
    FTVector U(N);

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
    }
    Upair = Upair.FFT();
    Uimpair = Uimpair.FFT();

    for (int j=0; j<M; j++) {
        U[2*j] = Upair[j];
        U[2*j+1] = Uimpair[j];
    }

    return U; 
}

void FTVector::init(const Complexe& z){
    for(vector<Complexe>::iterator U_it = begin(); U_it<end(); U_it++){
        *U_it=z;
    }
}

void FTVector::affiche(const char* str) const{
    cout << str << endl;
    for(vector<Complexe>::const_iterator U_it = begin(); U_it<end(); U_it++){
        (*U_it).affiche();
    }
    cout << endl;
}

void FTVector::modif(int k, const Complexe& z){
    if (k < 0 || k >= size()) {
        cout << "Indice non valide pour la modification du vecteur" << endl;
        exit(1);
    }
    (*this)[k]=z;
}

void FTVector::init(int a, int b) {
    Complexe zero(0,0);
    for (int i=a; i<b; i++) {
        (*this)[i] = zero;
    }
}