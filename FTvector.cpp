#include <iostream>
#include <cmath>
#include "FTvector.h"
#include "Complexe.h"

using namespace std;

const double FTvector::pi = 2*asin(1.0);

FTvector::FTvector(int N):N(N),vector(N){}

FTvector FTvector::DFT(){
    N = size();
    FTvector U(N); 
    U.init(Complexe(0,0));

    for(int k=0; k<N; k++){
        for(int j = 0; j<N; j++){
            Complexe c(0,-2*pi*j*k/N);
            U[k] += (*this)[j]*(c.expC());
        }
    }
    return U;
}

FTvector FTvector::IFT() {
    N = size();
    FTvector u(N); 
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

FTvector FTvector::FFT() {
    // FONCTION PAS FINI
    FTvector U(N);

    // Si N n'est pas une puissance de 2, utiliser la DFT classique
    if (!is_power_of_2(N)) {
        U = (*this).DFT();
        return U;
    }

    // Si N est une puissance de 2, appel récursif de la FFT
    int M = N/2;
    FTvector Upair(M), Uimpair(M);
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

void FTvector::init(const Complexe& z){
    for(vector<Complexe>::iterator U_it = begin(); U_it<end(); U_it++){
        *U_it=z;
    }
}

void FTvector::affiche(const char* str) const{
    cout << str << endl;
    for(vector<Complexe>::const_iterator U_it = begin(); U_it<end(); U_it++){
        (*U_it).affiche();
    }
    cout << endl;
}

void FTvector::modif(int k, const Complexe& z){
    if (k < 0 || k >= size()) {
        cout << "Indice non valide pour la modification du vecteur" << endl;
        exit(1);
    }
    (*this)[k]=z;
}
