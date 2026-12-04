#include <iostream>
#include <cmath>
#include "FTvector.h"
#include "Complexe.h"

using namespace std;

double FTvector::pi = 2*asin(1.0);

FTvector::FTvector(int N):N(N),vector(N){}

FTvector FTvector::DFT(){
    int N = size();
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
    (*this)[k]=z;
}
