#include <cmath>
#include <iostream>
#include <fstream>
#include "Complexe.h"
#include "FTVector.h"
#include "Polynome.h"

using namespace std;

const double pi = 2*asin(1.0);

// Condition initiale
Complexe u0(Complexe x, double Tmax, double kappa, double sigma){
    Complexe c = Complexe(-1.0)*x*x/(2*sigma*sigma);
    Complexe res = c.expC()*Tmax;

    return res;
}

// Fonction analytique
Complexe uex(Complexe x, double t, double Tmax, double kappa, double sigma){
    Complexe c = Complexe(-1.0)*x*x/(2*sigma*sigma + 4*t*kappa);
    Complexe res = c.expC()*Tmax/sqrt(1 + 2*t*kappa/(sigma*sigma));
    return res;
}

// Noyau de la chaleur
double Ht(double x, double t) {
    return exp(-x * x / (4.0 * t)) / sqrt(4.0 * pi * t);
}

void EqChaleur1DFFT(int N, double L, double t) {
    int M = 20; // Degré du polynome trigonométrique

    // Discrétisation
    vector<double> x(N);

    // Polynome trigonométrique Ht
    FTVector H(N);
    for (int j=0; j < N/2; j++) {
        x[j] = (j-N) * L / N;
        H[j] = Complexe(Ht(x[j], t));
    }
    for (int j=0; j < N/2; j++) {
        x[N/2 + j] = j * L / N;
        H[N/2 + j] = Complexe(Ht(x[N/2+j], t));
    }
    H = H.FFT();

    FTVector cM(N);
    cM.init(Complexe(0.0));
    for (int k = -M; k < 0; k++) {
        cM[N + k] = H[N + k];
    }
    for (int k = 0; k <= M; k++) {
        cM[k] = H[k];
    }
    Polynome polyH(cM);
}

int main(){
    // Paramètres pysiques
    double Tmax = 800.; // [°C]
    double kappa = 1e-6; // diffusivité thérmique de la roche [m^2/s]
    double L = 400; // Longueure de la roche considérée [m]
    double sigma = 50; // Rayon de la gaussienne à l'état initiale [m]

    int N = 256;        // Nombre discrétisation, PUISSANCE DE 2
    int nbtemps = 10;   // Nombre de temps que l'on regarde
    vector<double> temps(nbtemps); 
    double an = 365*86400; // Correspond à une année
    for (int n=0; n<nbtemps; n++) {
        temps[n] = n*an;
    }

    return 0;
}

