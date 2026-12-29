#include <cmath>
#include <iostream>
#include <fstream>
#include "Complexe.h"
#include "FTVector.h"
#include "Polynome.h"

using namespace std;

const double pi = 2*asin(1.0);

// Condition initiale
double u0(double x, double Tmax, double sigma){
    return Tmax*exp(-x*x/(2*sigma*sigma));
}

// Fonction analytique
double uex(double x, double t, double Tmax, double kappa, double sigma){
    return exp(-x*x/(2*sigma*sigma + 4*t*kappa))*Tmax/sqrt(1 + 2*t*kappa/(sigma*sigma));
}

// Noyau de la chaleur
double Ht(double x, double t, double kappa) {
    return exp(-x * x / (4.0 * kappa * t)) / sqrt(4.0 * pi * kappa * t);
}


FTVector EqChaleur1DFFT_Convolution(vector<double>& x, FTVector& T0, double t, double h, double kappa) {
    int N = x.size();
    
    FTVector H(2*N-1);
    
    // Calcul de H(x-y) pour tous x,y sur [0;L-h]
    for (int i=0; i < 2*N-1; i++) {
        double xmy = (i - (N-1))*h; // x-y à valeur dans [-L+h; L-h]
        H[i] = Complexe(Ht(xmy, t, kappa));
    }

    // Coef d'un produit de polynôme = Coef d'une suite issue d'un produit de cauchy = Convolution discrète
    // On utilise donc * de la classe polynôme sur les suites T0 et H
    Polynome polyH(H), polyT0(T0);
    Polynome polyTt = polyH*polyT0;  // Tt = F^-1(F(H)F(u0))

    // On a polyTt de taille : 2*N-1 + N-1 = 3*N - 2
    // On regarde T(x) pour x sur [0,L-h] alors que polyTt est défini pour x sur [-L+h; 2*L-h]
    FTVector Tt(N);
    for(int i=0; i<N; i++){
        Tt[i] = polyTt[i + N-1]*h; // *h pour méthode des rectangles dans l'intégration de la convolution
    } 

    return Tt;

}

FTVector EqChaleur1DFFT_Naturelle(vector<double>& x, FTVector& T0_tilde, double t, double L, double kappa){
    int N = x.size();
    FTVector Tt_tilde(N);
    double alphat = -4*pi*pi*t*kappa;

    // Fréquences positives et fréquence nulle
    for (int k = 0; k <= N/2; k++) {
        double freq = (double)k/L;
        Complexe polyHt(alphat*freq*freq, 0);
        Tt_tilde[k] = T0_tilde[k]*polyHt.expC();
    }

    // Fréquences négatives
    for (int k = N/2+1; k < N; k++) {
        double freq = (double)(k-N)/L;
        Complexe polyHt(alphat*freq*freq, 0);
        Tt_tilde[k] = T0_tilde[k]*polyHt.expC();
    }

    return Tt_tilde.IFFT(); // Tt = F^-1(T0_tilde x exp(...))
}

int main(){
    // Paramètres pysiques
    double Tmax = 800.; // [°C]
    double kappa = 1e-6; // diffusivité thérmique de la roche [m^2/s]
    double L = 1000; // Longueure de la roche considérée [m]
    double sigma = 50; // Rayon de la gaussienne à l'état initiale [m]

    int N = 256;        // Nombre discrétisation, PUISSANCE DE 2
    int nbtemps = 10;   // Nombre de temps que l'on regarde
    vector<double> temps(nbtemps); 
    double an = 365*86400; // Correspond à une année

    FTVector T0(N);
    vector<double> x(N);
    double h = L/N; // Pas d'espace
    double mu = L/2; // Centre de la gaussienne

    // Calcul de x et T0
    for (int j=0; j < N; j++) {
        x[j] = j * h;
        T0[j] = Complexe(u0(x[j] - mu, Tmax, sigma));

    }

    // Calcul de la transformé de fourier de T0
    FTVector T0_tilde = T0.FFT();

    // Matrice des températures en fonction du temps
    vector<FTVector> Tmat_naturelle(nbtemps, FTVector(N));      // Par méthode naturelle
    vector<FTVector> Tmat_convolution(nbtemps, FTVector(N));    // Par méthode convolution
    vector<FTVector> Tmat_ex(nbtemps, FTVector(N));             // Solution exacte

    // Vecteur des températures au temps t
    FTVector Tt_naturelle(N);   // température au temps t par la méthode naturelle
    FTVector Tt_convolution(N); // température au temps t par la méthode convolution
    FTVector Tt_ex(N);          // température au temps t par la formule analytique

    Tmat_naturelle[0] = T0;
    Tmat_convolution[0] = T0;
    Tmat_ex[0] = T0;

    ofstream fichier("results.txt");
    if(!fichier.is_open()) {
        cout << "Erreur : ouverture de fichier" << endl;
        return 0;
    }

    // Résolution de l'EC au cours du temps par les deux méthodes
    for (int n=1; n<nbtemps; n++) {
        temps[n] = n*an;
        double t=temps[n];

        // On remet les vecteurs températures à zéros à chaque étapes
        Tt_convolution.init(Complexe(0.0));
        Tt_naturelle.init(Complexe(0.0));
        Tt_ex.init(Complexe(0.0));
        
        // Calcul de la solution exacte au temps t
        for (int j=0; j < N; j++) {
            Tt_ex[j] = Complexe(uex(x[j]-mu, t, Tmax, kappa, sigma));
        }
    
        // Résolution par u(t,x) = IFFT(u0_tilde x exp(-4pi^2k^2t)) beaucoup plus rapide
        Tt_naturelle = EqChaleur1DFFT_Naturelle(x,T0_tilde, t, L, kappa);

        // Résolution par produit de polynôme (convolution)
        Tt_convolution = EqChaleur1DFFT_Convolution(x, T0, t, h, kappa);

        Complexe err_naturelle(0,0);
        Complexe rel_naturelle(0,0);
        Complexe err_convolution(0,0);
        Complexe rel(0,0);
        for(int i=0; i<N; i++){
            err_naturelle += (Tt_naturelle[i] - Tt_ex[i]) * (Tt_naturelle[i] - Tt_ex[i]).conjugate();
            err_convolution += (Tt_convolution[i] - Tt_ex[i]) * (Tt_convolution[i] - Tt_ex[i]).conjugate();
            rel += Tt_ex[i] * Tt_ex[i].conjugate();
        }

        cout << "Temps (année) : " << t/an << endl;
        double erreur_rel_naturelle = sqrt(err_naturelle.real() / rel.real());
        cout << "Erreur relative méthode naturelle : " << erreur_rel_naturelle << endl;
        double erreur_rel_convolution = sqrt(err_convolution.real() / rel.real());
        cout << "Erreur relative méthode convolution : " << erreur_rel_convolution << endl;
        cout << "===========================================================" << endl;

        Tmat_naturelle[n] = Tt_naturelle;
        Tmat_convolution[n] = Tt_convolution;
        Tmat_ex[n] = Tt_ex;

        fichier << temps[n] << endl;
        for (int k=0; k<N; k++) {
            fichier << x[k] << " " << Tt_naturelle[k].real() << " " << Tt_convolution[k].real() << " "  << Tt_ex[k].real() << endl;
        }
        fichier << "============================================================" << endl;
    }
    fichier.close();

    return 0;
}

