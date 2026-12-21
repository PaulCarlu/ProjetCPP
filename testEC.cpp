#include <cmath>
#include <iostream>
#include <fstream>
#include "Complexe.h"
#include "FTVector.h"
#include "Polynome.h"

using namespace std;

const double pi = 2*asin(1.0);

// Condition initiale
double u0(double x, double Tmax, double kappa, double sigma){
    //Complexe c = Complexe(-1.0)*x*x/(2*sigma*sigma);
    //Complexe res = c.expC()*Tmax;

    return Tmax*exp(-x*x/(2*sigma*sigma));
}

// Fonction analytique
double uex(double x, double t, double Tmax, double kappa, double sigma){
    //Complexe c = Complexe(-1.0)*x*x/(2*sigma*sigma + 4*t*kappa);
    //Complexe res = c.expC()*Tmax/sqrt(1 + 2*t*kappa/(sigma*sigma));
    return exp(-x*x/(2*sigma*sigma + 4*t*kappa))*Tmax/sqrt(1 + 2*t*kappa/(sigma*sigma));
}

// Noyau de la chaleur
double Ht(double x, double t) {
    return exp(-x * x / (4.0 * t)) / sqrt(4.0 * pi * t);
}


FTVector EqChaleur1DFFT(vector<double>& x, Polynome& polyT0, double t, double h, int M) {
    size_t N = x.size();
    
    FTVector H(N);
    
    // Calcul de Ht sur l'intervalle x
    for (int j=0; j < N/2; j++) {
        H[j] = Complexe(Ht(x[j], t));
    }
    for (int j=0; j < N/2; j++) {
        H[N/2 + j] = Complexe(Ht(x[N/2+j], t));
    }
    H = H.FFT();

    // Polynome trigonométrique de Ht
    FTVector cM(N), cu0(N), ut(N);
    cM.init(Complexe(0.0));
    for (int k = -M; k < 0; k++) {
        cM[N + k] = H[N + k];
    }
    for (int k = 0; k <= M; k++) {
        cM[k] = H[k];
    }
    Polynome polyH(cM);
    Polynome ployTt = polyH*polyT0; // Polynôme de H x T0



    // Calcul de T au temps t à partir de son polynôme trigonométrique
    FTVector Tt(N); 
    Complexe IN(1.0 / double(N), 0);
    
    for (int i = -N/2; i < N/2; i++) {
    
            // 1. Fréquences positives et nulle : k de 0 à M
            for (int k = 0; k <= M; k++) {
                Complexe c(0, k * i * h);
                Tt[i] += IN * ployTt[k] * c.expC();
            }

            // 2. Fréquences négatives : k de -M à -1
            for (int k = -M; k < 0; k++) {
                Complexe c(0, k * i * h);
                Tt[i] += IN * ployTt[N + k] * c.expC();
            }
        }

    // ut = F^-1 (F(H)F(u0))
    Tt = Tt.IFFT();

    return Tt;

}



FTVector SolEC_naturelle(vector<double>& x, FTVector& T0_tilde, double L, double kappa, double t){

    size_t N = x.size();
    FTVector Tt(N);

    for(int k=0; k<N; k++){
        int kk = (k <= N/2) ? k : k - N;      // fréquence signée
        double w = 2*pi*kk/L;
        Complexe polyHt = Complexe(-kappa*w*w*t,0);
        Tt[k] = T0_tilde[k]*polyHt.expC();
    }
    Tt = Tt.IFFT(); // Tt = F^-1(T0_tilde x exp(...))
    return Tt;
}

int main(){
    // Paramètres pysiques
    double Tmax = 800.; // [°C]
    double kappa = 1e-5; // diffusivité thérmique de la roche [m^2/s]
    double L = 1600; // Longueure de la roche considérée [m]
    double sigma = 50; // Rayon de la gaussienne à l'état initiale [m]

    int N = 256;        // Nombre discrétisation, PUISSANCE DE 2
    int nbtemps = 10;   // Nombre de temps que l'on regarde
    vector<double> temps(nbtemps); 
    double an = 365*86400; // Correspond à une année

    FTVector T0(N);
    vector<double> x(N);
    double h = L/N; // Pas d'espace

    // Calcul de x et T0
    for (int j=0; j < N/2; j++) {
        x[j] = (j - N/2) * h;
        T0[j] = Complexe(u0(x[j], Tmax, kappa, sigma));

    }
    for (int j=0; j < N/2; j++) {
        x[N/2 + j] = j * L / N;
        T0[N/2 + j] = Complexe(u0(x[N/2 + j], Tmax, kappa, sigma));

    }

    // Polynome trigonométrique de T0
    int M = 20; // Degré du polynome trigonométrique
    FTVector cT0(N);
    cT0.init(Complexe(0.0));
    for (int k = -M; k < 0; k++) {
        cT0[N + k] = T0[N + k];
    }
    for (int k = 0; k <= M; k++) {
        cT0[k] = T0[k];
    }
    Polynome polyT0(cT0);

    // Calcul de la transformé de fourier de T0
    FTVector T0_tilde(T0);
    T0_tilde = T0_tilde.FFT();


    // Matrice des températures en fonction du temps
    vector<FTVector> Tmat_naturelle(nbtemps, FTVector(N)); // Par méthode naturelle
    vector<FTVector> Tmat(nbtemps, FTVector(N)); // Autre méthode
    vector<FTVector> Tmat_ex(nbtemps, FTVector(N)); // Solution exacte

    // Vecteur des températures au temps t
    FTVector Tt_naturelle(N); // température au temps t par la méthode naturelle
    FTVector Tt(N); // température au temps t par l'autre méthode
    FTVector Tt_ex(N); // température au temps t par la formule analytique

    ofstream fichier("results.txt");
        if(!fichier.is_open()) {
            cout << "Erreur : ouverture de fichier" << endl;
            return 0;
        }

    // Résolution de l'EC au cours du temps par les deux méthodes
    for (int n=0; n<nbtemps; n++) {

        temps[n] = n*an;
        double t=temps[n];

        // On remet les vecteurs températures à zéros à chaque étapes
        Tt.init(Complexe(0.0));
        Tt_naturelle.init(Complexe(0.0));
        Tt_ex.init(Complexe(0.0));
        

        // Calcul de la solution exacte au temps t
        for (int j=0; j < N/2; j++) {
            Tt_ex[j] = Complexe(uex(x[j], t, Tmax, kappa, sigma));
        }
        for (int j=0; j < N/2; j++) {
            Tt_ex[N/2 + j] = Complexe(uex(x[N/2 + j], t, Tmax, kappa, sigma));
        }
    


        // Résolution par u(t,x) = IFFT(u0_tilde x exp(-4pi^2k^2t)) beaucoup plus rapide
        Tt_naturelle = SolEC_naturelle(x,T0_tilde,L,kappa, t);

        // Résolution par produit de polynôme
        Tt = EqChaleur1DFFT(x, polyT0, t, h, M);

        Complexe err;
        for(int i=0; i<N; i++){
            err += (Tt_naturelle[i] - Tt_ex[i]) * (Tt_naturelle[i] - Tt_ex[i]).conjugate();
        }

        double erreur_rel = sqrt(err.real() / err.real());
        cout << "err_rel = " << erreur_rel << endl;

        Tmat_naturelle[n] = Tt_naturelle;
        Tmat[n] = Tt;
        Tmat_ex[n] = Tt_ex;

        fichier << temps[n] << endl;
        for (int k=0; k<N; k++) {
            fichier << x[k] << " " << Tt_naturelle[k].real() << " " << Tt[k].real() << " "  << Tt_ex[k].real() << endl;
        }
        fichier << "============================================================" << endl;
    }
    fichier.close();

    return 0;
}

