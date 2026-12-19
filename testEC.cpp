#include <cmath>
#include <iostream>
#include "FTVector.h"
#include "Polynome.h"

using namespace std;


vector<double> u0(vector<double> x, double Tmax, double kappa, double sigma){

    size_t J = x.size();
    vector<double> res(J);
    
    for(int i=0; i<J; i++){
        res[i] = Tmax*exp(-x[i]*x[i]/(2*sigma*sigma));
    }

    return res;
}

vector<double> uex(vector<double> x, double t, double Tmax, double kappa, double sigma){

    size_t J = x.size();
    vector<double> res(J);
    
    for(int i=0; i<J; i++){
        res[i] = Tmax*exp(-x[i]*x[i]/(2*sigma*sigma + 4*t*kappa))/(sqrt(1 + 2*t*kappa/(sigma*sigma)));
    }

    return res;
}


int main(){

    // Paramètres pysiques
    double Tmax = 800.; // [°C]
    double kappa = 1e-6; // diffusivité thérmique de la roche [m^2/s]
    double L = 400; // Longueure de la roche considérée [m]
    double sigma = 50; // Rayon de la gaussienne à l'état initiale [m]

    vector<double> x(4);
    for(int i=0;i<4;i++){
        x[i] = i;
    }
    vector<double> y0 = u0(x, Tmax, kappa, sigma);
    
    double t=2;
    vector<double> yt = u0(x, t, Tmax, kappa, sigma);        

return 0;

}

