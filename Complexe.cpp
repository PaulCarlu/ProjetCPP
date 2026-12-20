#include "Complexe.h"
#include <iostream>
#include <cmath>
using namespace std;

// Le complexe 0 + i
Complexe Complexe::i(0,1); 

/* Fonctions membres */
// FONCTION : affiche un complexe
void Complexe::affiche() const{
    if (im >= 0) cout << re << " + i" << im << endl;
    else cout << re << " - i" << -im << endl;
}

// FONCTION : exponentielle de complexe
Complexe& Complexe::expC(){
    double a = exp(re);
    re = a*cos(im);
    im = a*sin(im);
    return *this;
}