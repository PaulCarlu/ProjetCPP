#include "Complexe.h"
#include <iostream>
#include <cmath>
using namespace std;

Complexe Complexe::i(0,1);

Complexe& Complexe::operator+=(const Complexe& z){
    *this = *this + z;
    return *this;
}
Complexe& Complexe::operator-=(const Complexe& z){
    *this = *this - z;
    return *this;
}
Complexe& Complexe::operator*=(const Complexe& z){
    *this = *this * z;
    return *this;
}
Complexe& Complexe::operator/=(const Complexe& z){
    *this = *this / z;
    return *this;
}
void Complexe::affiche() const{
    if (im >= 0) cout << re << " + i" << im << endl;
    else cout << re << " - i" << -im << endl;
}

Complexe& Complexe::expC(){
    double a = exp(re);
    re = a*cos(im);
    im = a*sin(im);
    return *this;
}

