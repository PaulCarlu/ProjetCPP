#include "Complexe.h"
#include <iostream>
#include <cmath>
using namespace std;

Complexe Complexe::i(0,1);

Complexe& Complexe::operator+=(const Complexe& z){
    re += z.re;
    im += z.im;
    return *this;
}
Complexe& Complexe::operator-=(const Complexe& z){
    re -= z.re;
    im -= z.im;
    return *this;
}
Complexe& Complexe::operator*=(const Complexe& z){
    re *= z.re;
    im *= z.im;
    return *this;
}
Complexe& Complexe::operator/=(const Complexe& z){
    re /= z.re;
    im /= z.im;
    return *this;
}
void Complexe::affiche() const{
    cout << re << "+"<< im << "i" << endl; 
}

Complexe& Complexe::expC(){
    re = exp(re);
    im = exp(im);
    return *this;
}

