#ifndef COMPLEXE_H
#define COMPLEXE_H
#include <cmath>

class Complexe{

private:
double re,im;
static Complexe i;


public :

// Constructeur
Complexe(double a=0, double b=0):re(a),im(b){}

//fonctions membre
double real() const {return re;}
double imag() const {return im;}
Complexe& conjugate() {im = -im; return *this;}
double norm() {return std::sqrt(re*re + im*im);}
Complexe operator+(const Complexe& z) const {return Complexe(re+z.re,im+z.im);}
Complexe operator-(const Complexe& z) const {return Complexe(re-z.re,im-z.im);}
Complexe operator*(const Complexe& z) const {return Complexe(re*z.re - im*z.im,re*z.im + im*z.re);}
Complexe operator/(const Complexe& z) const {return Complexe((re*z.re + im*z.im)/(z.re*z.re+z.im*z.im),(im*z.re - re*z.im)/(z.re*z.re+z.im*z.im));}
Complexe& operator+=(const Complexe& z);
Complexe& operator-=(const Complexe& z);
Complexe& operator*=(const Complexe& z);
Complexe& operator/=(const Complexe& z);
bool operator==(const Complexe& z) {return ((re==z.re)&&(im==z.im));}
bool operator!=(const Complexe& z) {return ((re!=z.re)||(im!=z.im));}
void affiche() const;
Complexe& expC();

};
#endif