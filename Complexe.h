#ifndef COMPLEXE_H
#define COMPLEXE_H
#include <cmath>

class Complexe{

private:
    /* Données membres */
    double re,im;
    static Complexe i; // Le complexe 0 + i
public :
    /* Constructeur */
    Complexe(double a=0, double b=0):re(a),im(b){}

    /* Operateurs */
    Complexe operator+(const Complexe& z) const {return Complexe(re+z.re,im+z.im);}
    Complexe operator-(const Complexe& z) const {return Complexe(re-z.re,im-z.im);}
    Complexe operator*(const Complexe& z) const {return Complexe(re*z.re - im*z.im,re*z.im + im*z.re);}
    Complexe operator/(const Complexe& z) const {return Complexe((re*z.re + im*z.im)/(z.re*z.re+z.im*z.im),(im*z.re - re*z.im)/(z.re*z.re+z.im*z.im));}
    Complexe& operator+=(const Complexe& z) {*this = *this + z; return *this;}
    Complexe& operator-=(const Complexe& z) {*this = *this - z; return *this;}
    Complexe& operator*=(const Complexe& z) {*this = *this * z; return *this;}
    Complexe& operator/=(const Complexe& z) {*this = *this / z; return *this;}

    bool operator==(const Complexe& z) {return ((re==z.re)&&(im==z.im));}
    bool operator!=(const Complexe& z) {return ((re!=z.re)||(im!=z.im));}

    /* Fonctions membres */
    double real() const {return re;} // Renvoie la partie réelle d'un complexe
    double imag() const {return im;} // Renvoie la partie imaginaire d'un complexe
    Complexe& conjugate() {im = -im; return *this;}  // Conjugué d'un complexe
    double norm() {return std::sqrt(re*re + im*im);} // Norme 2 d'un complexe

    void affiche() const;   // Affiche un complexe
    Complexe& expC();       // Exponentielle de complexe
};

#endif // COMPLEXE_H