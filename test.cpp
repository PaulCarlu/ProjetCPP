#include "Complexe.h"
#include "FTvector.h"

int main(){
    Complexe z(1,1);
    z.affiche();
    z+=z;
    z.affiche();
    z.expC();
    z.affiche();

    FTvector U(5);
}