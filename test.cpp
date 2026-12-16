#include "Complexe.h"
#include "FTvector.h"
#include <vector>

int main(){
    // TEST : Complexe
    Complexe z(1,1);
    z.affiche();
    z+=z;
    z.affiche();
    z.expC();
    z.affiche();

    // TEST : DFT
    FTvector U(4);
    U.modif(0,2);
    U.modif(1,4);
    U.modif(2,-1);
    U.modif(3,3);

    U.affiche("U");
    FTvector V=U.DFT();
    V.affiche("V = DFT(U)");
    FTvector W = V.IFT();
    W.affiche("W = IFT(DFT(U))");
}