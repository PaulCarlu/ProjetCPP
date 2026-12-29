#include "Complexe.h"
#include "FTVector.h"
#include <vector>
#include <iostream>
#include <cmath>

using namespace std;

int main() {
    /* TEST 1 : Complexe */
    Complexe z(1,1);
    z.affiche();
    z+=z;
    z.affiche();
    z.expC();
    z.affiche();

    /* TEST 2 : DFT, IDFT, FFT */
    FTVector U(4);
    U.modif(0,2);
    U.modif(1,4);
    U.modif(2,-1);
    U.modif(3,3);

    U.affiche("U");
    FTVector V=U.DFT();
    V.affiche("DFT(U)");
    V = V.IDFT();
    V.affiche("IDFT(DFT(U))");
    FTVector FU = U.FFT();
    FU.affiche("FFT(U)");
    FU = FU.IFFT();
    FU.affiche("IFFT(FFT(U))");

    /* TEST 3 : fonction trigonométrique */
    const double pi = 2 * asin(1.0);
    int N = 512; // Nombre de points d'échantillonnage (puissance de 2 si vous testez aussi avec FFT)
    double h = 2 * pi / N;

    FTVector f(N);
    for (int i = 0; i < N; i++) {
        double x = double(i) / N; // x dans [0, 1[
        // Exemple 1 : fonction C^infini périodique -> convergence très rapide
        f[i] = exp(sin(2 * pi * x)); 
    }

    FTVector ftilde = f.DFT();
    FTVector poly(N);
    Complexe N1(1.0 / double(N), 0);

    // On fait varier le degré M du polynôme trigonométrique (avec M < N/2)
    for (int M : {2, 5, 10, 20, 50}) {
        Complexe norme, rel;

        for (int i = 0; i < N; i++) {
            poly[i] = Complexe(0, 0);

            // 1. Fréquences positives et nulle : k de 0 à M
            for (int k = 0; k <= M; k++) {
                Complexe c(0, k * i * h);
                poly[i] += N1 * ftilde[k] * c.expC();
            }

            // 2. Fréquences négatives : k de -M à -1 (indice N + k dans ftilde)
            for (int k = -M; k < 0; k++) {
                Complexe c(0, k * i * h);
                poly[i] += N1 * ftilde[N + k] * c.expC();
            }

            norme += (f[i] - poly[i]) * (f[i] - poly[i]).conjugate();
            rel += f[i] * f[i].conjugate();
        }
    double erreur_rel = sqrt(norme.real() / rel.real());
    cout << "Degre M = " << M << " -> Erreur relative L2 : " << erreur_rel << endl;
    //f.affiche("f");
    //ftilde.affiche("ftilde");
    //poly.affiche("Poly");
    }

    /* TEST 4 : complexité algorithmique */
    extern int compteurMul;
    // complexité / (N * log2(N)) doit valoir 0.5
    cout << "N" << "\t" << "N*N" << "\t\t" << "complexité" << "\t"
         << "complexité / (N * log2(N))" << endl;
    for (int k = 1; k <= 15; k++) {
        int N = 1 << k;
        FTVector v(N);
        for (int i = 0; i < N; i++) v.modif(i, Complexe(i, 1));

        compteurMul = 0;
        FTVector res = v.FFT();

        cout << N << "\t" << N*N << "\t\t" << compteurMul << "\t\t"
             << compteurMul / (N * log2((double)N)) << endl;
    }

    return 0;
}