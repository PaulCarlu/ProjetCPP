#ifndef FTVECTOR_H
#define FTVECTOR_H_H
#include <cmath>
#include <vector>
#include "Complexe.h"


class FTvector : public std::vector<Complexe> {

private :
int N;
static double pi;

public :
using std::vector<Complexe>::vector;
FTvector(int N);

FTvector DFT();

void init(const Complexe& z);
void affiche(const char* str) const;
void modif(int k, const Complexe& z);


};

#endif