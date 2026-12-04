#ifndef COMPLEXE_H
#define COMPLEXE_H
#include <cmath>
#include <vector>
#include "Complexe.h"


class FTvector : public std::vector<Complexe> {

private :
int N;

public :
FTvector(int N);

FTvector DFT();


};

#endif