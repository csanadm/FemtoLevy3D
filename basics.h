#ifndef _basics_h
#define _basics_h

#define SQR(x) ((x)*(x)) 
//#define MY_POW(x,y) (exp((y)*log(x))) 
//#define MY_POW(x,y) (((x)==0) ? 0. : exp((y)*log(x))) 

#define HBARC 197.327 // MeV fm
#define FINESTRUCTURE_CONSTANT (1./137.036)
const double Mass_Pi = 139.57; // MeV/c^2
const double Mass_Ka = 494.;   // MeV/c^2

const int colors[18]  = {2, 3, 4, 5, 6, 7, 8, 9, 12, 28, 29, 30, 32, 38, 41, 42, 43, 46};

// general includes:
#include <cmath>
#include <complex>

#endif // _basics_h
