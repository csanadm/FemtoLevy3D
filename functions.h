#ifndef _functions_h_
#define _functions_h_

#include <complex>

// Auxiliary special functions (Gamma and digamma via the Lanczos approximation)
double factorial(const int n);
double Gamma(const double x);
std::complex<double> Gamma(const std::complex<double> z);
std::complex<double> digamma(const std::complex<double> z);

#endif // _functions_h_
