#ifndef _HypCalculator_h_
#define _HypCalculator_h_

#include <complex>
#include "functions.h"

class HypCalculator
{
 public:
  HypCalculator();
  
  // In the following, 2F1(a,b,c,z) is the Gaussian hypergeometric function. For details, see the NIST DLMF: https://dlmf.nist.gov/15, especially https://dlmf.nist.gov/15.8
  
  // Initialization of eta, useful if 2F1 is calculated for the same eta for many z values, i.e. at the same eta (from which a, b, c are derived)
  void initialize_eta(const double _eta);

  // 2F1(i*eta, 1+i*eta, 1, x-i0), where x is real and positive; use after calling initialize_eta() 
  std::complex<double> Fplus(const double x);
  
  // 2F1(-i*eta, 1-i*eta, 2, x pm i*0), where x is real positive; use after calling initialize_eta(); is_abovecut true for x+i0, false for x-i0
  std::complex<double> Fminus(const double x, const bool is_abovecut);
  
// private:
  // 2F1(_a,_b,_c,z), using the power series around x=0
  std::complex<double> Gauss_2F1_series0(const std::complex<double> _a, const std::complex<double> _b, const std::complex<double> _c, const double _x);

  // 2F1(i*eta,1+i*eta,1,x), using the power series around x=0; use after calling initialize_eta() 
  std::complex<double> Gauss_2F1_series0(const double x);
  
  // 2F1(-i*eta,1-i*eta,2,x), using the power series around x=0; use after calling initialize_eta()  
  std::complex<double> Gauss_2F1_series0_minus(const double x);
  
  // 2F1(i*eta,1+i*eta;1;x), with the formula for 1-x argument; use after calling initialize_eta(); assuming x-i0, i.e. below branch cut
  std::complex<double> Gauss_2F1_1minusx_noint(const double x);
  
  // 2F1(-i*eta,1-i*eta,2,x), with the power series in 1-x; use after calling initialize_eta(); is_abovecut true for x+i0, false for x-i0
  std::complex<double> Gauss_2F1_1minusx_noint_minus(const double x, const bool is_abovecut);
  
  // 2F1(i*eta,1+i*eta,1,x), using the series (incl. l'Hospital) in 1/x; use after calling initialize_eta(); assuming x-i0, i.e. below branch cut
  std::complex<double> Gauss_2F1_1overx_spec_c1(const double x);
  
  // 2F1(-i*eta,1-i*eta,2,x), using the series (incl. l'Hospital) in 1/x; use after calling initialize_eta(); is_abovecut true for x+i0, false for x-i0
  std::complex<double> Gauss_2F1_1overx_spec_c2(const double x, const bool is_abovecut);

  std::complex<double> gplus;

// private:
  
  // Internal constants and variables
  bool is_eta_initialized;

  std::complex<double> sinabc;
  std::complex<double> sinab;
  std::complex<double> Gamma_c;
  std::complex<double> Gamma_ab1c;
  std::complex<double> Gamma_ca;
  std::complex<double> Gamma_cb;
  std::complex<double> Gamma_a;
  std::complex<double> Gamma_b;
  std::complex<double> Gamma_c1ab;
  std::complex<double> A;
  std::complex<double> B;
  std::complex<double> C;

  std::complex<double> sinabc_minus;
  std::complex<double> sinab_minus;
  std::complex<double> Gamma_c_minus;
  std::complex<double> Gamma_ab1c_minus;
  std::complex<double> Gamma_ca_minus;
  std::complex<double> Gamma_cb_minus;
  std::complex<double> Gamma_a_minus;
  std::complex<double> Gamma_b_minus;
  std::complex<double> Gamma_c1ab_minus;
  std::complex<double> A_minus;
  std::complex<double> B_minus;
  std::complex<double> C_minus;

  double eta;
  double pieta_cth_pieta;
  std::complex<double> sinhpieta_pieta;
  std::complex<double> tilde_s0eta;
  std::complex<double> tilde_s0eta_c2;
  std::complex<double> tilde_nu0;
};

#endif // _HypCalculator_h_
