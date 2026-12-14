#ifndef _Levy3D_CoulCalc_h_
#define _Levy3D_CoulCalc_h_

#include <complex>
#include "basics.h"
#include "HypCalculator.h"

// Bose-Einstein correlation function of a 3D (not necessarily spherical) Levy source,
// including the Coulomb final-state interaction.
// Units of the public interface: radii in fm, momenta in GeV/c, masses in GeV/c^2.
// Internally MeV and fm are used.
// One instance is not thread-safe (it keeps the state of the current calculation);
// for parallel evaluation use one instance per thread.
class Levy3D_CoulCalc
{
 public:
  Levy3D_CoulCalc();

  // Integration properties: maximal bisection depth and relative tolerance of the adaptive Gauss-Kronrod
  // integrals (defaults: 3 and 1e-2); the phi integral uses the same tolerance and at most 8*2^NMaxIter nodes.
  // With the defaults, the integration error of C is a few times 1e-5 (at most ~3e-4 for extreme source shapes).
  void SetIntegrationProperties(const int _NMaxIter, const double _epsTolerance);

  // Particle mass (not reduced mass) in GeV/c^2; default is the charged pion mass
  void SetParticleMass(const double _Mc2);
  double GetParticleMass() const { return Mc2 / 1000.; } // in GeV/c^2

  // Number of source-function evaluations in the last calculation
  int GetNFuncCalls() const { return NFuncCalls; }

  // Full 3D correlation function, with Coulomb FSI and the lambda parameter.
  // Ro, Rs, Rl: Levy-scale HBT radii in fm; Qo, Qs, Ql: momentum differences in the PCMS, in GeV/c
  double Full3DCorrFuncValue(const double alpha, const double Ro, const double Rs, const double Rl, const double lambda,
                             const double Qo, const double Qs, const double Ql);

  // Full 3D Coulomb correction, i.e. Full3DCorrFuncValue divided by the correlation function without Coulomb FSI
  double Full3DCoulCorrValue(const double alpha, const double Ro, const double Rs, const double Rl, const double lambda,
                             const double Qo, const double Qs, const double Ql);

 private:
  // C(Q) for lambda = 1; radii squared in fm^2 (already in the convention of f_3d), Q in MeV/c
  double get_C2Pi_3d_full(const double _alpha, const double _R2oo, const double _R2ss, const double _R2ll,
                          const double Qo, const double Qs, const double Ql);
  void init_3d_sourcepars(const double _R2oo, const double _R2ss, const double _R2ll, const double _alpha);
  void set_kvector(const double _kx, const double _ky, const double _kz); // k in MeV/c
  void calc_eta(const double k); // k in MeV/c

  // Source function in momentum space, q in MeV/c; source parameters must be initialized
  double f_3d(const double _qout, const double _qside, const double _qlong);

  // Integral over phi in [-pi,pi] of f_3d(q) - fsub at q = u*(cos(phi)*e_x' + sin(phi)*e_y') + w*e_z', where e_z' || k
  double phi_integral(const double u, const double w, const double fsub);

  // Building blocks of A1
  double f1_3d_phiintegrated(const double xi, const double a); // beta = xi^2/(1-xi)
  double f1_3d_phixi_integrated(const double a);
  double f1_A1_x_integrand(const double x, const double f1_3d_11);
  double get_A1();

  // Building blocks of A2 = A2P + A2d
  double f2_3d_phiintegrated(const double y, const double b);
  double f2_3d_phixi_transformed_integrated(const double x, const double atan1x, const double b); // y = x*tan(xi*atan(1/x))
  double f2_A2P_x_integrand(const double x, const double f2_3d_11_int);
  double get_A2P(const double f2_3d_11_int);
  double get_A2d(const double f2_3d_11_int);
  double get_f2_3d_11_int(); // int_{-1}^{1} dy f2_3d_phiintegrated(y, 1), needed by A2d and A2P

  // Adaptive Gauss-Kronrod integration with the current integration properties
  template <class F> double integrate(F func, const double a, const double b);

  // Calculator of the 2F1 hypergeometric functions
  HypCalculator Hyp;

  // Particle mass and Coulomb quantities
  double Mc2;          // particle mass in MeV/c^2
  double eta;          // Sommerfeld parameter
  double Ychi;         // exp(2*pi*eta)
  double Gamow_factor;

  // Source parameters (R2xx: squared radii in fm^2)
  double R2oo, R2ss, R2ll, alpha;
  double halfalpha;
  double f_3d_0;
  double f_3d_2k;

  // Half momentum difference k (MeV/c) and the frame (e_x', e_y', e_z' = k/|k|)
  double k_abs;
  double kx, ky, kz;
  double ex[3], ey[3], ez[3];
  // Matrix of the quadratic form q^T D q / (hbar c)^2 in the (e_x', e_y', e_z') frame
  double Mxx, Myy, Mzz, Mxy, Mxz, Myz;

  // Integration properties
  static const unsigned int NGaussKronrod = 15; // fixed at compile time
  unsigned int NMaxIter;
  double epsTolerance;
  int NFuncCalls;
};

#endif // _Levy3D_CoulCalc_h_
