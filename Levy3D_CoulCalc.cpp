#include "Levy3D_CoulCalc.h"
#include <algorithm>
#include <boost/math/quadrature/gauss_kronrod.hpp>

using std::complex;

namespace
{
  const complex<double> I(0., 1.);

  // Equidistant nodes phi_j = 2*pi*j/NPhiMax on [0,2*pi), with cos, sin and their products tabulated once.
  // The trapezoid rule with N = NPhiMax/stride nodes uses every stride-th node, so refinements reuse all previous nodes.
  const int NPhiMax = 512;
  struct PhiNodes
  {
    double c[NPhiMax], s[NPhiMax], cc[NPhiMax], ss[NPhiMax], cs[NPhiMax];
    PhiNodes()
    {
      for(int j = 0; j < NPhiMax; j++)
      {
        const double phi = 2. * M_PI * j / NPhiMax;
        c[j] = cos(phi);
        s[j] = sin(phi);
        cc[j] = c[j] * c[j];
        ss[j] = s[j] * s[j];
        cs[j] = c[j] * s[j];
      }
    }
  };
  const PhiNodes& phi_nodes() { static const PhiNodes nodes; return nodes; }
}

// Constructor
Levy3D_CoulCalc::Levy3D_CoulCalc()
  : Mc2(139.57039), // charged pion mass in MeV/c^2 until SetParticleMass() is called
    eta(0.), Ychi(1.), Gamow_factor(1.),
    R2oo(0.), R2ss(0.), R2ll(0.), alpha(0.), halfalpha(0.), f_3d_0(0.), f_3d_2k(0.),
    k_abs(0.), kx(0.), ky(0.), kz(0.),
    Mxx(0.), Myy(0.), Mzz(0.), Mxy(0.), Mxz(0.), Myz(0.),
    NMaxIter(3), epsTolerance(1e-2), NFuncCalls(0)
{
  for(int i = 0; i < 3; i++)
    ex[i] = ey[i] = ez[i] = 0.;
  phi_nodes(); // build the node table now rather than in the first calculation
}

// Set integration properties
void Levy3D_CoulCalc::SetIntegrationProperties(const int _NMaxIter, const double _epsTolerance)
{
  NMaxIter = _NMaxIter;
  epsTolerance = _epsTolerance;
}

// Setting the particle mass, given in GeV/c^2 (not the reduced mass)
void Levy3D_CoulCalc::SetParticleMass(const double _Mc2)
{
  Mc2 = _Mc2 * 1000.; // GeV -> MeV conversion
}

// Full correlation function; regular (Levy-scale) radii in fm, momenta in GeV/c
double Levy3D_CoulCalc::Full3DCorrFuncValue(const double alpha, const double Ro, const double Rs, const double Rl, const double lambda,
                                            const double Qo, const double Qs, const double Ql)
{
  // f_3d uses exp(-0.5*(q R_cc q)^(alpha/2)), i.e. R_cc = 2^(1/alpha) R
  const double Rscale2 = pow(2., 2. / alpha);
  return 1. - lambda + lambda * get_C2Pi_3d_full(alpha, Ro * Ro * Rscale2, Rs * Rs * Rscale2, Rl * Rl * Rscale2,
                                                 Qo * 1000., Qs * 1000., Ql * 1000.);
}

// Full Coulomb correction; regular (Levy-scale) radii in fm, momenta in GeV/c
double Levy3D_CoulCalc::Full3DCoulCorrValue(const double alpha, const double Ro, const double Rs, const double Rl, const double lambda,
                                            const double Qo, const double Qs, const double Ql)
{
  const double corrfuncvalue = Full3DCorrFuncValue(alpha, Ro, Rs, Rl, lambda, Qo, Qs, Ql);
  const double purecorrvalue = 1. + lambda * exp(-pow((Qo * Qo * Ro * Ro + Qs * Qs * Rs * Rs + Ql * Ql * Rl * Rl) / SQR(HBARC / 1000.), alpha / 2.));
  return corrfuncvalue / purecorrvalue;
}

// C(Q) with lambda = 1, cf. the paper: C = G(eta) * [ f(0) + f(2k) + eta/pi * (A1 + A2P + A2d) ]
double Levy3D_CoulCalc::get_C2Pi_3d_full(const double _alpha, const double _R2oo, const double _R2ss, const double _R2ll,
                                         const double Qo, const double Qs, const double Ql)
{
  NFuncCalls = 0;
  init_3d_sourcepars(_R2oo, _R2ss, _R2ll, _alpha);
  set_kvector(Qo / 2., Qs / 2., Ql / 2.);
  const double f2_3d_11_int = get_f2_3d_11_int();
  return Gamow_factor * (f_3d_0 + f_3d_2k + eta / M_PI * (get_A1() + get_A2P(f2_3d_11_int) + get_A2d(f2_3d_11_int)));
}

void Levy3D_CoulCalc::init_3d_sourcepars(const double _R2oo, const double _R2ss, const double _R2ll, const double _alpha)
{
  R2oo = _R2oo;
  R2ss = _R2ss;
  R2ll = _R2ll;
  alpha = _alpha;
  halfalpha = 0.5 * alpha;
  f_3d_0 = f_3d(0., 0., 0.);
}

void Levy3D_CoulCalc::set_kvector(const double _kx, const double _ky, const double _kz)
{
  kx = _kx;
  ky = _ky;
  kz = _kz;
  k_abs = sqrt(SQR(kx) + SQR(ky) + SQR(kz));
  const double kt = sqrt(SQR(kx) + SQR(ky));
  // Direction of k; for k_T = 0 (or k = 0) any transverse frame is fine, phi is integrated over
  double CosTheta = 1., SinTheta = 0., CosPhi = 1., SinPhi = 0.;
  if(k_abs > 1e-15)
  {
    CosTheta = kz / k_abs;
    SinTheta = kt / k_abs;
  }
  if(kt > 1e-15)
  {
    CosPhi = kx / kt;
    SinPhi = ky / kt;
  }
  // Orthonormal frame, components in (out, side, long); e_z' points along k
  ex[0] = -CosTheta * CosPhi;  ex[1] = -CosTheta * SinPhi;  ex[2] = SinTheta;
  ey[0] = SinPhi;              ey[1] = -CosPhi;             ey[2] = 0.;
  ez[0] = SinTheta * CosPhi;   ez[1] = SinTheta * SinPhi;   ez[2] = CosTheta;

  // Quadratic form of the source, q^T diag(R2oo,R2ss,R2ll) q / (hbar c)^2, in this frame
  const double D[3] = {R2oo / SQR(HBARC), R2ss / SQR(HBARC), R2ll / SQR(HBARC)};
  Mxx = Myy = Mzz = Mxy = Mxz = Myz = 0.;
  for(int i = 0; i < 3; i++)
  {
    Mxx += D[i] * ex[i] * ex[i];
    Myy += D[i] * ey[i] * ey[i];
    Mzz += D[i] * ez[i] * ez[i];
    Mxy += D[i] * ex[i] * ey[i];
    Mxz += D[i] * ex[i] * ez[i];
    Myz += D[i] * ey[i] * ez[i];
  }

  f_3d_2k = f_3d(2. * kx, 2. * ky, 2. * kz);
  calc_eta(k_abs);
  Hyp.initialize_eta(eta);
}

// Sommerfeld parameter eta and the Gamow factor
void Levy3D_CoulCalc::calc_eta(const double k)
{
  eta = FINESTRUCTURE_CONSTANT * Mc2 * 0.5 / k;
  Ychi = exp(2. * M_PI * eta);
  Gamow_factor = (2. * M_PI * eta) / (Ychi - 1.);
}

double Levy3D_CoulCalc::f_3d(const double _qout, const double _qside, const double _qlong)
{
  NFuncCalls++;
  return exp(-0.5 * pow((_qout * _qout * R2oo + _qside * _qside * R2ss + _qlong * _qlong * R2ll) / SQR(HBARC), halfalpha));
}

template <class F>
double Levy3D_CoulCalc::integrate(F func, const double a, const double b)
{
  double error = 0.;
  return boost::math::quadrature::gauss_kronrod<double, NGaussKronrod>::integrate(func, a, b, NMaxIter, epsTolerance, &error);
}

// Integral over phi in [-pi,pi] of f_3d(q(phi)) - fsub, with q(phi) = u*(cos(phi) e_x' + sin(phi) e_y') + w e_z'.
// The integrand is smooth and periodic in phi, hence the trapezoid rule converges exponentially. It is used with
// N = 8, 16, 32, ... nodes, until two consecutive estimates agree within epsTolerance (at most 8*2^NMaxIter nodes).
double Levy3D_CoulCalc::phi_integral(const double u, const double w, const double fsub)
{
  // q^T M q = A0 + Bc*cos + Bs*sin + Dcc*cos^2 + Dss*sin^2 + Dcs*cos*sin
  const double A0  = w * w * Mzz;
  const double Bc  = 2. * u * w * Mxz;
  const double Bs  = 2. * u * w * Myz;
  const double Dcc = u * u * Mxx;
  const double Dss = u * u * Myy;
  const double Dcs = 2. * u * u * Mxy;
  const PhiNodes& nd = phi_nodes();
  auto f_node = [&](const int j)
  {
    const double qMq = A0 + Bc * nd.c[j] + Bs * nd.s[j] + Dcc * nd.cc[j] + Dss * nd.ss[j] + Dcs * nd.cs[j];
    return exp(-0.5 * pow(std::max(qMq, 0.), halfalpha));
  };

  // start with 4 nodes, then refine
  int stride = NPhiMax / 4;
  double sum = 0.;
  for(int j = 0; j < NPhiMax; j += stride)
    sum += f_node(j);
  double estimate_prev = 2. * M_PI * (sum / 4. - fsub);
  int N = 4;
  const int Nmax = (NMaxIter >= 6) ? NPhiMax : std::min(NPhiMax, 8 << NMaxIter);
  while(true)
  {
    // doubling: the new nodes are the midpoints of the previous ones
    for(int j = stride / 2; j < NPhiMax; j += stride)
      sum += f_node(j);
    N *= 2;
    stride /= 2;
    const double estimate = 2. * M_PI * (sum / N - fsub);
    if(fabs(estimate - estimate_prev) <= epsTolerance * fabs(estimate) || N >= Nmax)
    {
      NFuncCalls += N;
      return estimate;
    }
    estimate_prev = estimate;
  }
}

// ----- A1 -----

// q(phi) = 2|k| a beta/(a^2+beta^2) * (a cos(phi) e_x' + a sin(phi) e_y' + beta e_z'), beta = xi^2/(1-xi)
double Levy3D_CoulCalc::f1_3d_phiintegrated(const double xi, const double a)
{
  if(xi == 0.)
    return 0.; // valid unless alpha <= 0.5
  const double beta = xi * xi / (1. - xi);
  const double norm = 2. * k_abs * a * beta / (a * a + beta * beta);
  // integral of (f_3d(q) - f_3d_0) / beta over phi
  const double result = phi_integral(norm * a, norm * beta, f_3d_0) / beta;
  return result / (a * a + beta * beta) * xi * (2. - xi) / (1. - xi) / (1. - xi);
}

double Levy3D_CoulCalc::f1_3d_phixi_integrated(const double a)
{
  return integrate([this, a](const double xi) { return f1_3d_phiintegrated(xi, a); }, 0., 1.);
}

double Levy3D_CoulCalc::f1_A1_x_integrand(const double x, const double f1_3d_11)
{
  const double f1_3d_xx = f1_3d_phixi_integrated(x);
  const double f1_3d_1x = f1_3d_phixi_integrated(1. / x);
  const complex<double> gplusc = conj(Hyp.gplus);
  const complex<double> xpow = pow(x, 1. + 2. * I * eta);
  const complex<double> Fm_x2_x2 = Hyp.Fminus(x * x, false) / SQR(x);
  const complex<double> Fm_2x_up = Hyp.Fminus(1. / (x * x), true) * xpow;
  const complex<double> Fm_2x_dw = Hyp.Fminus(1. / (x * x), false) * xpow;
  const complex<double> result =
      pow(1. / (1. + x), 1. + 2. * I * eta) * (4. * I * gplusc * (1. / SQR(x + I) - xpow / SQR(x - I)) * f1_3d_11 + Fm_2x_up * f1_3d_xx + Fm_x2_x2 * f1_3d_1x)
    + pow(1. / (1. - x), 1. + 2. * I * eta) * (4. * I * gplusc * (Ychi * xpow / SQR(x + I) + 1. / SQR(x - I)) * f1_3d_11 - Ychi * Fm_2x_dw * f1_3d_xx + Fm_x2_x2 * f1_3d_1x);
  return real(result);
}

double Levy3D_CoulCalc::get_A1()
{
  const double f1_3d_11 = f1_3d_phixi_integrated(1.); // independent of x, calculated only once
  return -1. / M_PI * integrate([this, f1_3d_11](const double x) { return f1_A1_x_integrand(x, f1_3d_11); }, 0., 1.);
}

// ----- A2 -----

// q(phi) = |k| (1-y)/(1+b y^2) * (sqrt(b)(1+y) cos(phi) e_x' + sqrt(b)(1+y) sin(phi) e_y' + (b y - 1) e_z')
double Levy3D_CoulCalc::f2_3d_phiintegrated(const double y, const double b)
{
  const double norm = k_abs * (1. - y) / (1. + b * y * y);
  // integral of (f_3d(q) - f_3d_2k) / (1+y) over phi
  const double result = phi_integral(norm * sqrt(b) * (1. + y), norm * (b * y - 1.), f_3d_2k) / (1. + y);
  return result * (1. - y) / (1. + b * y * y);
}

// int_{-1}^{1} dy f2_3d_phiintegrated(y, b), with y = x*tan(xi*atan(1/x)), divided by x*atan(1/x)
double Levy3D_CoulCalc::f2_3d_phixi_transformed_integrated(const double x, const double atan1x, const double b)
{
  auto func = [this, x, atan1x, b](const double xi)
  {
    const double cosxiatan = cos(xi * atan1x);
    return f2_3d_phiintegrated(x * tan(xi * atan1x), b) / SQR(cosxiatan);
  };
  return integrate(func, -1., 1.);
}

double Levy3D_CoulCalc::get_f2_3d_11_int()
{
  return integrate([this](const double y) { return f2_3d_phiintegrated(y, 1.); }, -1., 1.);
}

double Levy3D_CoulCalc::get_A2d(const double f2_3d_11_int)
{
  return 2. * imag(Hyp.gplus) / Gamow_factor * f2_3d_11_int;
}

double Levy3D_CoulCalc::f2_A2P_x_integrand(const double x, const double f2_3d_11_int)
{
  const double X = x * x;
  const double atan1x = atan(1. / x);
  const double f2_3d_xx = f2_3d_phixi_transformed_integrated(x, atan1x, X);
  const double f2_3d_1x = f2_3d_phixi_transformed_integrated(x, atan1x, 1. / X);
  // for b = 1, the transformed integral is just the plain y-integral divided by the Jacobian factor x*atan(1/x)
  const double f2_3d_11 = f2_3d_11_int / (x * atan1x);
  const complex<double> gplusc = conj(Hyp.gplus);
  const complex<double> Fm_XX = Hyp.Fminus(4. * X / SQR(1. + X), false);
  const complex<double> result = 1. / (1. - X) * pow((1. + X) / (1. - X), 2. * I * eta)
                               * (Fm_XX * (Ychi * f2_3d_xx - 1. / X * f2_3d_1x) - 4. * gplusc * (Ychi - 1.) * f2_3d_11 / (1. + X));
  return real(result) * 2. * X * atan1x;
}

double Levy3D_CoulCalc::get_A2P(const double f2_3d_11_int)
{
  return 1. / M_PI * integrate([this, f2_3d_11_int](const double x) { return f2_A2P_x_integrand(x, f2_3d_11_int); }, 0., 1.);
}
