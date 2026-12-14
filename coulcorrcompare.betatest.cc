#include <iostream>
#include <cmath>
#include "Levy3D_CoulCalc.h"

using namespace std;

const double hbarcgev = 0.1973269631;

// Average relative difference between the full 3D calculation and the approximation with a spherical Coulomb
// correction, as a function of beta_T; the output is plotted by coulcorrcompare.betatest.py
int main()
{
  Levy3D_CoulCalc* ccc = new Levy3D_CoulCalc();
  ccc->SetParticleMass(0.13957039);

  const double alpha = 1.2;
  const double Ro = 5.7;
  const double Rs = 5.0;
  const double Rl = 6.8;
  const double lambda = 0.8;
  const double qmax = 0.1; // average over |q| < qmax

  const double betaTvalues[] = {0.5, 0.6, 0.7, 0.8, 0.9, 0.92, 0.94, 0.95, 0.96, 0.97, 0.98, 0.99};
  for(const double betaT : betaTvalues)
  {
    const double RoPCMS = Ro / sqrt(1 - betaT * betaT);
    const double RPCMS = sqrt((RoPCMS * RoPCMS + Rs * Rs + Rl * Rl) / 3);
    double diff = 0;
    int npoints = 0;
    for(double Qo = 0.001; Qo < 0.150; Qo += 0.01)
      for(double Qs = 0.001; Qs < 0.150; Qs += 0.01)
        for(double Ql = 0.001; Ql < 0.150; Ql += 0.01)
        {
          if(sqrt(Qo * Qo + Qs * Qs + Ql * Ql) > qmax) continue;
          const double QoPCMS = Qo * sqrt(1 - betaT * betaT);
          const double Cfull = ccc->Full3DCorrFuncValue(alpha, RoPCMS, Rs, Rl, lambda, QoPCMS, Qs, Ql);
          const double Capprox = 1 - lambda + lambda * ccc->Full3DCoulCorrValue(alpha, RPCMS, RPCMS, RPCMS, 1.0, QoPCMS, Qs, Ql)
                                 * (1.0 + exp(-pow((Qo * Qo * Ro * Ro + Qs * Qs * Rs * Rs + Ql * Ql * Rl * Rl) / hbarcgev / hbarcgev, alpha / 2.0)));
          diff += fabs(Cfull - Capprox) / Cfull;
          npoints++;
        }
    cout << betaT << "\t" << diff / npoints << endl;
    cerr << ".";
  }
  cerr << endl;

  delete ccc;
  return 0;
}
