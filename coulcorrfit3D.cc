// Example: fit of a synthetic 3D correlation function C(q_out, q_side, q_long) with the full 3D Coulomb
// calculation of Levy3D_CoulCalc, using Minuit2 (part of ROOT, linked with -lMinuit2).
//
// The synthetic data are calculated from the model itself, at known "true" parameters, on a grid in the
// positive octant (the correlation function is symmetric under q_i -> -q_i), and Gaussian noise is added.
// The fit then starts from different parameters and should recover the true ones within the errors.
//
// The bins are distributed over several threads, each with its own Levy3D_CoulCalc instance
// (an instance is not thread-safe, but separate instances are independent).
//
// Usage: ./coulcorrfit3D.exe [bins per axis (default 30)] [number of threads (default: all cores)] [random seed (default 12345)]
// Output: fit results on the screen, and slices of data and fit in coulcorrfit3D.out (plot: coulcorrfit3D.py)

#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <cstdlib>
#include <vector>
#include <string>
#include <thread>
#include <random>
#include <chrono>
#include <algorithm>
#include "Minuit2/FCNBase.h"
#include "Minuit2/MnUserParameters.h"
#include "Minuit2/MnMigrad.h"
#include "Minuit2/MnHesse.h"
#include "Minuit2/FunctionMinimum.h"
#include "Levy3D_CoulCalc.h"

using namespace std;

const double ParticleMass = 0.13957039; // charged pion, GeV/c^2

// Fit parameters: name, true value (for the synthetic data), start value, step, lower and upper limit
struct ParDef { string name; double truth, start, step, low, high; };
const vector<ParDef> pardefs = {
  {"alpha",  1.3,  1.6,  0.05, 0.5,  2.0},
  {"Ro",     6.0,  5.0,  0.2,  0.5, 20.0}, // fm
  {"Rs",     5.0,  5.0,  0.2,  0.5, 20.0}, // fm
  {"Rl",     7.0,  5.0,  0.2,  0.5, 20.0}, // fm
  {"lambda", 0.8,  0.6,  0.05, 0.0,  1.5},
  {"N",      1.0,  1.0,  0.01, 0.5,  1.5}  // normalization
};

// One bin of the 3D correlation function; momenta in GeV/c
struct DataPoint { double qo, qs, ql, C, err; };

// Model: N * C(q) for the parameter vector p (ordered as in pardefs)
double Model(Levy3D_CoulCalc& calc, const vector<double>& p, const DataPoint& d)
{
  return p[5] * calc.Full3DCorrFuncValue(p[0], p[1], p[2], p[3], p[4], d.qo, d.qs, d.ql);
}

// Evaluate the model for all data points in parallel: thread t handles points t, t+Nthreads, ...
vector<double> ModelValues(vector<Levy3D_CoulCalc>& calcs, const vector<double>& p, const vector<DataPoint>& data)
{
  vector<double> values(data.size());
  const size_t Nthreads = calcs.size();
  vector<thread> threads;
  for(size_t t = 0; t < Nthreads; t++)
    threads.emplace_back([&, t]() {
      for(size_t i = t; i < data.size(); i += Nthreads)
        values[i] = Model(calcs[t], p, data[i]);
    });
  for(auto& th : threads)
    th.join();
  return values;
}

// Chi^2 function for Minuit2
class Chi2FCN : public ROOT::Minuit2::FCNBase
{
 public:
  Chi2FCN(const vector<DataPoint>& _data, vector<Levy3D_CoulCalc>& _calcs) : data(_data), calcs(_calcs), Ncalls(0) {}
  double operator()(const vector<double>& p) const override
  {
    const vector<double> values = ModelValues(calcs, p, data);
    double chi2 = 0.;
    for(size_t i = 0; i < data.size(); i++)
      chi2 += pow((data[i].C - values[i]) / data[i].err, 2);
    Ncalls++;
    if(Ncalls % 10 == 0) cerr << "." << flush;
    return chi2;
  }
  double Up() const override { return 1.; } // chi^2: 1 sigma errors at chi2_min + 1
  int GetNcalls() const { return Ncalls; }
 private:
  const vector<DataPoint>& data;
  vector<Levy3D_CoulCalc>& calcs;
  mutable int Ncalls;
};

int main(int argc, char** argv)
{
  const int Nbins = (argc > 1) ? atoi(argv[1]) : 30;
  const int Nthreads = (argc > 2) ? atoi(argv[2]) : max(1u, thread::hardware_concurrency());
  const double qmax = 0.1;     // GeV/c, upper edge of the grid in each direction
  const double sigma = 0.01;   // absolute uncertainty of each data point
  const unsigned int seed = (argc > 3) ? atoi(argv[3]) : 12345;

  // One calculator per thread
  vector<Levy3D_CoulCalc> calcs(Nthreads);
  for(auto& c : calcs)
    c.SetParticleMass(ParticleMass);

  // Synthetic data: bin centers of an Nbins^3 grid in [0,qmax]^3, model at the true parameters plus Gaussian noise
  vector<double> ptrue;
  for(const auto& pd : pardefs)
    ptrue.push_back(pd.truth);
  vector<DataPoint> data;
  const double dq = qmax / Nbins;
  for(int io = 0; io < Nbins; io++)
    for(int is = 0; is < Nbins; is++)
      for(int il = 0; il < Nbins; il++)
        data.push_back({(io + 0.5) * dq, (is + 0.5) * dq, (il + 0.5) * dq, 0., sigma});
  cerr << "Generating " << data.size() << " synthetic data points with " << Nthreads << " threads..." << endl;
  auto t0 = chrono::steady_clock::now();
  const vector<double> Ctrue = ModelValues(calcs, ptrue, data);
  const double tgen = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
  cerr << "  done in " << tgen << " s (this is the time of one chi^2 evaluation)" << endl;
  mt19937 rng(seed);
  normal_distribution<double> noise(0., sigma);
  for(size_t i = 0; i < data.size(); i++)
    data[i].C = Ctrue[i] + noise(rng);

  // Fit
  Chi2FCN fcn(data, calcs);
  ROOT::Minuit2::MnUserParameters upar;
  for(const auto& pd : pardefs)
    upar.Add(pd.name, pd.start, pd.step, pd.low, pd.high);
  cerr << "Fitting (one dot = 10 chi^2 evaluations)";
  t0 = chrono::steady_clock::now();
  ROOT::Minuit2::MnMigrad migrad(fcn, upar);
  ROOT::Minuit2::FunctionMinimum minimum = migrad();
  ROOT::Minuit2::MnHesse hesse;
  hesse(fcn, minimum); // more accurate errors than the estimate from Migrad
  const double tfit = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
  cerr << endl;

  // Results
  const ROOT::Minuit2::MnUserParameterState& state = minimum.UserState();
  const int NDF = data.size() - pardefs.size();
  cout << "Fit " << (minimum.IsValid() ? "converged" : "FAILED") << " in " << tfit << " s, " << fcn.GetNcalls() << " chi^2 evaluations" << endl;
  cout << "chi^2/NDF = " << minimum.Fval() << "/" << NDF << " = " << minimum.Fval() / NDF
       << "  (chi^2 at the true parameters: " << fcn(ptrue) << ")" << endl;
  cout << "Correlation coefficient of alpha and lambda: " << state.Covariance()(0, 4) / (state.Error(0) * state.Error(4)) << endl;
  cout << setw(8) << "param" << setw(10) << "true" << setw(10) << "start" << setw(12) << "fit" << setw(10) << "error" << setw(10) << "pull" << endl;
  vector<double> pfit;
  for(size_t i = 0; i < pardefs.size(); i++)
  {
    const double val = state.Value(i), err = state.Error(i);
    pfit.push_back(val);
    cout << fixed << setprecision(4) << setw(8) << pardefs[i].name << setw(10) << pardefs[i].truth << setw(10) << pardefs[i].start
         << setw(12) << val << setw(10) << err << setw(10) << setprecision(2) << (val - pardefs[i].truth) / err << endl;
  }

  // Slices along each axis, with the other two momenta in the lowest bin: axis, q, C_data, error, C_fit
  const vector<double> Cfit = ModelValues(calcs, pfit, data);
  ofstream out("coulcorrfit3D.out");
  out << "# axis(0=out,1=side,2=long) q[GeV/c] C_data error C_fit" << endl;
  for(int axis = 0; axis < 3; axis++)
    for(int i = 0; i < Nbins; i++)
    {
      const int io = (axis == 0) ? i : 0, is = (axis == 1) ? i : 0, il = (axis == 2) ? i : 0;
      const int idx = (io * Nbins + is) * Nbins + il;
      out << axis << "\t" << (i + 0.5) * dq << "\t" << data[idx].C << "\t" << data[idx].err << "\t" << Cfit[idx] << endl;
    }
  out.close();
  cout << "Slices of data and fit written to coulcorrfit3D.out" << endl;
  return 0;
}
