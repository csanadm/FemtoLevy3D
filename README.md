# Correlation function calculation with a 3D Lévy source and Coulomb FSI

 Bose-Einstein correlation function integral calculation based on a 3D, not necessarily spherical Lévy source, incorporating the Coulomb final-state interaction. Most of the integrals can be performed analytically, only very well behaving integrals remain, similarly to <a href="https://github.com/csanadm/CoulCorrLevyIntegral/">https://github.com/csanadm/CoulCorrLevyIntegral/</a>.

These codes form the basis of the publication _A self-consistent calculation of non-spherical Bose–Einstein correlation functions with Coulomb final-state interaction_, <a href="https://doi.org/10.1140/epjc/s10052-026-15776-z">Eur.Phys.J.C **86** (2026) 5, 560</a> [<a href="https://arxiv.org/abs/2601.19626">arXiv:2601.19626</a>] by M. I. Nagy, M. Csanád, and D. Kincses. The authors of the paper jointly developed all the codes in this repository.

## Description
This package contains a calculation for quantum-statistical correlation functions, including Coulomb-correction, based on analytic results and final numerical integration.

## Dependencies
For the calculation to work, the following libraries are needed:
- **C++**:
  - `boost`: for numerical integration (`Boost.Math`, which requires C++14 or later; the `Makefile` uses C++17).
  - `ROOT`: for some of the plotting scripts and fitting tests. `Minuit2` is also required for the fit tests.
- **Python**:
  - `numpy`: for data handling.
  - `matplotlib`: for plotting.

## File content

### Basics
- [**README.md**](README.md): This README file
- [**Makefile**](Makefile): Using `make all`, it will create all executables (which will have the suffix `.exe`); dependencies are stored in the `deps` directory (created automatically)

### Libraries
- [**Levy3D_CoulCalc.cpp**](Levy3D_CoulCalc.cpp): The main calculator class, containing the formulas and the final integral (via the Gauss-Kronrod method of `boost`)
- [**Levy3D_CoulCalc.h**](Levy3D_CoulCalc.h): Header file for the `Levy3D_CoulCalc` class
- [**HypCalculator.cpp**](HypCalculator.cpp): The functions in this class calculate the hypergeometric function 2F1.
- [**HypCalculator.h**](HypCalculator.h): Header file for the `HypCalculator` class
- [**functions.cpp**](functions.cpp): Auxiliary functions, such as the Gamma function
- [**functions.h**](functions.h): Header file for `functions.cpp`
- [**basics.h**](basics.h): Basic constants, needed for all calculations
- [**my_includes.h**](my_includes.h): A few general ROOT and other includes

### Testing of the libraries
- [**coulcorrtest.cc**](coulcorrtest.cc): An example code for testing the library
- [**coulcorrtest.py**](coulcorrtest.py): A `python` plotter for the test result
- [**coulcorrcompare.cc**](coulcorrcompare.cc): Comparing the new 3D calculation to an approximation where the Coulomb correction is calculated based on a spherically symmetric source
- [**coulcorrcompare.py**](coulcorrcompare.py): A `python` plotter for comparing the full and the approximative result, from `coulcorrcompare.cc`
- [**coulcorrcompare.betatest.cc**](coulcorrcompare.betatest.cc): Calculating the $\beta_{T}$-dependence of the average relative difference between the full calculation and the approximation
- [**coulcorrcompare.betatest.py**](coulcorrcompare.betatest.py): A `python` plotter for the $\beta_{T}$-dependence of the relative difference, calculated via `coulcorrcompare.betatest.cc`
- [**coulcorrcompare.2D.cc**](coulcorrcompare.2D.cc): Comparing the new 3D calculation to the approximation, a 2D version
- [**coulcorrcompare.2D.plot.cc**](coulcorrcompare.2D.plot.cc): A `ROOT` plotter for the results of `coulcorrcompare.2D.cc`
- [**coulcorrfit3D.cc**](coulcorrfit3D.cc): An example 3D fit with `Minuit2`, to synthetic data generated from the model with known parameters and Gaussian noise; the bins are evaluated in parallel threads
- [**coulcorrfit3D.py**](coulcorrfit3D.py): A `python` plotter for slices of the synthetic data and the fit, from `coulcorrfit3D.cc`


## Running the codes
- A `make all` command creates all executables (they will have the `.exe` suffix), or a specific `make <codename>.exe` command produces just the given executable (here `<codename>` can be for example `coulcorrtest` or `coulcorrcompare`).
- One shall run `./coulcorrtest.exe > coulcorrtest.out` and then `python coulcorrtest.py` to produce a test plot (can edit `coulcorrtest.cc` to make the plot for different parameters).
- The code `coulcorrcompare.cc` should also be run as  `./coulcorrcompare.exe > coulcorrcompare.out`, which then can be plotted as `python coulcorrcompare.py`.
- Similarly, `./coulcorrcompare.betatest.exe > coulcorrcompare.betatest.txt` and then `python coulcorrcompare.betatest.py` produce the $\beta_{T}$-dependence plot.
- `./coulcorrfit3D.exe [bins per axis] [threads] [random seed]` (defaults: 30, all cores, 12345) runs the example fit and prints the fitted parameters next to the true ones; then `python coulcorrfit3D.py` plots slices of data and fit. With the default $30^3$ = 27000 bins, one $\chi^2$ evaluation takes about 35 s divided by the number of threads, and the fit needs about 300 evaluations; for a quick test, use e.g. 10 bins per axis.
- `./coulcorrcompare.2D.exe` writes `coulcorrcompare.2D.root`, which is then plotted by `./coulcorrcompare.2D.plot.exe`.

## Usage and accuracy
- The public interface of `Levy3D_CoulCalc` uses radii in fm, momenta in GeV/$c$ and masses in GeV/$c^2$: `SetParticleMass(m)`, `Full3DCorrFuncValue(alpha, Ro, Rs, Rl, lambda, Qo, Qs, Ql)` and `Full3DCoulCorrValue(...)`.
- `SetIntegrationProperties(NMaxIter, epsTolerance)` sets the maximal bisection depth and the relative tolerance of the nested integrals (defaults: 3 and $10^{-2}$). With the defaults, the integration error of $C(q)$ is a few times $10^{-5}$, and at most about $3\times10^{-4}$ for very elongated sources. One evaluation takes a few milliseconds.
- An instance is not thread-safe; for parallel calculations, use one instance per thread.

## Example results

### An example result
<img width="600" alt="coulcorrtest" src="https://github.com/user-attachments/assets/b1ad9c6c-1c84-4adc-8dc0-bcabbaf783ba" />

### Comparison between the full calculation and an approximation
<img width="600" alt="coulcorrcompare" src="https://github.com/user-attachments/assets/152acf79-b01a-45ac-9ba4-e40082c92e24" />

### Difference between the full calculation and an approximation
<img width="400" alt="coulcorrcompare betatest" src="https://github.com/user-attachments/assets/1611abd3-e52a-45cd-a19f-04c858229eed" />

### 2D differences
<img width="600" alt="coulcorrcompare 2D Cdiff" src="https://github.com/user-attachments/assets/759b0bc7-f480-4c0d-a0b7-aff0b6eb499f" />


### Example 3D fit to synthetic data
Slices of the synthetic data ($30^3$ bins, true parameters $\alpha=1.3$, $R_{\mathrm{out}}=6$ fm, $R_{\mathrm{side}}=5$ fm, $R_{\mathrm{long}}=7$ fm, $\lambda=0.8$) and of the fit from `coulcorrfit3D.cc`, along each axis with the other two momentum components in the lowest bin
<img width="600" alt="coulcorrfit3D" src="images/coulcorrfit3D.png" />
