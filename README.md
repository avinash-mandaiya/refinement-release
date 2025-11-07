# refine — Build & Run Guide
This project provides a parallel C implementation of the **refinement** algorithm utilizing divide-and-concur framework,  using OpenMP, LAPACK, and FFTW. It can be compiled and run on both Linux and macOS.
Note: I have tried a few approaches and not all of them will require LAPACK, and FFTW but OPenMP is a must as this is a very computationally intensive project.
 
## 1. Install Dependencies
**Linux (Ubuntu / Debian)**
```bash
sudo apt update
sudo apt install -y build-essential gcc gfortran libopenblas-dev liblapacke-dev libfftw3-dev
```
**macOS (Homebrew)**
```bash
brew install gcc lapack openblas fftw
```

## 2. Build
```bash
make -f refine_full.mk
```
This creates the executable `refine`.
If libraries are in non-standard paths, edit `refine_full.mk`:
```make
CFLAGS  = -O3 -fopenmp -I/path/to/include
LDFLAGS = -L/path/to/lib -fopenmp
LDLIBS  = -llapacke -llapack -lblas -lfftw3 -lgfortran -lm
```
For macOS (Homebrew):
```make
CFLAGS  = -O3 -fopenmp -I/opt/homebrew/include
LDFLAGS = -L/opt/homebrew/lib -fopenmp
LDLIBS  = -llapacke -llapack -lopenblas -lfftw3 -lgfortran -lm
```
## 3. Run Locally
```bash
export OMP_NUM_THREADS = 32 # or 64 depending on the computational resources you possess 
make -f refine_full.mk run  # this compiles and runs the code
```
or manually:
```bash
./refine 1AHO 77 2 L1T1 0.5 1000 20 1e-7 0.0 refine_parms crystal_data_1AHO 0.1 L1.init 0 0.4
```
## 4. Clean and Rebuild
```bash
make -f refine_full.mk clean
make -f refine_full.mk
```
- Adjust `OMP_NUM_THREADS` to match available cores.

