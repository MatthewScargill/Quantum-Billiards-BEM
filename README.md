# Boundary Element Method for Quantum Billiards

Spectrum solver for 2D Helmholtz quantum billiard problems with Dirichlet boundary conditions. Implements a Nyström-based Boundary Element Method (BEM) to construct boundary data, assemble boundary integral operators, and scan wavenumbers to approximate resonant modes. Includes wavefunction visualisation and spectral analysis tools. 

This is a refined version of code originally developed for my master's project (text found in rsc/docs/). It's still a good companion to this repo as the methods are identical, and it provides a comprehensive introduction to the theory involved.

## Overview
Quantum billiards describe particles confined in a 2D region with perfectly reflecting walls. The dynamics of these systems are described by the Helmholtz equation under Dirichlet boundary conditions
```math
(\nabla^2 + k^2)\psi = 0, \quad \psi|_{\partial \Omega} = 0.
```
This equation gives rise to resonant eigenfrequencies $k_i$ which correspond to the energy spectrum of the system ($E_i=k_i^2$). This project applies a **Boundary Element Method (BEM)** to convert this equation into the **Boundary Integral Equation**
```math
\frac{1}{2}\frac{\partial \psi}{\partial \mathbf{n}}(r_{x}) = \int_{\partial\Omega} \frac{\partial G(r_{x},r_{y})}{\partial \mathbf{n}_{x}} \frac{\partial \psi}{\partial \mathbf{n}}(r_{y})  \; \mathrm{d}s_{y},
```
where 
```math
G_{k}(\mathbf{r}, \mathbf{r'}) = \frac{i}{4} H_{0}^{(1)}(k|\mathbf{r}- \mathbf{r'}|)
```
is the 2D free-space Green’s function. This equation is approximated to a matrix equation of the form $A\phi = 0$, where $\phi = \frac{\partial \psi}{\partial r}$, using the Nyström quadrature method. Solutions are deduced by scanning across a range of $k$ and detecting singularities in the boundary operator $A$ via **SVD minima**. Evaluating at individual resonant modes and solving for $\frac{\partial \psi}{\partial r}$ along the boundary allows us to reconstruct physically relevant wavefunction solutions $\psi$ on the billiard as shown below. More generally, evaluating the spacing (Wigner-Dyson) statistics of the spectra of billiard systems allows us to draw parallels between classical and quantum notions of chaos.

## Features

- ✅ Boundary element discretisation of the 2D Helmholtz equation 
- ✅ Multithreaded BEM matrix assembly
- ✅ Optimised Kernel function via Hankel function tabulation
- ✅ Iterative hot-loop Krylov method for fast resonance scanning via singular value analysis
- ✅ Visualisation of wavefunctions inside the billiard  
- ✅ Spectrum unfolding using Weyl’s law  
- ✅ Spacing distribution and spectral statistics analysis  
- ✅ Support for circle, square, rectangle, cardioid, and Bunimovitch stadium geometries

## Directory Structure

- [src/](src/) contains the package entry point, BEM solver, meshes and spectral analysis.
- [ext/QuantumBilliardsPlotsExt/](ext/QuantumBilliardsPlotsExt/) adds visualisation when Plots is loaded.
- [examples/](examples/) contains runnable scripts and a Julia environment with plotting dependencies.
- [test/](test/) contains the solver tests and separate graphics checks.

## Getting started

Load the package with `using QuantumBilliards`. Running or including
`src/QuantumBilliards.jl` directly defines a second module in `Main`.
If Julia reports an existing global called `QuantumBilliards`, restart the
Julia REPL and run your example directly.

Install [Julia](https://julialang.org/downloads/) 1.12 or later in the 1.x series.
Start Julia with `julia --threads=auto` in your own project environment.

### Install from GitHub

Run these commands at the Julia prompt. The package is available by repository URL.

```julia
using Pkg
Pkg.add(url="https://github.com/MatthewScargill/Quantum-Billiards-BEM.git")
```

### Find resonances

The solver runs without a graphics backend. This example samples 300
wavenumbers on a cardioid with 100 boundary points.

```julia
using QuantumBilliards

xs, ns, w, geom_data = cardioid_info(100)
tab = tabulate_hankel(xs, 1.0, 15.0)
spectrum = resonant_modes(1.0, 15.0, 300, xs, ns, w; tab)
println("Resonances found: ", length(spectrum))
```

### Plot a mode (optional)

In the same environment, install Plots once with `Pkg.add("Plots")`.
Loading Plots activates the plotting methods automatically.

```julia
using Plots

p = plot_billiard(xs, ns, w, first(spectrum); tab)
savefig(p, "cardioid.png")
display(p)
```

For headless rendering, set `ENV["GKSwstype"] = "100"` before loading Plots
and omit `display(p)`.

![Example billiard wavefunction](rsc/img/example_billiard.svg)

### Work from a local checkout

To edit the source or run the examples, use [Git](https://git-scm.com/downloads/)
to clone the repository. Run these commands in a terminal. The stadium example
prints the number of resonances and the first ten wavenumbers.

```sh
git clone https://github.com/MatthewScargill/Quantum-Billiards-BEM.git
cd Quantum-Billiards-BEM
julia --project=. -e "using Pkg; Pkg.instantiate()"
julia --project=. --threads=auto examples/stadium.jl
```

The examples environment loads the local package and Plots together. Run the
following from the repository root to generate `cardioid.png`, `weyl.png` and
`spacings.png` in the working directory.

```sh
julia --project=examples -e "using Pkg; Pkg.instantiate()"
julia --project=examples --threads=auto examples/cardioid.jl
julia --project=examples --threads=auto examples/spectral_statistics.jl
```

To use the checkout from a different Julia project, run
`Pkg.develop(path="/path/to/Quantum-Billiards-BEM")` in that project's REPL
after importing Pkg.

### Parallel resonance scans

The `--threads=auto` option enables automatic threading.
The VS Code workspace requests automatic threading for new Julia REPLs.
Check the available worker count with `Threads.nthreads()`.

By default, `resonant_modes` splits the scan into contiguous blocks, one per
available Julia worker up to the number of samples. Each block needs a private
complex matrix (16 N² bytes) plus solver workspace. Set `workers=2` to limit
memory usage or `workers=1` to scan sequentially. Peak detection runs on the
combined results, including the boundaries between blocks.

Parallel scans temporarily set BLAS to one thread and restore the previous
setting on exit. This affects other BLAS users in the same Julia process.
Use `blas_threads=nothing` to preserve the process setting throughout or pass
a positive thread count. Overlapping calls to the scan solver are serialised
to protect this setting.

### VS Code

Open the checkout in VS Code with the Julia extension installed. Use
**Julia: Change Current Environment** to select the repository root for
solver work or the `examples` directory for plotting. Start a new Julia REPL
after changing thread settings. Use `Base.active_project()` to verify the
selected environment.

### Verify the installation

From the repository root, run the solver tests with the first command.
The second command checks image rendering after the examples environment
has been instantiated.

```sh
julia --project=. --threads=auto -e "using Pkg; Pkg.test()"
julia --project=examples test/plots.jl
```

## Further reading

- [Example workflow](rsc/docs/WORKFLOW.md)
- [Optimisation history](rsc/docs/OPTIMISATIONS.md)
- [Master’s thesis](rsc/docs/MMathThesis.pdf)

Questions, extensions, and research discussions are welcome.
