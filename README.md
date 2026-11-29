# SyntheticMassSpectrum.jl

[![Build Status](https://github.com/LarsGoll/SyntheticMassSpectrum.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/LarsGoll/SyntheticMassSpectrum.jl/actions/workflows/CI.yml?query=branch%3Amain)



SyntheticMassSpectrum.jl is a Julia package for generating, reconstructing and visualising synthetic mass spectra. 

## Features

- Generation of synthetic mass spectra using Gaussian peaks and random noise.
- Spectrum reconstruction using Gaussian basis matrices and least-squares fitting.
- Spectrum smoothing and automatic peak detection.
- Visualisation of individual compound spectra and reconstructed spectra.
- Import and export of spectral data using HDF5 and CSV files.

## Usage

Activate the project environment and install the required dependencies:

```julia
using Pkg
Pkg.activate(".")
Pkg.instantiate()
```

The `main.jl` file demonstrates the main functionality of the package, including spectrum generation, reconstruction, visualisation and data export.

```julia
include("main.jl")
```

## Testing

The package includes unit tests for its main functions. To run the tests, execute:

```julia
Pkg.test()
```

## Documentation

All functions are documented using Julia docstrings. An HTML documentation can be generated using Documenter.jl by running the following command from the project directory:

```bash
julia --project=docs docs/make.jl
```

The generated documentation is available at `docs/build/index.html`.