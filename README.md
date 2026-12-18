# ThermalResponseTest.jl

[![CI](https://github.com/GHE-jl/ThermalResponseTest.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/GHE-jl/ThermalResponseTest.jl/actions/workflows/CI.yml)
[![Docs](https://img.shields.io/badge/docs-blue.svg)](https://GHE-jl.github.io/ThermalResponseTest.jl/)
[![License: AGPL v3](https://img.shields.io/badge/License-AGPLv3-blue.svg)](https://www.gnu.org/licenses/agpl-3.0)

A Julia package to interpret **thermal response tests (TRT)** performed on ground heat exchangers.
From a measured TRT log, it estimates the **ground thermal conductivity**, the effective borehole
thermal resistance and, with the moving ground models, the groundwater Darcy velocity. It offers
two families of methods: fast **first-order approximations** with the infinite line source
(Pasquier, 2018), on the heating and recovery phases and on the time derivative of the temperature,
and **model inversion**, a bounded least-squares fit of any ground model to the whole test.

The package is the interpretation layer of the GHE.jl ecosystem: the inversions use the ground
models of [GroundResponse.jl](https://github.com/GHE-jl/GroundResponse.jl) and the `gfunction` of
[GroundHeatExchanger.jl](https://github.com/GHE-jl/GroundHeatExchanger.jl).

## Installation

```julia
using Pkg
Pkg.add("ThermalResponseTest")
```

## Example

```julia
using ThermalResponseTest

# TRT log [Time, Power (W), T_in (°C), T_out (°C)], split into heating and recovery
trt = load_trt_data(joinpath(pkgdir(ThermalResponseTest), "data", "TRT_CL_2Phases.csv"))
dataset = decompose_trt(trt)

H, rb, Cs = 138.0, 0.075, 2.0e6                       # depth [m], radius [m], Cs [J/m³K]
k_H, Rbₑ, _, _ = fit_ils_foa_T(dataset, H, rb, Cs)   # heating phase: k ≈ 3.3 W/m·K
k_R, _, _ = fit_ils_foa_T_recovery(dataset, H, rb)  # recovery phase: k ≈ 3.2 W/m·K
```

## Documentation

The [documentation](https://GHE-jl.github.io/ThermalResponseTest.jl/) has a tutorial, the data
utilities, the interpretation theory and the API reference. The `script/` folder (own environment,
`julia --project=script script/<name>.jl`) reproduces its figures and numbers.
