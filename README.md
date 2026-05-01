# mc-eds-pricer

A **header-only C++ library** for pricing European options via Monte Carlo simulation of stochastic differential equations (SDEs). Implements Euler-Maruyama and Milstein discretisation schemes with antithetic variates for variance reduction.

Built as a portfolio project targeting computational statistics and quantitative finance roles.

## Features

- **Generic SDE engine** — templated `SchemaEDS<State, Generator>` class supporting any drift-diffusion model
- **Three models** — Black-Scholes, Ornstein-Uhlenbeck, Cox-Ingersoll-Ross (CIR)
- **Two discretisation schemes** — Euler-Maruyama and Milstein (CIR)
- **Variance reduction** — antithetic variates with `step_with_xi` interface
- **Exit times** — first passage time computation with generic domain predicates
- **Confidence intervals** — `prix_avec_IC` returns price ± margin
- **Validation notebooks** — 3 Jupyter notebooks with analytical benchmarks
- **Automated tests** — Catch2 test suite

## Project structure

```
mc-eds-pricer/
├── include/
│   ├── schema_eds.hpp      # Core SDE simulation engine
│   ├── generateurs.hpp     # EulerBS, EulerOU, EulerCIR, MilsteinCIR
│   ├── domaines.hpp        # Intervalle<K>, Negation<Domain>
│   └── catch.hpp           # Catch2 v2 header
├── src/
│   ├── main.cpp
│   └── validation_bs.cpp
├── tests/
│   └── test_schema.cpp
└── notebooks/
    ├── 01_validation_BS.ipynb
    ├── 02_convergence_schema.ipynb
    └── 03_reduction_de_variance.ipynb
```

## Build

```bash
cmake -B build
cmake --build build
```

Run the tests:

```bash
./build/tests -s
```

## Design

The library uses **static polymorphism** (templates, no virtual functions). Each generator is a functor with the signature:

```cpp
template <class RNG>
double operator()(double t, double dt, double x, RNG& g) const;
```

This makes it straightforward to add new SDE models without modifying the core engine.

## Models

| Model | SDE | Use case |
|-------|-----|----------|
| Black-Scholes | $dS = rS\,dt + \sigma S\,dW$ | Equity option pricing |
| Ornstein-Uhlenbeck | $dX = \theta(m - X)\,dt + \sigma\,dW$ | Mean-reverting processes |
| CIR | $dX = \kappa(\theta - X)\,dt + \sigma\sqrt{X}\,dW$ | Interest rate / variance modelling |

## Notebooks

**01 — Black-Scholes validation**: trajectory visualisation, log-normal terminal distribution, Monte Carlo convergence ($O(1/\sqrt{M})$), price comparison against the closed-form Black-Scholes formula across 5 parameter sets.

**02 — Scheme convergence**: strong convergence comparison of Euler-Maruyama ($O(\sqrt{h})$) vs Milstein ($O(h)$) on CIR, using shared Brownian paths.

**03 — Variance reduction**: box plot comparison of naive vs antithetic Monte Carlo estimates, demonstrating variance reduction by a factor ≥ 2.

## Validation results (Black-Scholes Call)

| S₀ | K | r | σ | T | Analytical | Monte Carlo |
|----|---|---|---|---|-----------|-------------|
| 100 | 100 | 0.05 | 0.2 | 1.0 | 10.4506 | ≈ 10.45 |
| 100 | 110 | 0.05 | 0.2 | 1.0 | 6.0400 | ≈ 6.04 |
| 100 | 90 | 0.05 | 0.2 | 1.0 | 16.7340 | ≈ 16.73 |
| 100 | 100 | 0.05 | 0.4 | 1.0 | 17.8024 | ≈ 17.80 |
| 100 | 100 | 0.05 | 0.2 | 0.5 | 6.8863 | ≈ 6.89 |

## Requirements

- C++17 compiler (GCC, Clang, MSVC)
- CMake ≥ 3.14
- Python 3 + matplotlib + numpy + scipy (for notebooks)

## License

MIT
