

<p align="right">
  <a href="https://nqcd.github.io/NQCDynamics.jl/stable/">
    <img src="https://github.com/NQCD/NQCDLogo/blob/main/images/logo_with_text.png" alt="NQCDynamics.jl logo"
         title="NQCDynamics.jl" align="right" height="60"/>
  </a>
</p>

# NQCDynamics.jl

| **Documentation**                                     | **Build Status**                                |  **License**                     |
|:------------------------------------------------------|:----------------------------------------------- |:-------------------------------- |
| [![][docs-img]][docs-url] [![][ddocs-img]][ddocs-url] | [![][ci-img]][ci-url] [![][ccov-img]][ccov-url] [![NQCDynamics coverage](https://codecov.io/gh/NQCD/NQCDynamics.jl/branch/main/graph/badge.svg?flag=NQCDynamics.jl)][ccov-url] | [![][license-img]][license-url]  |

[ddocs-img]: https://img.shields.io/badge/docs-dev-blue.svg
[ddocs-url]: https://nqcd.github.io/NQCDynamics.jl/dev/

[docs-img]: https://img.shields.io/badge/docs-stable-blue.svg
[docs-url]: https://nqcd.github.io/NQCDynamics.jl/stable/

[ci-img]: https://github.com/nqcd/NQCDynamics.jl/actions/workflows/CI.yml/badge.svg
[ci-url]: https://github.com/nqcd/NQCDynamics.jl/actions/workflows/CI.yml

[ccov-img]: https://codecov.io/gh/NQCD/NQCDynamics.jl/branch/main/graph/badge.svg
[ccov-url]: https://codecov.io/gh/NQCD/NQCDynamics.jl

[license-img]: https://img.shields.io/github/license/NQCD/NQCDynamics.jl
[license-url]: https://github.com/NQCD/NQCDynamics.jl/blob/main/LICENSE

**Fast and flexible nonadiabatic molecular dynamics in Julia!**

-  🚗 **Fast:** uses [DifferentialEquations.jl](https://docs.sciml.ai/DiffEqDocs/stable/) for efficient dynamics.
-  🪚 **Extensible:** plenty of room for more methods.
- ⚛️ **Transferable:** handles both simple models and atomistic systems.
- 👩‍🏫 **Helpful:** extended documentation with plenty of examples.

<p align="center">
<a href="https://nqcd.github.io/NQCDynamics.jl/stable/"><strong>Explore the NQCDynamics.jl docs 📚</strong></a>
</p>

---

With this set of packages, you can generate the initial conditions and perform the dynamics for your nonadiabatic dynamics simulations.
Tight integration with [DifferentialEquations.jl](https://docs.sciml.ai/DiffEqDocs/stable/)
makes the implementation of new methods relatively simple since we
build upon an already successful package providing a vast array of features.
We hope that the package will be of use to new students and experienced researchers alike, acting as a tool for learning and for developing new methods.

> [!NOTE]
> [ACEregistry](https://github.com/ACEsuit/ACEregistry) must be installed if you are running Julia < v1.11. 

--- 

If you find this package to be useful, please cite the following paper:

J. Gardner et al., "NQCDynamics.jl: A Julia package for nonadiabatic quantum classical molecular dynamics in the condensed phase" <a href="https://pubs.aip.org/aip/jcp/article-abstract/156/17/174801/2841279/NQCDynamics-jl-A-Julia-package-for-nonadiabatic?redirectedFrom=fulltext"> J. Chem. Phys. 156, 174801 (2022) </a>


---

## NQCDynamics.jl and subpackages

```mermaid
flowchart LR
    Root["repository root"] --> RP["RingPolymerArrays.jl/"]
    Root --> Base["NQCBase.jl/"]
    Root --> Models["NQCModels.jl/"]
    Root --> Calc["NQCCalculators.jl/"]
    Root --> Dist["NQCDistributions.jl/"]
    Root --> Dyn["NQCDynamics.jl/"]
    Root --> Docs["docs/<br/>one documentation site for all packages"]
    Root --> Bench["benchmarks/<br/>Benchmarks and more complicated workflows than unit tests"]
```

Every package directory contains `Project.toml`, `src/`, `test/` and (where needed) `ext/` for package extensions.
The root `Rename-me-to-Project.toml` is a development environment for all six packages at once, making it easiest to test functionality between all subpackages. 

| Package | What it's used for |
|---|---|
| NQCDynamics | Uses all other packages to build initial conditions, run dynamics methods and analyse output. |
| NQCBase | defines atoms, periodic cells, unit conventions, and structure input/output. |
| NQCModels | defines model potentials, both classical (single electronic state) or quantum (multiple electronic states), and couplings between them. |
| NQCDistributions | defines how to sample positions, velocities or electronic states |
| NQCCalculators | caches quantities between models from NQCModels and Dynamics methods from NQCDynamics. |
| RingPolymerArrays | provides representations for ring polymer systems using the imaginary-time path integral formalism. |

## Development: Where do I start?

| I want to... | Look at |
|---|---|
| add a new model | `NQCModels.jl/src/`, then `docs/src/devdocs/models.md` |
| change how model quantities are evaluated or cached | `NQCCalculators.jl/src/` |
| add a dynamics method | `NQCDynamics.jl/src/DynamicsMethods/`, then `docs/src/devdocs/new_methods.md` |
| add a distribution to sample from | `NQCDistributions.jl/src/` (the distribution) and `NQCDynamics.jl/src/InitialConditions/` (use in simulations) |
| change results storage or analysis | `NQCDynamics.jl/src/DynamicsOutputs.jl`, `NQCDynamics.jl/src/Analysis/` |
| change atoms, cells, units or structure IO | `NQCBase.jl/src/` |
| change ring polymer array operations | `RingPolymerArrays.jl/src/` |
| change how trajectories run in parallel | `NQCDynamics.jl/src/Ensembles/` |
| add a GPU or optional-package extension | the `ext/` directory of the relevant package |
