
module IntegrationAlgorithms

using NQCDynamics:
    NQCDynamics,
    AbstractSimulation,
    Simulation,
    RingPolymerSimulation,
    DynamicsMethods,
    DynamicsUtils,
    natoms, nbeads, ndofs
using NQCDynamics.DynamicsMethods.SurfaceHoppingMethods
using NQCDynamics.DynamicsMethods.EhrenfestMethods
using NQCCalculators
using OrdinaryDiffEqCore: OrdinaryDiffEqCore, get_fsalfirstlast, OrdinaryDiffEqAlgorithm
using OrdinaryDiffEqSymplecticRK: OrdinaryDiffEqSymplecticRK, VelocityVerlet
using StochasticDiffEq: StochasticDiffEq


struct BCB <: OrdinaryDiffEqAlgorithm end
struct BCBFull <: OrdinaryDiffEqAlgorithm end

struct BCBwithTsit5{T<:OrdinaryDiffEqAlgorithm} <: OrdinaryDiffEqAlgorithm
    electronic_algorithm::T
end

struct BCBWavefunction <: OrdinaryDiffEqAlgorithm end

struct BABwithTsit5{T<:OrdinaryDiffEqAlgorithm} <: OrdinaryDiffEqAlgorithm
    electronic_algorithm::T
end

"""
    RingPolymerMInt <: OrdinaryDiffEqAlgorithm

Second order symplectic momentum integral algorithm applied to NRPMD.

# Reference

[J. Chem. Phys. 148, 102326 (2018)](https://doi.org/10.1063/1.5005557)
"""
struct RingPolymerMInt <: OrdinaryDiffEqAlgorithm end

"""
    MInt <: OrdinaryDiffEqAlgorithm

Second order symplectic momentum integral algorithm.

# Reference

[J. Chem. Phys. 148, 102326 (2018)](https://doi.org/10.1063/1.5005557)
"""
struct MInt <: OrdinaryDiffEqAlgorithm end
struct VerletwithElectronics <: OrdinaryDiffEqAlgorithm end

struct MDEF_BAOAB <: StochasticDiffEq.StochasticDiffEqAlgorithm end
struct BCOCB <: StochasticDiffEq.StochasticDiffEqAlgorithm end

# Simulation Integrators

    # Classical Integrators
# AbstractSimulation{<:Classical} uses VelocityVerlet() - (see ClassicalMethods/classical.jl)
DynamicsMethods.select_algorithm(::Simulation{<:DynamicsMethods.ClassicalMethods.Classical}) = VelocityVerlet()
# AbstractSimulation{<:Langevin} uses StochasticDiffEq.BAOAB(;gamma=sim.method.γ) - (see ClassicalMethods/langevin.jl)

    # Surface Hopping Integrators
DynamicsMethods.select_algorithm(::Simulation{<:DynamicsMethods.SurfaceHoppingMethods.SurfaceHopping}) = BABwithTsit5(OrdinaryDiffEq.Tsit5())
DynamicsMethods.select_algorithm(::Simulation{<:DynamicsMethods.SurfaceHoppingMethods.FSSH}) = BABwithTsit5(OrdinaryDiffEq.Tsit5())
DynamicsMethods.select_algorithm(::Simulation{<:DynamicsMethods.SurfaceHoppingMethods.AbstractIESH}) = VerletwithElectronics()
DynamicsMethods.select_algorithm(::Simulation{<:DynamicsMethods.SurfaceHoppingMethods.ClassicalMasterEquation}) = OrdinaryDiffEq.Tsit5()

    #Ehrenfest Integrators
DynamicsMethods.select_algorithm(::Simulation{<:DynamicsMethods.EhrenfestMethods.Ehrenfest}) = BABwithTsit5(OrdinaryDiffEq.Tsit5())
DynamicsMethods.select_algorithm(::Simulation{<:DynamicsMethods.EhrenfestMethods.EhrenfestNA}) = VerletwithElectronics()

    #MDEF Integrators
DynamicsMethods.select_algorithm(::Simulation{<:DynamicsMethods.ClassicalMethods.AbstractMDEF}) = MDEF_BAOAB()

    #Mapping Varibale Integrators
DynamicsMethods.select_algorithm(::Simulation{<:DynamicsMethods.eCMM}) = MInt()
DynamicsMethods.select_algorithm(::Simulation{<:DynamicsMethods.MappingVariableMethods.SpinMappingW}) = MInt()



#RingPolymerSimulation Integrators

    # Classical Integrators
DynamicsMethods.select_algorithm(::RingPolymerSimulation{DynamicsMethods.ClassicalMethods.Classical}) = BCB()
DynamicsMethods.select_algorithm(::RingPolymerSimulation{<:DynamicsMethods.ClassicalMethods.ThermalLangevin}) = BCOCB()

    # Surface Hopping Integrators
DynamicsMethods.select_algorithm(::RingPolymerSimulation{<:DynamicsMethods.SurfaceHoppingMethods.SurfaceHopping}) = BCBwithTsit5(OrdinaryDiffEq.Tsit5())
DynamicsMethods.select_algorithm(::RingPolymerSimulation{<:DynamicsMethods.SurfaceHoppingMethods.AbstractIESH}) = BCBWavefunction()
DynamicsMethods.select_algorithm(::RingPolymerSimulation{<:DynamicsMethods.SurfaceHoppingMethods.ClassicalMasterEquation}) = BCBFull()

    # Ehrenfest methods
DynamicsMethods.select_algorithm(::RingPolymerSimulation{<:DynamicsMethods.EhrenfestMethods.AbstractEhrenfest}) = BCBwithTsit5(OrdinaryDiffEq.Tsit5())
DynamicsMethods.select_algorithm(::RingPolymerSimulation{<:DynamicsMethods.EhrenfestMethods.EhrenfestNA}) = BCBWavefunction()

    # MDEF methods
DynamicsMethods.select_algorithm(::RingPolymerSimulation{<:DynamicsMethods.ClassicalMethods.AbstractMDEF}) = BCOCB()

    # Mapping Variable Integrators
DynamicsMethods.select_algorithm(::RingPolymerSimulation{<:DynamicsMethods.MappingVariableMethods.eCMM}) = RingPolymerMInt()
DynamicsMethods.select_algorithm(::RingPolymerSimulation{<:DynamicsMethods.MappingVariableMethods.NRPMD}) = RingPolymerMInt()

export BCB
export BCBwithTsit5
export BABwithTsit5
export RingPolymerMInt
export MInt
export MDEF_BAOAB
export BCOCB
export BCBWavefunction
export BCBFull

include("mdef_baoab.jl")
include("bcocb.jl")
include("mint.jl")
include("ringpolymer_mint.jl")
include("bcb_electronics.jl")
include("bab_electronics.jl")
include("bcb.jl")
include("steps.jl")
include("verlet_with_electronics.jl")
include("bcb_wavefunction.jl")
include("bcb_full.jl")

end # module
