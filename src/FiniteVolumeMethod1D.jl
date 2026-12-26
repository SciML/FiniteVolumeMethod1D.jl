module FiniteVolumeMethod1D

using CommonSolve: CommonSolve, solve
using SciMLBase: SciMLBase, CallbackSet, DiscreteCallback, ODEFunction, ODEProblem
using SparseArrays: sparse

export FVMGeometry, BoundaryConditions, FVMProblem
export Dirichlet, Neumann
export solve

include("geometry.jl")
include("boundary_conditions.jl")
include("problem.jl")
include("equations.jl")
include("solve.jl")

include("precompilation.jl")

end # module
