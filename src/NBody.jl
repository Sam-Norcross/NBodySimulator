module NBody

using Plots
using DifferentialEquations
using LinearAlgebra
using Distributions
using InitialMassFunctions
using SpecialFunctions

include("NBodySolve.jl")
include("InitialConditions.jl")

end
