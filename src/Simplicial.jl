module Simplicial

using Combinatorics: Combinatorics, combinations, permutations, powerset
using Graphs: Graph, add_edge!, maximal_cliques
using IterTools: distinct, subsets
import IterTools: product
using LinearAlgebra: dot, rank
using Random: randperm
using SparseArrays: SparseMatrixCSC, sparse, spzeros
import Libdl
import Pkg

# methods to extend
import Base: in, ==, <=, >=, <, >,*, show, push!, transpose, iszero,
             # start, next, done,
             iterate, eltype, length,
             max,
             setdiff

const PATHOF_Simplicial = @__DIR__
const Void = Cvoid
const is_linux = Sys.islinux
const is_windows = Sys.iswindows
const is_apple = Sys.isapple
export Void, is_linux, is_windows, is_apple

include("core.jl")
include("utilities/auxiliaryoperations.jl")

include("CombinatorialCodes/CombinatorialCodes.jl")
include("CombinatorialCodes/CodeOperations.jl")
include("CombinatorialCodes/PseudoMonomials.jl")
include("CombinatorialCodes/morphisms.jl")
include("CombinatorialCodes/examples_of_codes.jl")

include("SimplicialComplexes/SimplicialComplex.jl")
include("SimplicialComplexes/ExampleSimplicialComplexes.jl")
include("SimplicialComplexes/FiltrationOfSimplicialComplexes.jl")
include("SimplicialComplexes/SimplicialComplexOperations.jl")
include("plotting/PlottingFunctions.jl")

include("DirectedComplexes/DirectedComplex.jl")
include("DirectedComplexes/FiltrationOfDirectedComplexes.jl")
include("DirectedComplexes/Posets.jl")
include("DirectedComplexes/EulerCharacteristic.jl")
include("utilities/subset_of_a_sequence.jl")
include("utilities/IntersectionsOfSequences.jl")

include("HomologyComputations/FiltrationOfZ2Complexes.jl")
include("HomologyComputations/OATLibrary.jl")
include("HomologyComputations/PersistenceIntervals.jl")
include("HomologyComputations/PHATCompatibility.jl")
include("HomologyComputations/Test_PersistenceComputations.jl")

include("Laplacians/CombinatorialLaplacians.jl")
include("utilities/mixed_type_operations.jl")
include("utilities/function_in.jl")
include("deprecations.jl")

export PATHOF_Simplicial

export
# Imported from Base
in, ==, <=, >=, >, <, show, push!, transpose,
# start, next, done,
iterate,
eltype, length,
max,
setdiff,

# core.jl
CodeWord, emptyset, TheIntegerType,
PersistenceIntervalsType, SingleDimensionPersistenceIntervalsType,
AbstractFiniteSetCollection, MaximalSetIterator, facets, max,
isvoid, isirrelevant,

# CombinatorialCodes.jl
AbstractCombinatorialCode, CombinatorialCode,
vertices, HasEmptySet, isvoid, isirrelevant,
link, add, add!, del, del!, matrix_form, sparse_matrix_form, transpose,
FullCode,

# examples_of_codes.jl
BernoulliRandomCode,CombinatorialCodeOnThreeNeurons, IrrelevantCode,

# CodeOperations.jl
union_product, intersection_completion, max_intersection_completion, union_completion, cham,

# morphisms.jl
trunk, core, delta, product, coproduct, trunksmorphism, simplexmap,

# NeuralRing.jl
Pseudomonomial, PseudoMonomialType, pseudomonomialtype, CanonicalForm, canonical_form, ==, <=, *, iszero, degree, vanishes_at,

# SimplicialComplex.jl
AbstractSimplicialComplex, SimplicialComplex,
vertices, matrix_form, dim, dimension, link, del, res, add, fvector, hvector,

# SimplicialComplexOperations.jl
VoidComplex, IrrelevantComplex, Alexander_dual, alexander_dual,

# ExampleSimplicialComplexes.jl
TwoTorus, KleinBottle, PoincareHomologyThreeSphere, DunceHat,

# mixed_type_operations
Bicomplex, polar_complex

###### Not yet organized
export BettiNumbers, BettiNumbers_naive_method
export FiltrationOfSimplicialComplexes, birth, dim, Skeleton, PersistenceIntervals, Intervals2Bettis, DowkerComplex, DowkerPersistentintervals, Sample
export MaximalHomologicalDimension
export PlotBettiCurves
# definitions related to directed complexes
export DirectedCodeword, issubsequence, subset_of_a_sequence, IntersectionsOfSequences, DirectedComplex, Matrix2Permutations, EmptyDirectedCodeword
export GradedPoset, BoundaryOperator, EulerCharacteristic
export phat_compute_betti_numbers, PHAT_BettiNumbers
export PHATarray, compute_PersistenceIntervals_Of_PHAT_array,  FiltrationOfDirectedComplexes, FiltrationOfZ2Complexes, FiltrationOfRandomSequences
export FiltrationOfChainComplexes
export SkeletonOfFiltration
export Laplacians



end
