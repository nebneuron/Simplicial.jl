function phat_library(filename)
    override = get(ENV, "SIMPLICIAL_PHAT", "")
    isempty(override) || return override
    Sys.ARCH == :x86_64 && (Sys.islinux() || Sys.isapple()) ||
        error("Set SIMPLICIAL_PHAT to the path of a compatible native PHAT library")
    name = Sys.isapple() ? "macosx-" * filename : filename
    return joinpath(@__DIR__, "phat", "src", name)
end

function phat_compute_betti_numbers(number_of_cells::UInt64, dimension::UInt64, A::Matrix{Int64})
    result = zeros(Int64, dimension + 1)
    Libdl.dlopen(phat_library("interface_with_julia.so")) do library
        fun = Libdl.dlsym(library, :compute_betti_numbers)
        ccall(fun, Cvoid, (UInt64, UInt64, Ptr{Int64}, Ptr{Int64}), number_of_cells, dimension, A, result)
    end
    return result
end




"""
Usage: Betti=PHAT_BettiNumbers(D); # here D is a directed complex.
This function inputs a directed complex and computes the Z_2 homology using the PHAT library
"""
function PHAT_BettiNumbers(D::DirectedComplex, maxdim=D.dim)::Array{Int64,1}
         D.dim < 0 && return Int64[]
         print("Computing the poset structure..")
         P=GradedPoset(D, maxdim);  print("..done! Now compute the Z_2-homology using the PHAT library..")
         #### first we compute the array cells
         Ncells=sum(P.Nelements)-1;
         cells=Array{Int,1}([]); # initialize as empty
         currentcellnumber=0;
      AbsoluteCellNumbers=    (VERSION < v"0.7.0")  ?      Array{Array{Int,1},1}(maxdim+1) :   Array{Array{Int,1},1}(undef, maxdim+1);
         for d=0:maxdim;
             # First, we enumerate the absolute cell numbers
             if d==0 ;
                 AbsoluteCellNumbers[1]=collect(0:P.Nelements[2]-1);
             else
             newcellnumber=AbsoluteCellNumbers[d][end]+1
             AbsoluteCellNumbers[d+1]=collect(newcellnumber:newcellnumber+P.Nelements[d+2]-1);
             end

             # now we push the appropriate numbers into the array cells
             for k=1:P.Nelements[d+2];
                 if d==0;    append!(cells,[currentcellnumber+1,0,-1]);
                 else        append!(cells,[currentcellnumber+1,d])
                             append!(cells, map(x-> x+1, sort(AbsoluteCellNumbers[d][P.boundaries[d+2][k]])));
                             push!(cells,-1);
                 end
                 currentcellnumber+=1
             end
         end
         println("..done."); 
         ### finished computing the array cells
         return phat_compute_betti_numbers(convert(UInt64,Ncells),convert(UInt64,maxdim),reshape(cells, 1,length(cells)))
end

"""
This function plugs the phat executable for julia PHAT interface, written by Pawel Dlotko

"""
function compute_PersistenceIntervals_Of_PHAT_array(number_of_cells::UInt64,dimension::UInt64,A::Array{Int64,2})::Vector{Int}
    dimension == number_of_cells + 1 || throw(ArgumentError("PHAT requires one output entry per cell plus a delimiter"))
    result = zeros(Int64, dimension)
    Libdl.dlopen(phat_library("interface_with_julia_May2018.so")) do library
        fun = Libdl.dlsym(library, :compute_persistence_intervals)
        ccall(fun, Cvoid, (UInt64, UInt64, Ptr{Int64}, Ptr{Int64}), number_of_cells, dimension, A, result)
    end
    return result
end









"""
This function returns the persistence diagrams of FiltrationOfZ2Complexes
example usage: 

P=PersistenceIntervals(Fz); 
show(P); 
"""
function PersistenceIntervals(complex::Simplicial.FiltrationOfZ2Complexes)::Simplicial.PersistenceIntervalsType
    isempty(complex.dimensions) && return PersistenceIntervalsType()
    ncells = UInt64(length(complex.dimensions))
    raw = compute_PersistenceIntervals_Of_PHAT_array(ncells, ncells + 1, PHATarray(complex))
    # The shipped May 2018 binary returns 1-based cell IDs, while the C++ source
    # returns 0-based IDs. Every cell appears exactly once among the endpoints.
    offset = 0 in raw ? 1 : 0
    bars = [Tuple{Float64,Float64}[] for _ in 0:complex.dim]
    infinite = false
    i = 1
    while i <= length(raw)
        if raw[i] == -1
            infinite = true
            i += 1
            continue
        end
        cell = raw[i] + offset
        birth = complex.birth[cell]
        death = infinite ? Inf : complex.birth[raw[i+1] + offset]
        if death != birth
            push!(bars[complex.dimensions[cell]+1], (birth, death))
        end
        i += infinite ? 1 : 2
    end
    return [hcat(first.(intervals), last.(intervals)) for intervals in bars]
end



"""
 function PersistenceIntervals(FD::Simplicial.FiltrationOfDirectedComplexes)::Simplicial.PersistenceIntervalsType
 Example usage:
 max_simplices = [ Int16[1,2],Int16[2,3],Int16[3,4],Int16[1,4] ]
 births = [0,1,2,3]
 facet_complex = FiltrationOfDirectedComplexes(max_simplices, births)
 P=PersistenceIntervals(facet_complex );
 show(P)
"""
function PersistenceIntervals(FD::Simplicial.FiltrationOfDirectedComplexes)::Simplicial.PersistenceIntervalsType
return   PersistenceIntervals(FiltrationOfZ2Complexes(FD));
end



