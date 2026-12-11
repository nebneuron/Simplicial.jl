

"""
    Laplacians(P::GradedPoset)
    Laplacians(K::SimplicialComplex)
    Laplacians(D::DirectedComplex, maximaldimension=Inf)

Return sparse integer matrices with entry `d+1` acting on degree-`d` chains.
Each matrix is the sum of the up and down Laplacians formed from the signed
boundary operators. Degree zero uses the ordinary graph Laplacian. The
complex or truncated directed complex must have dimension at least one.
"""
function Laplacians(P::GradedPoset)::Array{SparseMatrixCSC{Int64,Int64},1}
if  P.dim<=0; error("This function can only handle complexes of dimension d>=1");end
∂=[BoundaryOperator(P,k) for k=1:P.dim]; # The operator   ∂[k] maps C_k -> C_{k-1}
Laps=typeof(∂)(undef, P.dim+1);
Laps[1]=∂[1]*∂[1]'; # the laplacian at C^0. This coinsides with the "classical" graph Laplacian
for d=1:P.dim-1;
    # Here Laps[d+1] is the laplacian on C^d
    Laps[d+1]=∂[d+1]*∂[d+1]' + ((∂[d])')*∂[d]
end
Laps[P.dim+1]=((∂[(P.dim)])')*∂[P.dim] # The Laplacian at the maximal dimension k=P.dim
return Laps
end


# Laplacians of directed complexes, here maxdim is the maximal dimension we are willing to consider..
Laplacians(D::DirectedComplex, maximaldimension = Inf)=Laplacians(GradedPoset(D, maximaldimension))::Array{SparseMatrixCSC{Int64,Int64},1};




# laplacians of simplicial complexes 
Laplacians(Δ::SimplicialComplex)= Laplacians(DirectedComplex(Δ))::Array{SparseMatrixCSC{Int64,Int64},1};

