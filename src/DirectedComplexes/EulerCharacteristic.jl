# The following function computes the Euler characteristic of directed complexes and Posets, from the number of the appropriate cells
"""
    EulerCharacteristic(K)
    EulerCharacteristic(betti::Vector{Int})

Return the ordinary Euler characteristic of a simplicial complex, directed
complex, or graded poset by alternating the cell counts from degree zero.
For a vector of Betti numbers, the first entry is the degree-zero count.
"""
EulerCharacteristic(P::GradedPoset)=(dot(P.Nelements[2:end], [(-1)^(k-1) for k=1:(P.dim+1)]))::Int;
EulerCharacteristic(D::DirectedComplex)=EulerCharacteristic(GradedPoset(D))::Int;

# this is the  non-reduced  Euler characteristic of a simplicial complex 
EulerCharacteristic(D::SimplicialComplex)=EulerCharacteristic(fvector(D)[2:end]);

# The following function computes the Euler characteristic of a vector of Betti numbers, assuming they start from \beta_0
EulerCharacteristic(v::Vector{Int})=(dot(v, [(-1)^(k) for k=0:(length(v)-1)]))::Int;
