"""
    setdiff(C::CombinatorialCode, D::CombinatorialCode)

Return the codewords of `C` absent from `D`. Both codes must share the same
ambient vertex set.
"""
function setdiff(C::CombinatorialCode, D::CombinatorialCode)::CombinatorialCode
if C.vertices!=D.vertices error("Both codes need to have the same vertex set") end
E=CombinatorialCode(setdiff(C.words,D.words))
E.vertices=C.vertices
return E
end






# union and intersection products
"""
    union_product(C1, C2)

Compute the union product of codes `C1` and `C2`, under the GrRevLex ordering on both codes.

For ``A = \\{a_1,...,a_m\\}`` a code on ``[d]`` and ``B = \\{b_1,...,b_d\\}`` a code on ``[n]``, the
union product is a code on ``[n]`` defined by
``A ∨ B = \\{ ⋃_{j ∈ a_i} b_j : a_i ∈ A\\}``

More simply, this is the code obtained from the nonzero entries of the product of the matrix
forms of ``A`` and ``B``.

"""
function union_product(C1::AbstractCombinatorialCode, C2::AbstractCombinatorialCode)
    length(vertices(C1)) == length(C2) || throw(DomainError("Cannot multiply codes: C1 on [$(length(vertices(C1)))] while C2 has $(length(C2)) words"))
    B1 = matrix_form(C1)
    B2 = matrix_form(C2)
    return CombinatorialCode(B1 * B2 .> 0)
end

"""
    intersection_completion(C)

A new code consisting of all intersections of one or more codewords of `C`.
"""
intersection_completion(C::AbstractCombinatorialCode) = CombinatorialCode([intersect(cs...) for cs in combinations(collect(C)) if !isempty(cs)], vertices(C))

"""
    max_intersection_completion(C)

A new code consisting of all intersections of one or more maximal codewords of `C`.
"""
max_intersection_completion(C::AbstractCombinatorialCode) = CombinatorialCode([intersect(cs...) for cs in combinations(collect(max(C))) if !isempty(cs)], vertices(C))

"""
    union_completion(C)

Return a code on the same vertices consisting of all unions of one or more
codewords of `C`.
"""
union_completion(C::AbstractCombinatorialCode) = CombinatorialCode([union(cs...) for cs in combinations(collect(C)) if !isempty(cs)], vertices(C))

# other sorts of operations
"""
    cham(C, nu)

Returns a vector of tuples `(sigma,tau)` such that `link(C, sigma, tau)` is the
full code on `nu`

"""
function cham(C::AbstractCombinatorialCode, nu)
    V = sort!(collect(vertices(C)))
    mask = set_to_binary(nu, V)
    return [(V[sigma], V[tau]) for (sigma, tau) in cham(matrix_form(C), mask)]
end
function cham(B::BitMatrix, nu::BitVector)
    length(nu) == size(B, 2) || throw(DimensionMismatch("nu must match the number of vertices"))
    outside = findall(!, nu)
    inside = findall(nu)
    patterns = Dict{Tuple, Set{Tuple}}()
    for row in eachrow(B)
        key = Tuple(row[outside])
        push!(get!(patterns, key, Set{Tuple}()), Tuple(row[inside]))
    end
    chambers = Tuple{Vector{Int},Vector{Int}}[]
    for key in sort!(collect(keys(patterns)))
        length(patterns[key]) == big(2)^length(inside) || continue
        sigma = [outside[i] for i in eachindex(outside) if key[i]]
        tau = [outside[i] for i in eachindex(outside) if !key[i]]
        push!(chambers, (sigma, tau))
    end
    chambers
end
