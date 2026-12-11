
# TODO [ABK 4/03] -- I would suggest moving these to where the DirectedComplex
# type is defined

# This is the sequence membership function
function in(word::AbstractVector{<:Integer}, D::DirectedComplex)
    return any(facet -> issubsequence(word, facet), D.facets)
end
