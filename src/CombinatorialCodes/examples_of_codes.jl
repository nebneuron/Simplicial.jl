"""
    FullCode(n::Int)

Return all subsets of the labels `1:n` as codewords. The accepted range is
`1 ≤ n ≤ 32`. The result materializes all `2^n` words.
"""
function FullCode(n::Int)::Simplicial.CombinatorialCode;
if n<1 || n>32 ; error("need the argument to be an integer between 1 and 32"); end
codewords= collect(powerset((1:n)));
return CombinatorialCode(codewords)
end



 """
     BernoulliRandomCode(N, Nwords, p)
 Draw `Nwords` independent `N`-bit samples with probability `p` for each bit
 to be one. Return the code of distinct sampled words.
 """
 function BernoulliRandomCode(N::Int, Nwords::Int, p::Float64)
     R = ((-rand(Nwords, N).+1) .<= p)
     return CombinatorialCode(R)
 end

"""
    IrrelevantCode(Nvertices::Int=1)

Return the code whose only word is empty, on the labels `1:Nvertices`.
"""
function IrrelevantCode(Nvertices::Int=1)
    Nvertices >= 0 || throw(ArgumentError("number of vertices must be nonnegative"))
    return CombinatorialCode([CodeWord()], 1:Nvertices)
end



################   Below are some example codes from the literature



"""
    CombinatorialCodeOnThreeNeurons(label::String)

Return the three-neuron example with the given label from Table 1 of
[The Neural Ring](https://doi.org/10.1007/s11538-013-9860-3).
For example, `CombinatorialCodeOnThreeNeurons("A1")` returns `FullCode(3)`.
Unsupported labels raise an `ArgumentError`.
"""
function CombinatorialCodeOnThreeNeurons(label::String)::CombinatorialCode
    C = nothing
if label=="A1"; return FullCode(3); end;
if label=="A2"; C=CombinatorialCode([emptyset, CodeWord([1]), CodeWord([2]),CodeWord([1,2]),CodeWord([1,3]),CodeWord([1,2,3])] ); end;
if label=="A16"; C=CombinatorialCode([emptyset,CodeWord([1]), CodeWord([2,3]), CodeWord([1,2,3])] ); end;
if label=="A17"; C=CombinatorialCode([emptyset,CodeWord([1,2]), CodeWord([1,3]), CodeWord([1,2,3])] ); end;
if label=="A18"; C=CombinatorialCode([emptyset,CodeWord([1]), CodeWord([1,2,3])] ); end;
if label=="A19"; C=CombinatorialCode([emptyset,CodeWord([1,2]), CodeWord([1,2,3])] ); end;
if label=="A20"; C=CombinatorialCode([emptyset,CodeWord([1,2,3])] ); end;

if label=="I1" ; C=CombinatorialCode([emptyset, CodeWord([1]),  CodeWord([2])] );end
if label=="H1" ; C=CombinatorialCode([emptyset] ); end
if label=="G1" ; C=CombinatorialCode([emptyset, CodeWord([1])] ); end
if label=="F1" ; C=CombinatorialCode([emptyset, CodeWord([1]), CodeWord([2]),CodeWord([1,2])] ); end
if label=="F2" ; C=CombinatorialCode([emptyset, CodeWord([1]), CodeWord([1,2])] ); end
if label=="F3" ; C=CombinatorialCode([emptyset,  CodeWord([1,2])] ); end
isnothing(C) && throw(ArgumentError("no three-neuron example implemented for label $label"))
C.vertices=Set{eltype(C.vertices)}(1:3);

return C
end
