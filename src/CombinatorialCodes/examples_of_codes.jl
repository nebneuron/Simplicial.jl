"""
This simple function generates the combinatorial code of all possible codewords
on n neurons. Currently this works only for n<32
Usage:
C=FullCode(n)
"""
function FullCode(n::Int)::Simplicial.CombinatorialCode;
if n<1 || n>32 ; error("need the argument to be an integer between 1 and 32"); end
codewords= collect(powerset((1:n)));
return CombinatorialCode(codewords)
end



 """
     BernoulliRandomCode(N, Nwords, p)
 Draw `Nwords` i.i.d. samples from the distribution on `N` bit words given by `N` independent
 Bernoulli trials with success probability `p`.
 """
 function BernoulliRandomCode(N::Int, Nwords::Int, p::Float64)
     R = ((-rand(Nwords, N).+1) .<= p)
     return CombinatorialCode(R)
 end

"""Return the code whose only word is empty, on `Nvertices` ambient vertices."""
function IrrelevantCode(Nvertices::Int=1)
    Nvertices >= 0 || throw(ArgumentError("number of vertices must be nonnegative"))
    return CombinatorialCode([CodeWord()], 1:Nvertices)
end



################   Below are some example codes from the literature



"""
This function computes the combinatorial codes from the table 1 in the [neural ring paper] (https://arxiv.org/abs/1212.4201).
    Usage: C=CombinatorialCodeOnThreeNeurons(label)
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
