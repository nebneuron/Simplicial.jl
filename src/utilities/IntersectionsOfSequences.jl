"""
    IntersectionsOfSequences(seqs::Vector{DirectedCodeword})

Return the maximal common subsequences of `seqs`. The inputs are ordered
faces with distinct vertex labels, and maximality is with respect to
subsequence inclusion.
"""
function IntersectionsOfSequences(seqs:: Array{DirectedCodeword,1})::Array{DirectedCodeword,1}
  if isempty(seqs);   println("WARNING: the array seqs passed to IntersectionsOfSequences was empty"); return DirectedCodeword[]; end
  if length(seqs)==1; println("WARNING: the array seqs passed to IntersectionsOfSequences had only one sequence; returning the input"); return seqs; end
  V=sort(intersect(seqs...)) # First we find the set of common vertices
  NVertices=length(V)
# Next we compute the simple graph of edge compartibility
  G=Graph(NVertices)
  for i=1:NVertices
      for j=i+1:NVertices
          comp = [(findfirst(==(V[i]), ar) < findfirst(==(V[j]), ar)) for ar in seqs]
          if all(comp) || all( map(!,comp))
            add_edge!(G, i, j);
          end
      end
  end
  mc = maximal_cliques(G)
  Ncliques=length(mc)
  MaximalSequences=Array{DirectedCodeword,1}(undef, Ncliques)
  seq1=seqs[1]
  for i=1:Ncliques;
      MaximalSequences[i]=subset_of_a_sequence(seq1,Set(V[mc[i]]));
  end
  return MaximalSequences
end
