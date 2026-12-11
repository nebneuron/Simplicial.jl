"""
    subset_of_a_sequence(face::DirectedCodeword, vertices::CodeWord)

Return the subsequence of `face` formed by retaining the labels in `vertices`.
"""
function subset_of_a_sequence(the_seq::DirectedCodeword,the_subset::CodeWord)::DirectedCodeword
  newseq=DirectedCodeword();
  for i=1:length(the_seq)
    if the_seq[i] in the_subset
       push!(newseq,the_seq[i])
    end
  end
  return newseq
end
