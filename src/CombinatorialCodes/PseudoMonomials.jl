
"""
    Pseudomonomial(x, y)

Represent the product of factors `xᵢ` for labels in `x` and `(1 - xⱼ)` for
labels in `y`. Supply two `CodeWord` sets or two vectors of vertex labels.
"""
struct Pseudomonomial
	x::CodeWord
	y::CodeWord
	function Pseudomonomial(x::CodeWord, y::CodeWord)
        return new(x,y)
    end
	function Pseudomonomial(x::Vector, y::Vector) # a conversion utility
		return new(CodeWord(x),CodeWord(y))
	end
end

"""
    degree(p::Pseudomonomial)

Return the total number of factors of `p`.
"""
function degree( pm:: Pseudomonomial)::Int
return length(pm.x)+ length(pm.y)
end


"""
    iszero(p::Pseudomonomial)

Return whether `p` vanishes on every Boolean input. This holds when the
positive and complementary factor sets intersect.
"""
function iszero(p::Pseudomonomial)::Bool
if isempty(p.x) return false end
	for v in p.x
		if v in p.y return true
		else continue
		end
	end
	return false
end




"""
    vanishes_at(p::Pseudomonomial, c::CodeWord)

Return whether `p` evaluates to zero on the Boolean input with labels in
`c` set to one and every other label set to zero.
"""
function vanishes_at(p::Pseudomonomial, c::CodeWord)::Bool
    # if any element in C is in p.y return true
	for v in c
        if (v in p.y)
			 return true
		 end
	end
    # if any element in p.x is NOT in C, return true
    for u in p.x
		if !(u in c)
			return true
		end
   end
# if we have not returned true yet, this means it does not vanish
return false
end





function show(io::IO, pm::Pseudomonomial)
	if isempty(pm.x) && isempty(pm.y)
        print(io, "1")
    else
        print(io, join(string.("x_", sort(collect(pm.x))), " "))
        if !isempty(pm.x) && !isempty(pm.y)
            print(io, " ")
        end
        print(io, join(string.("(1-x_", sort(collect(pm.y)) ,")")))
    end
end


# Here we define various operations on Pseudomonomials
"""
==(pm1,pm2)
This takes two pseudomonomials and checks if they are equal to each other.
This includes checking if they are indeed both zeroes
"""
function ==(pm1::Pseudomonomial,pm2::Pseudomonomial)::Bool
		 if iszero(pm1) && iszero(pm2) return true end
         if length(pm1.x)!=length(pm2.x) || length(pm1.y)!=length(pm2.y) return false
	     elseif  pm1.x==pm2.x  &&  pm1.y==pm2.y
			   return true
         else  return false
		 end
end

"""
==(f,g)
This takes two arrays of pseudomonomials (interpreted as canonical forms)
and checks if they are identical (discarding the particular ordering as arrays -- for some reason the obvious set operations did not work here)
"""
function ==(f::Array{Pseudomonomial,1},g::Array{Pseudomonomial,1})::Bool
	    ug=unique(g); uf=unique(f); # discard repetitions if any
	    if length(ug)!=length(uf) return false end
        answer=true
		for p in uf
			if !(p in ug) return false end
		end
		return true
end


###########################################################################
# This implementation of <= is optimized for speed (and is thus a bit ugly)
##########################################################################
####   This function is one of the key reasons of why the canonical form computation
####     is so much faster. PLease do not change this current implementation,
####     It seems that the size check first, made all the difference in speed!
function <=(p::Pseudomonomial, q::Pseudomonomial)::Bool
	    if length(p.x)>length(q.x) || length(p.y)>length(q.y)
			 return false
		else
	    return  ((issubset(p.x,q.x) && issubset(p.y,q.y)) ? true : false )
	    end
end

>=(pm1::Pseudomonomial, pm2::Pseudomonomial) =(<=( pm2, pm1))

*(pm1::Pseudomonomial, pm2::Pseudomonomial)= Pseudomonomial(union(pm1.x,pm2.x), union(pm1.y,pm2.y)) ::Pseudomonomial


"""
    pseudomonomialtype(p::Pseudomonomial)
Return the type of `p` as an `Int`, using the classification in
[The Neural Ring](https://doi.org/10.1007/s11538-013-9860-3).
Type I:   ``σ ≠ ∅, τ = ∅``
Type II:  ``σ ≠ ∅, τ ≠ ∅``
Type III: ``σ = ∅, τ ≠ ∅``
Returns `0` if `p` does not match one of the above.
"""
function pseudomonomialtype(p::Pseudomonomial)::Int
    l1=isempty(p.x); l2= isempty(p.y)
    if l1 && l2;  return 0; end
    if l1 && !l2; return 3; end
    if !l1 && l2; return 1
    else return 2
    end
end
const Pseudomonomialtype = pseudomonomialtype
const PseudomonomialType = pseudomonomialtype

# custom display for arrays of Pseudomonomials
function show(io::IO, CF::Array{Pseudomonomial,1})
    if length(CF) == 0
        get(io, :compact, false) ?
            show(io, "Empty canonical form") :
            show(io, "This canonical form is empty; i.e. the corresponding code consists of all subsets of [n]")
    else
        if get(io, :compact, false)
            show(io, "{$(join(CF, ",  "))}")
        else
            println(io, "This is a canonical form of $(length(CF)) Pseudomonomials:")
            println(io, "{Type I:   $(join(filter(p -> PseudomonomialType(p) == 1, CF), ",  "))")
            println(io, " Type II:  $(join(filter(p -> PseudomonomialType(p) == 2, CF), ",  "))")
            println(io, " Type III: $(join(filter(p -> PseudomonomialType(p) == 3, CF), ",  ")) }")
        end
    end
end

######
function canonical_form(single_codeword::Set, available_vertices::Set)::Array{Pseudomonomial,1}
 return [ ((i in single_codeword) ? Pseudomonomial(Int[], [Int(i)]) : Pseudomonomial([Int(i)],Int[]) )  for i in available_vertices]
end
######

empty_canonical_form=Array{Pseudomonomial,1}();
####
function x_j_minus_c_j_minus_1_divides_f(v::TheIntegerType,c::CodeWord,f::Pseudomonomial)::Bool
return  (v in c) ? (v in f.x) : (v in f.y)
end
####


"""
    canonical_form(C::CombinatorialCode)

Return the minimal pseudomonomial generators of the neural ideal of `C`.
An empty result represents the zero ideal of the full code.
"""
function canonical_form(C::CombinatorialCode)::Array{Pseudomonomial,1}
	if  C.Nwords==0  return [Pseudomonomial(Int[], Int[])]  end # i.e. the neural ideal  is all the functions
	n=length(C.vertices);
	# note that the expression below works correctly only on a 64-bit processor
    if n<62 && length(C.words)==2^n # i.e. we have encountered the maximal possible code of 2^n codewords
       return empty_canonical_form             # i.e. the neural ideal is {0}
    end
	verts=sort(collect(vertices(C))); N_vertices=length(verts);
transient_CF=canonical_form( C.words[1], C.vertices)
word_number=2;
while word_number<=C.Nwords
	theword=CodeWord(C.words[word_number])
	#
	index_of_M=Int[]; index_of_L=Int[]
	 N =Array{Pseudomonomial,1}()
     for i=1:length(transient_CF)
		if vanishes_at(transient_CF[i],theword)
			 push!(index_of_L,i)
		else push!(index_of_M,i)
		end
	 end # for i=1:length(transient_CF)
    length_of_M=length(index_of_M); length_of_L=length(index_of_L);
	#
	for v in verts
		v_in_the_word=(v in theword)
     for k=1:length_of_M
		 f=transient_CF[index_of_M[k]];
          if   (v_in_the_word ? (v in f.x) : (v in f.y)) # x_j_minus_c_j_minus_1_divides_f(v,theword,f)
			  nothing
		  else # compute g=f*(x_v-c_v)
			      g=deepcopy(f)
                  v_in_the_word ? push!(g.y,v) : push!(g.x,v);
                  # here we find out if g happens to be a a multiple of an element in L
				    g_is_a_multiple_of_an_element_in_L=false
					for i=1:length_of_L;
						if  transient_CF[index_of_L[i]]<=g
								g_is_a_multiple_of_an_element_in_L=true
								break
						end
					end # for i=1:length_of_L;
                	if !g_is_a_multiple_of_an_element_in_L
					   push!(N,g)
					end
	       end  # if   (v_in_the_word ? (v in f.x) : (v in f.y))
	    end  #  for v in verts
     end  #   for j=1:length_of_M
 append!(N,transient_CF[index_of_L]);
 transient_CF=N;
 word_number+=1
 end # while word_number<=C.Nwords
return  sort!(transient_CF, by=degree)
end  #function canonical_form(C::CombinatorialCode)::Array{Pseudomonomial,1}
#######################################################################
 
