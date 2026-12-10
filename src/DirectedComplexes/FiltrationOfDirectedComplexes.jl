mutable struct FiltrationOfDirectedComplexes
    faces::Array{DirectedCodeword,1}     # these are all possible faces that appear in the filtration (may include just the `emptyset` if the first complex is the irrelevant complex)
    dimensions::Array{Int,1}     # the dimensions of the faces -- these are the dimensions of the faces (IN THE SAME ORDER)
    depth::Int                   # this is the depth of filtration, i.e. the total number of simplicial complexes it contains
    birth::Array{Int,1}          # The birth times of each simplex in the field `faces`. These values are supposed to be positive integers and lie in the interval [1, `depth`]
    vertices::CodeWord 	# the set of all vertices that show up in the directed complex


"""
 FiltrationOfDirectedComplexes(faces::Array{DirectedCodeword,1},birth::Array{Int,1},vertices::CodeWord)
 This function makes the filtration of directed complexes,
 assuming that the variables that were passed are 'sane'
 i.e. the redundancy of facets was already eliminated
"""
   function FiltrationOfDirectedComplexes(faces::Array{DirectedCodeword,1},birth::Array{Int,1},vertices::CodeWord)
    if length(birth) != length(faces) ; error("the lengths of birth and faces arrays should be equal")
    end
    new(faces,map(x->length(x)-1,faces),maximum(birth; init=0),birth,vertices)
  end # of the dumb costructor function of FiltrationOfSimplicialComplexes

"""
   FiltrationOfDirectedComplexes(ListOfFaces::Array{DirectedCodeword,1}, births::Array{Int,1})
   this constructor function takes the list of faces together with their birth times,
   cleans it up (there may be redundant words), and then constructs the appropriate object
"""
function FiltrationOfDirectedComplexes(generators::Vector{DirectedCodeword}, births::Vector{Int})
    length(births) == length(generators) || throw(ArgumentError("faces and births must have equal length"))
    isempty(generators) && return new(DirectedCodeword[], Int[], 0, Int[], CodeWord())
    order = sortperm(eachindex(generators); by=i -> (births[i], -length(generators[i]), generators[i]))
    faces = DirectedCodeword[generators[first(order)]]
    times = Int[births[first(order)]]
    for i in Iterators.drop(order, 1)
        FaceBirthpush!(faces, times, generators[i], births[i])
    end
    return new(faces, [length(face)-1 for face in faces], last(times), times,
               CodeWord(Iterators.flatten(faces)))
end
end

function FiltrationOfDirectedComplexes(K::DirectedComplex)::FiltrationOfDirectedComplexes
""" This utility function converts a single directed complex into the `trivial filtration' of just one complex
    Usage: TrivialFiltration = FiltrationOfDirectedComplexes(K);
"""
  F = FiltrationOfDirectedComplexes(Array{DirectedCodeword, 1}([]),Array{Int,1}([])); # create empty filtration
  F.faces = copy(K.facets);
  F.dimensions = copy(K.dimensions);
  F.vertices = copy(K.vertices);
  F.depth = 1;
  F.birth = ones(Int, length(K.facets))
  return F;
end


"""
function  push!(F, AddedFace, AssignedBirth)
  This function is an enhanced version of FaceBirthpush!
  Its input are:
  F::FiltrationOfDirectedComplexes
  AddedFace::DirectedCodeword
  AssignedBirth::Int
  Its output is a boolean that indicates if we ended up adding a new face
"""
function push!(F::FiltrationOfDirectedComplexes, AddedFace::DirectedCodeword, AssignedBirth::Int)::Bool
    we_added_something = FaceBirthpush!(F.faces, F.birth, AddedFace, AssignedBirth)
    if we_added_something
    F.depth=F.birth[end]
    push!(F.dimensions, length(AddedFace)-1)
    union!(F.vertices,AddedFace)
    end
    return we_added_something
end

"""
 FaceBirthpush!(ListOfFaces::Array{DirectedCodeword,1},births::Array{Int,1},AddedFace::CodeWord,AssignedBirth::Int)
 The function FaceBirthpush!is  used for defining type FiltrationOfSimplicialComplexes
 This function is the core of the type FiltrationOfSimplicialComplexes
 Its inputs are
 (1) a list of faces, ## ListOfFaces
 (2) the corresponding births of the faces (assumed ordered), ## births
 (3) a face that is going to be added, ## AddedFace ## and
 (4) the stage of the added face (only allowed to be greater than or equal to the last birth) ## AssignedBirth
 The function examines whether the added face is contained in any of the face in the list:
  if true, it returns true and  pushes AddedFace to the end of ListOfFaces  and also pushes AssignedBirth to the end of births
  if false,  it returns false and does not do anything to the arrays
"""
function FaceBirthpush!(ListOfFaces::Array{DirectedCodeword,1}, births::Array{Int,1}, AddedFace::DirectedCodeword, AssignedBirth::Int)::Bool
    Nfaces=length(ListOfFaces)
    if Nfaces != length(births) # ListOfFaces should have the same length as births.
        error("List of faces and births do not have the same length.")
    elseif !isempty(births) && (AssignedBirth<births[end]) # Assigned birth should be greater than or equal to the last birth.
        error("Assigned birth should be greater than or equal to last birth.")
    elseif isempty(AddedFace)  # If nothing added, return the orignal input.
         return false
    else # dealing with the normal case
        for i = 1:Nfaces # check whether the added face is contained in either of the DirectedCodeword in ListOfFaces
            if issubsequence(AddedFace, ListOfFaces[i]) return false end
        end
        ##  if we have reached this place, it means that AddedFace is not contained in any of ListOfFaces
            push!(ListOfFaces, AddedFace)
            push!(births, AssignedBirth)
            return true
    end
end



"""
function DirectedComplex(FD::FiltrationOfDirectedComplexes,f::Int)::DirectedComplex
This function takes a filtration of directed complexes and computes a singe directed complex at filtration
level f
"""
function DirectedComplex(FD::FiltrationOfDirectedComplexes,f::Int)::DirectedComplex
return DirectedComplex(FD.faces[FD.birth.<=f])
end



"""
The following utility function returns a filtration of directed complexes obtained from
a random ordering of all permutations of n letters.
Usage: FD=FiltrationOfRandomSequences(n)
"""
function FiltrationOfRandomSequences(n::Int)::FiltrationOfDirectedComplexes
allsequences=DirectedCodeword.(collect(permutations(collect(1:n))));
my_permtation=randperm(length(allsequences));
# here we use the "dumb" version of the constructor for FiltrationOfDirectedComplexes
return FiltrationOfDirectedComplexes(allsequences[my_permtation], collect(1:length(allsequences)), CodeWord(collect(1:n)) );
end
