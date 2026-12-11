"""
    FiltrationOfSimplicialComplexes(faces, births[, vertices])
    FiltrationOfSimplicialComplexes(K::AbstractSimplicialComplex)

Store the generating faces as sets and their corresponding integer birth
steps. Each face enters at the earliest birth of any generator containing
it. The two-argument constructor sorts the generators by birth and omits
redundant generators. Supply `vertices` explicitly to store preprocessed
generators with the given ambient vertex set.

Constructing from a single complex places its faces at step one.
[`PersistenceIntervals`](@ref) expects positive birth steps for simplicial
filtrations.
"""
mutable struct FiltrationOfSimplicialComplexes{T<:Integer}
    faces::Vector{Set{T}}
    dimensions::Vector{Int}
    depth::Int
    birth::Vector{Int}
    vertices::Set{T}

    function FiltrationOfSimplicialComplexes(faces::Vector{Set{T}}, births::Vector{Int},
                                             vertices::Set{T}) where {T<:Integer}
        length(births) == length(faces) || throw(ArgumentError("faces and births must have equal length"))
        new{T}(faces, [length(face)-1 for face in faces], maximum(births; init=0), births, vertices)
    end
end

function FiltrationOfSimplicialComplexes(generators::Vector{Set{T}}, births::Vector{Int}) where {T<:Integer}
    length(births) == length(generators) || throw(ArgumentError("faces and births must have equal length"))
    labels = [sort!(collect(face)) for face in generators]
    order = sortperm(eachindex(generators); by=i -> (births[i], -length(labels[i]), labels[i]))
    faces = Set{T}[]
    times = Int[]
    if !isempty(order)
        push!(faces, generators[first(order)])
        push!(times, births[first(order)])
        for i in Iterators.drop(order, 1)
            FaceBirthpush!(faces, times, generators[i], births[i])
        end
    end
    return FiltrationOfSimplicialComplexes(faces, times, Set{T}(Iterators.flatten(faces)))
end

function FiltrationOfSimplicialComplexes(K::AbstractSimplicialComplex{T}) where T
    faces = Set{T}[face for face in facets(K)]
    F = FiltrationOfSimplicialComplexes(faces, ones(Int, length(faces)), Set{T}(vertices(K)))
    F.depth = 1
    return F
end






##############################################################################################
## This function is an enhanced version of FaceBirthpush!
## Its input are (1) a Fil of SC, (2) a face to be added, and (3) the birth that the face is being added at.
## Its output is the resulting Fil of SC.
"""
    push!(F::FiltrationOfSimplicialComplexes{T}, face::Set{T}, birth::Int)

Add a generating face at a step at least as large as the last stored birth,
and return the filtration. An empty face or a face already contained in a
stored generator has no effect.
"""
function push!(F::FiltrationOfSimplicialComplexes{T}, FaceAdded::Set{T}, birth::Int) where T
    n = length(F.faces)
    FaceBirthpush!(F.faces, F.birth, FaceAdded, birth)
    if length(F.faces) > n
        push!(F.dimensions, length(FaceAdded) - 1)
        union!(F.vertices, FaceAdded)
        F.depth = birth
    end
    return F
end



############################################################################################

"""
    Sample(F, step)
    Sample(F, steps)

Return the complex at one step, or a new filtration sampled at the given steps.
Multiple steps are sorted and renumbered starting at one.
"""
function Sample(F::FiltrationOfSimplicialComplexes{T}, step::Int) where T
    return SimplicialComplex{T}(F.faces[F.birth .<= step], copy(F.vertices))
end

function Sample(F::FiltrationOfSimplicialComplexes{T}, steps::AbstractVector{Int}) where T
    ordered_steps = sort(steps)
    faces = Set{T}[]
    births = Int[]
    for (face, time) in zip(F.faces, F.birth)
        step = searchsortedfirst(ordered_steps, time)
        if step <= length(ordered_steps)
            push!(faces, face)
            push!(births, step)
        end
    end
    sampled = FiltrationOfSimplicialComplexes(faces, births)
    sampled.depth = length(ordered_steps)
    return sampled
end

## The function FaceBirthpush!is  used for defining type FiltrationOfSimplicialComplexes
## This function is the core of the type FiltrationOfSimplicialComplexes
## Its inputs are
## (1) a list of faces, ## ListOfFaces
## (2) the corresponding births of the faces (assumed ordered), ## births
## (3) a face that is going to be added, ## AddedFace ## and
## (4) the stage of the added face (only allowed to be greater than or equal to the last birth) ## AssignedBirth
## The function examines whether the added face is contained in any of the face in the list:
## if true, return the matrix [ListOfFaces births];
## if false, return the matrix [ListOfFaces births; AddedFace AssignedBirth].

"""
    FaceBirthpush!(ListOfFaces::Array{CodeWord,1},births::Array{Int,1},AddedFace::CodeWord,AssignedBirth::Int)
"""
function FaceBirthpush!(ListOfFaces::Vector{Set{T}}, births::Vector{Int}, AddedFace::Set{T}, AssignedBirth::Int) where T
    if length(ListOfFaces)!=length(births) # ListOfFaces should have the same length as births.
        error("List of faces and births do not have the same length.")
    elseif !isempty(births) && AssignedBirth < last(births) # Assigned birth should be greater than or equal to the last birth.
        error("Assigned birth should be greater than or equal to last birth.")
    elseif isempty(AddedFace) # If nothing added, return the orignal input.
        return (ListOfFaces, births)
    else # dealing with the normal case
        j=1 # j as an iteration indicator, representing the jth CodeWord in ListOfFaces
        for i=1:length(ListOfFaces) # check whether the added face is contained in either of the CodeWord in ListOfFaces
            if issubset(AddedFace,ListOfFaces[i])
                break
            else
                j=j+1
                continue
            end
        end
        ## j equaling length(ListOfFaces)+1 means AddedFace passes all "containment" test and should really be added
        if j==length(ListOfFaces)+1
            push!(ListOfFaces, AddedFace)
            push!(births, AssignedBirth)
        end
        return (ListOfFaces, births)
    end
end

"""
    DowkerComplex(A, maxdensity=1)

Return `(filtration, graph_density)` for a rectangular matrix. At each
distinct threshold, each column generates a face consisting of the row
indices with entries at or below that threshold. Graph density is the
fraction of matrix entries at or below the threshold.

Omit steps that leave the complex unchanged and stop when the density
would exceed `maxdensity`. Use [`DowkerPersistentintervals`](@ref) to
compute persistence directly from the matrix.
"""
function DowkerComplex(A,maxdensity=1)
    Nrows, Ncolumns =size(A)
    MaximalPossibleNumberOfEntries=Nrows* Ncolumns
    VectorA=A[:];
    Sorted=sort(unique(VectorA)); N_UniqueElements=length(Sorted);
    OrderOfElement=zeros(Int,MaximalPossibleNumberOfEntries);
    for i=1:N_UniqueElements
        the_index=findall(VectorA.==Sorted[i]);
         for the_i in the_index
          OrderOfElement[the_i]=i;
         end
    end
    OrderOfElement=reshape(OrderOfElement,Nrows, Ncolumns);
    # The array OrderOfElement contains the order of each element of A
    # Now we construct the list of facets and births
    birth=Int[]; # these are birth times of faces
    ListOfFaces=Array{CodeWord,1}([]);
    GraphDensity=Float64[];
    cardinality=Int[]; # here we keep track of the size of the face

        CurrentTime=1;
        totallength=0;
for i=1:length(Sorted) ## this is the main loop on the unique values of the matrix
    # this was previously wrong!: CurrentGraphDensity=sum(Sorted.<=Sorted[i])/MaximalPossibleNumberOfEntries; # compute the current graph density
     CurrentGraphDensity=sum((OrderOfElement.<=i)[:])/MaximalPossibleNumberOfEntries;
    if CurrentGraphDensity>maxdensity # quit the main loop once we find out that we exeed the maximal graph density
       break
     end
        NewFaces=Array{CodeWord,1}(); # These are the facets that we potentially need to add at the next step of the Dowker complex
          for j=1:Ncolumns;
            push!(NewFaces,CodeWord(findall(OrderOfElement[:,j].<=i))); # This is the codeword from the j-th column
          end
        DeleteRedundantFacets!(NewFaces); # Here we deleteted redundant faces
        # Now we are going through the list NewFaces and check if it was not already contained in the previously added facets
        L=length(NewFaces);
        NewFaceIsNotRedundant=trues(L);
        for l=1:L
              CurrentFacet=NewFaces[l];
              CurrentLength=length(CurrentFacet);
              for c=1:length(ListOfFaces)
                if CurrentLength<=cardinality[c] # Check if the current face size is smaller or equal than the one in ListOfFaces[c]
                if issubset(CurrentFacet,ListOfFaces[c])
                  NewFaceIsNotRedundant[l]=false
                  break
                end
              end
              end
        end

        # Now we determine if there were any nonredundant faces. If all faces were redundant, we skip a time step
        if any(NewFaceIsNotRedundant)
           push!(GraphDensity,CurrentGraphDensity)
           for f in NewFaces[NewFaceIsNotRedundant]
             push!(ListOfFaces,f);
             push!(cardinality,length(f));
             push!(birth,CurrentTime);
             totallength=totallength+1;
           end
           CurrentTime=CurrentTime+1;
        end

     # here we also check if the last face that was put in was the full simplex. If this is the case we need to stop, since no new facets are possible
     if cardinality[totallength]==Nrows
        break
     end
end # for i=1:length(Sorted)
# The variable GraphDensity assignes graph density
    return  FiltrationOfSimplicialComplexes(ListOfFaces,birth,CodeWord(1:Nrows)), GraphDensity
end


"""
    Skeleton(F, maxdim)

Return the filtered `maxdim`-skeleton, preserving each retained face's first birth.
A zero-dimensional skeleton retains only vertices and their subfaces.
The accepted range is `0:MaximalHomologicalDimension`.
"""
function Skeleton(F::FiltrationOfSimplicialComplexes{T}, maxdim::Int) where T
    0 <= maxdim <= MaximalHomologicalDimension ||
        throw(ArgumentError("maxdim must be between 0 and $MaximalHomologicalDimension"))
    order = sortperm(F.birth)
    faces = Set{T}[]
    births = Int[]
    for i in order
        face, time = F.faces[i], F.birth[i]
        if length(face) <= maxdim + 1
            push!(faces, face)
            push!(births, time)
        else
            for subface in combinations(collect(face), maxdim + 1)
                push!(faces, Set{T}(subface))
                push!(births, time)
            end
        end
    end
    skeleton = FiltrationOfSimplicialComplexes(faces, births)
    union!(skeleton.vertices, F.vertices)
    skeleton.depth = F.depth
    return skeleton
end

"""
    birth(face, F)

Return the earliest step containing `face`, or `-1` if it never occurs.
"""
function birth(face, F::FiltrationOfSimplicialComplexes)
    first_birth = nothing
    for (generator, time) in zip(F.faces, F.birth)
        if issubset(face, generator)
            first_birth = isnothing(first_birth) ? time : min(first_birth, time)
        end
    end
    return something(first_birth, -1)
end

"""Return the maximum generator dimension, or `-2` for an empty filtration."""
dim(F::FiltrationOfSimplicialComplexes) = maximum(F.dimensions; init=-2)








"""
    show(FS::FiltrationOfSimplicialComplexes)
"""
function show(io::IO, FS::FiltrationOfSimplicialComplexes)
    width=30;
    number_of_vertices=length(FS.vertices); depth=FS.depth;
    print(io, "A filtration of $depth simplicial complexes on $number_of_vertices vertices: $(sort!(collect(FS.vertices)))\n");
    println(io, "_"^width)
    print(io,  "birth time"); print(io, " | ") ; print(io, "face \n");
    println(io,"_"^width)
    for i=1:length(FS.faces);
        print(io, " $(FS.birth[i])        "); if FS.birth[i]<=9;  print(io, " "); end
        print(io, "|  "); println(io, sort!(collect(FS.faces[i])))
    end
    println(io, "_"^width)
end
