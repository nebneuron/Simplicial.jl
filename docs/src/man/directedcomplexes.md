# [Directed Complexes](@id man-directed-complexes)

Let ``V`` be a finite set. A sequence of size ``k`` in ``V`` (also known as ``DirectedCodeword``) is a tuple ``(v_1,v_2, \dots, v_k) `` of ``k`` elements in ``V``, without repetitions. In other words, a directed codeword (a sequence) is a set together with a total order. 
A sequence ``s`` is a subsequence of ``t`` if deleting zero or more vertices from ``t`` leaves ``s`` in the same order. Use [`issubsequence(s, t)`](@ref issubsequence) to check this in Julia.


Similarly, to a simplicial complex, a  ``DirectedComplex`` is  defined as follows. 

**Definition:** A *directed complex* ``D`` on a finite vertex set ``V``, is a collection  of sequence  in ``V``, closed under taking subsequences, i.e.   if ``s = (v_1,\dots,v_k) \in D``, then every subsequence of ``s`` is also in ``D``.

Package simplicial provides the following types:  

* ``DirectedCodeword``
* ``DirectedComplex``
* ``FiltrationOfDirectedComplexes``

[`BettiNumbers`](@ref) and [`PersistenceIntervals`](@ref) preserve the given
orders of vertices and accept the [coefficient field keyword](@ref homology-fields).
