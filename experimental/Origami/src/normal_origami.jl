@doc raw"""
    normal_stored_origami(h::PermGroupElem, v::PermGroupElem, g::GAPGroup)

Return the normal origami given by the finite group `g` and its generators `h` and `v`. The squares are the elements
of `g`, and square ``x`` is glued to square ``h x`` on the right and to square ``v x`` on top. The group `g` is the deck
group of this origami, and every normal origami arises in this way.

# Examples
```jldoctest
julia> G = alternating_group(4);

julia> o = normal_stored_origami(cperm(G, [2,4,3]), cperm(G, [1,3], [2,4]), G);
```
"""
function normal_stored_origami(h::PermGroupElem, v::PermGroupElem, g::Oscar.GAPGroup)
  return Normal_stored_origami(
    GAP.Globals.NormalStoredOrigami(GapObj(h), GapObj(v), GapObj(g)), h, v, g
  )
end
@doc raw"""
    as_permutation_representation(o::Normal_stored_origami)

Return the normal origami `o` as an origami given by its horizontal and vertical permutation. The result is a GAP
origami object.
"""
function as_permutation_representation(o::Normal_stored_origami)
  return GAP.Globals.AsPermutationRepresentation(GapObj(o))
end

@doc raw"""
    all_normal_origamis_by_degree(n::Int)

Return all normal origamis of degree `n` up to equivalence. The result is a GAP list of normal origamis.

# Examples
```jldoctest
julia> length(all_normal_origamis_by_degree(5))
6
```
"""
function all_normal_origamis_by_degree(n::Int)
  return GAP.Globals.AllNormalOrigamisByDegree(n)
end

@doc raw"""
    all_normal_origamis_from_group(g::GAPGroup)

Return all normal origamis with deck group `g` up to equivalence, see [`normal_stored_origami`](@ref). The result is a
GAP list of normal origamis.

# Examples
```jldoctest
julia> length(all_normal_origamis_from_group(alternating_group(4)))
4
```
"""
function all_normal_origamis_from_group(g::GAPGroup)
  return GAP.Globals.AllNormalOrigamisFromGroup(GapObj(g))
end
