_homogeneous(x::QQFieldElem) = (numerator(x), denominator(x))
_homogeneous(::PosInf) = (ZZ(1), ZZ(0))

function moebius_transformation(A::ZZMatrix, x::_CuspType)
  @req size(A) == (2, 2) && isone(det(A)) "Matrix needs to be in SL(2, Z)"
  p, q = _homogeneous(x)
  num = A[1, 1]*p + A[1, 2]*q
  den = A[2, 1]*p + A[2, 2]*q
  return iszero(den) ? PosInf() : num//den
end

@doc raw"""
    cusps(G::ProjectiveModularGroup)

Return representatives of the cusps of `G`, i.e. of the orbits of `G` on
``\mathbb{Q} \cup \{\infty\}``, where ``\infty`` is represented by `PosInf()`.

The cusps correspond to the cycles of [`t_right_perm(::ProjectiveModularGroup)`](@ref)
and are returned in the order of the smallest points of these cycles.
In particular, the first cusp is always ``\infty``.

# Examples
```jldoctest
julia> G = projective_modular_subgroup_via_right_action(cperm([1, 2]), cperm([2, 3]))
projective modular subgroup of index 3

julia> cusps(G)
2-element Vector{Union{PosInf, QQFieldElem}}:
  infinity
 0
```
"""
@attr Vector{_CuspType} function cusps(G::ProjectiveModularGroup)
  reps = right_coset_representatives(G)
  # The coset representatives in a cycle of t differ by powers of T, which fixes
  # infinity, up to left multiplication by G. So they all yield the same cusp.
  return _CuspType[
    moebius_transformation(_matrix_of_word(reps[first(c)]), PosInf()) for
    c in cycles(t_right_perm(G))
  ]
end
