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

# cusps as accepted by the user-facing functions; `_cusp` converts them to `_CuspType`
const _CuspLike = Union{_CuspType, IntegerUnion, Rational}
_cusp(x::_CuspType) = x
_cusp(x::Union{IntegerUnion, Rational}) = QQ(x)

# a matrix in SL(2, Z) mapping infinity to x
function _matrix_to_cusp(x::_CuspType)
  p, q = _homogeneous(x)
  _, u, v = gcdx(p, q)
  return matrix(ZZ, [p -v; q u])
end

# the coset GA, where A maps infinity to x. Cusps are equivalent modulo G if and only if
# these cosets lie in the same cycle of t, whose length is the cusp width.
function _cusp_coset(x::_CuspLike, G::Union{ModularGroup, ProjectiveModularGroup})
  return _image_of_pt(s_t_decomposition(_matrix_to_cusp(_cusp(x))), G, 1)
end

# the smallest point of the cycle of k under t
function _cycle_min(t::PermGroupElem, k::Int)
  m = k
  j = k^t
  while j != k
    m = min(m, j)
    j = j^t
  end
  return m
end

@doc raw"""
    cusp_width(c::Union{QQFieldElem, PosInf, IntegerUnion, Rational}, G::ProjectiveModularGroup)

Return the width of the cusp of `G` represented by `c`, where ``\infty`` is
represented by `PosInf()`.

If ``A \in \mathrm{PSL}(2, \mathbb{Z})`` maps ``\infty`` to `c`, then the width is the
length of the cycle of [`t_right_perm(::ProjectiveModularGroup)`](@ref) containing the
coset ``GA``. In particular, the widths of the [`cusps`](@ref) of `G` sum up to the
index of `G`.

# Examples
```jldoctest
julia> G = projective_modular_subgroup_via_right_action(cperm([1, 2]), cperm([2, 3]))
projective modular subgroup of index 3

julia> cusp_width(PosInf(), G)
1

julia> cusp_width(0, G)
2

julia> cusp_width(1//2, G)
1
```
"""
function cusp_width(c::_CuspLike, G::ProjectiveModularGroup)
  return cycle_length(t_right_perm(G), _cusp_coset(c, G))
end

@doc raw"""
    are_equivalent_cusps(c1::Union{QQFieldElem, PosInf, IntegerUnion, Rational}, c2::Union{QQFieldElem, PosInf, IntegerUnion, Rational}, G::ProjectiveModularGroup)

Return whether the cusps `c1` and `c2` are equivalent modulo `G`, i.e. whether
there is ``A \in G`` with ``A c_1 = c_2``, where ``\infty`` is represented by `PosInf()`.

# Examples
```jldoctest
julia> G = projective_modular_subgroup_via_right_action(
         cperm([1, 2], [3, 7], [4, 8], [5, 9], [6, 10], [11, 12]),
         cperm([1, 3, 4], [2, 5, 6], [7, 10, 11], [8, 12, 9]),
       )
projective modular subgroup of index 12

julia> are_equivalent_cusps(PosInf(), 1, G)
false

julia> are_equivalent_cusps(-1, 1//2, G)
true
```
"""
function are_equivalent_cusps(c1::_CuspLike, c2::_CuspLike, G::ProjectiveModularGroup)
  t = t_right_perm(G)
  k1 = _cusp_coset(c1, G)
  k2 = _cusp_coset(c2, G)
  k = k1
  while true
    k == k2 && return true
    k = k^t
    k == k1 && return false
  end
end

@doc raw"""
    coset_representative_of_cusp(c::Union{QQFieldElem, PosInf, IntegerUnion, Rational}, G::ProjectiveModularGroup)

Return a right coset representative ``A`` of `G` such that ``A \infty`` and `c` are
equivalent modulo `G`, where ``\infty`` is represented by `PosInf()`.

``A`` is the entry of [`right_coset_representatives(::ProjectiveModularGroup)`](@ref)
for the smallest coset label in the cycle of
[`t_right_perm(::ProjectiveModularGroup)`](@ref) corresponding to the cusp of `c`.
So ``A \infty`` is the representative of this cusp returned by [`cusps`](@ref).

# Examples
```jldoctest
julia> G = projective_modular_subgroup_via_right_action(
         cperm([1, 2], [3, 7], [4, 8], [5, 9], [6, 10], [11, 12]),
         cperm([1, 3, 4], [2, 5, 6], [7, 10, 11], [8, 12, 9]),
       )
projective modular subgroup of index 12

julia> coset_representative_of_cusp(4, G)
T*S

julia> coset_representative_of_cusp(0, G)
S
```
"""
function coset_representative_of_cusp(c::_CuspLike, G::ProjectiveModularGroup)
  # the smallest point of the cycle, as used in `cusps`
  m = _cycle_min(t_right_perm(G), _cusp_coset(c, G))
  return right_coset_representatives(G)[m]
end

################################################################################
#
#   Cusps of subgroups of SL(2, Z)
#
################################################################################

@doc raw"""
    cusps(G::ModularGroup)

Return representatives of the cusps of `G`, i.e. of the orbits of `G` on
``\mathbb{Q} \cup \{\infty\}``, where ``\infty`` is represented by `PosInf()`.

Since ``-I`` acts trivially on the cusps, these are the cusps of the image of `G` in
``\mathrm{PSL}_2(\mathbb{Z})``, see [`cusps(::ProjectiveModularGroup)`](@ref).

# Examples
```jldoctest
julia> G = modular_subgroup_via_right_action(
         cperm([1, 2, 6, 3], [4, 11, 15, 12], [5, 13, 16, 14], [7, 17, 9, 18], [8, 19, 10, 20], [21, 24, 22, 23]),
         cperm([1, 4, 5], [2, 7, 8], [3, 9, 10], [6, 15, 16], [11, 20, 21], [12, 19, 22], [13, 23, 17], [14, 24, 18]),
       )
modular subgroup of index 24

julia> cusps(G)
4-element Vector{Union{PosInf, QQFieldElem}}:
   infinity
  0
  1
 -1
```
"""
cusps(G::ModularGroup) = cusps(projectivization(G))

@doc raw"""
    cusp_width(c::Union{QQFieldElem, PosInf, IntegerUnion, Rational}, G::ModularGroup)

Return the width of the cusp of `G` represented by `c`, where ``\infty`` is
represented by `PosInf()`.

This is the width of `c` with respect to the image of `G` in
``\mathrm{PSL}_2(\mathbb{Z})``, see [`cusp_width(::Union{QQFieldElem, PosInf, IntegerUnion, Rational}, ::ProjectiveModularGroup)`](@ref).

# Examples
```jldoctest
julia> G = modular_subgroup_via_right_action(
         cperm([1, 2, 6, 3], [4, 11, 15, 12], [5, 13, 16, 14], [7, 17, 9, 18], [8, 19, 10, 20], [21, 24, 22, 23]),
         cperm([1, 4, 5], [2, 7, 8], [3, 9, 10], [6, 15, 16], [11, 20, 21], [12, 19, 22], [13, 23, 17], [14, 24, 18]),
       )
modular subgroup of index 24

julia> cusp_width(-1, G)
3

julia> cusp_width(PosInf(), G)
3
```
"""
cusp_width(c::_CuspLike, G::ModularGroup) = cusp_width(c, projectivization(G))

@doc raw"""
    are_equivalent_cusps(c1::Union{QQFieldElem, PosInf, IntegerUnion, Rational}, c2::Union{QQFieldElem, PosInf, IntegerUnion, Rational}, G::ModularGroup)

Return whether the cusps `c1` and `c2` are equivalent modulo `G`, i.e. whether
there is ``A \in G`` with ``A c_1 = c_2``, where ``\infty`` is represented by `PosInf()`.

# Examples
```jldoctest
julia> G = modular_subgroup_via_right_action(
         cperm([1, 2, 6, 3], [4, 11, 15, 12], [5, 13, 16, 14], [7, 17, 9, 18], [8, 19, 10, 20], [21, 24, 22, 23]),
         cperm([1, 4, 5], [2, 7, 8], [3, 9, 10], [6, 15, 16], [11, 20, 21], [12, 19, 22], [13, 23, 17], [14, 24, 18]),
       )
modular subgroup of index 24

julia> are_equivalent_cusps(PosInf(), 1, G)
false

julia> are_equivalent_cusps(-1, 1//2, G)
true
```
"""
function are_equivalent_cusps(c1::_CuspLike, c2::_CuspLike, G::ModularGroup)
  return are_equivalent_cusps(c1, c2, projectivization(G))
end

@doc raw"""
    coset_representative_of_cusp(c::Union{QQFieldElem, PosInf, IntegerUnion, Rational}, G::ModularGroup)

Return a right coset representative ``A`` of `G` such that ``A \infty`` and `c` are
equivalent modulo `G`, where ``\infty`` is represented by `PosInf()`.

``A`` is the entry of [`right_coset_representatives(::ModularGroup)`](@ref) for the
smallest coset label among the cosets ``GB`` with ``B \infty`` equivalent to `c`.

# Examples
```jldoctest
julia> G = modular_subgroup_via_right_action(
         cperm([1, 2, 6, 3], [4, 11, 15, 12], [5, 13, 16, 14], [7, 17, 9, 18], [8, 19, 10, 20], [21, 24, 22, 23]),
         cperm([1, 4, 5], [2, 7, 8], [3, 9, 10], [6, 15, 16], [11, 20, 21], [12, 19, 22], [13, 23, 17], [14, 24, 18]),
       )
modular subgroup of index 24

julia> coset_representative_of_cusp(4, G)
T*S

julia> coset_representative_of_cusp(0, G)
S
```
"""
function coset_representative_of_cusp(c::_CuspLike, G::ModularGroup)
  t = t_right_perm(G)
  k = _cusp_coset(c, G)
  # The cosets GB with B(infinity) equivalent to c are those in the cycles of t through
  # GA and G(-A), where A maps infinity to c. The action of -I is that of S^2.
  m = min(_cycle_min(t, k), _cycle_min(t, k^(s_right_perm(G)^2)))
  return right_coset_representatives(G)[m]
end
