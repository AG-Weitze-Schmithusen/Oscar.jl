


@doc raw"""
    in_deck_group(o::Origami, sigma::PermGroupElem)

Return whether the permutation `sigma` defines a deck transformation of the origami `o`.

# Examples
```jldoctest
julia> o = origami(cperm([1, 2, 3, 4, 5]), cperm())
Origami ((1,2,3,4,5),(), 5)

julia> in_deck_group(o, cperm(ambient_symmetric_group(o), [1, 2, 3, 4, 5]))
true

julia> in_deck_group(o, cperm(ambient_symmetric_group(o), [1, 2]))
false
```
"""
function in_deck_group(o::Origami, sigma::PermGroupElem)
  h = horizontal_perm(o)
  v = vertical_perm(o)
  return h == h^sigma && v == v^sigma
end

@doc raw"""
    deck_group(o::Origami)

Return the group of deck transformations of the origami `o` as a covering of the once-punctured torus.
The deck transformations are given as permutations of the squares of the origami.

# Examples
```jldoctest
julia> o = origami(cperm([1, 2, 3, 4, 5]), cperm())
Origami ((1,2,3,4,5),(), 5)

julia> deck_group(o)
Permutation group of degree 5 and order 5
```
"""
function deck_group(o::Origami)
  M = sub(ambient_symmetric_group(o), [horizontal_perm(o), vertical_perm(o)])[1]
  return centralizer(ambient_symmetric_group(o), M)[1]
end

@doc raw"""
    is_normal(o::Origami)

Return whether `o` is normal, that is, whether its deck group acts transitively on the fibres of the covering of the
once-punctured torus. Equivalently, the order of the deck group equals the degree of `o`.

# Examples
```jldoctest
julia> is_normal(origami(cperm([1,2,3,4,5]), cperm()))
true
```
"""
function is_normal(o::Origami)
  return is_regular(sub(ambient_symmetric_group(o), [horizontal_perm(o), vertical_perm(o)])[1])
end

# TODO implement AsNormalStoredOrigami
