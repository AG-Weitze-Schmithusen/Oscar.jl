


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
Permutation group of degree 5
```
"""
function deck_group(o::Origami)
  function candidate_for_deck(origami, j)
    h = horizontal_perm(origami)
    v = vertical_perm(origami)
    sym = ambient_symmetric_group(origami)
    sheets_to_visit = collect(2:degree(origami))
    sigma = fill(-1, degree(origami))
    sigma[1] = j
    while length(sheets_to_visit) > 0
      found_predecessor = false
      for i in sheets_to_visit
        for tau in (h, v)
          pos_iterator = searchsorted(sheets_to_visit, i^(tau^-1))
          if first(pos_iterator) > last(pos_iterator)
            found_predecessor = true
            sigma[i] = sigma[i^(tau^-1)]^tau
            deleteat!(sheets_to_visit, findfirst(item -> item == i,
              sheets_to_visit))
            break
          end
        end
        found_predecessor && break
      end
    end
    return perm(sym, sigma)
  end

  deck = PermGroupElem[]
  for i in 1:degree(o)
    candidate = candidate_for_deck(o, i)
    if GapObj(candidate) != GAP.Globals.fail && in_deck_group(o, candidate)
      push!(deck, candidate)
    end
  end
  return permutation_group(degree(o), deck)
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
  # the deck group acts freely on each fibre, so its order is at most the degree
  return order(deck_group(o)) == degree(o)
end

# TODO implement AsNormalStoredOrigami
