@doc raw"""
    random_origami([rng::AbstractRNG,] d::Integer)

Return a random origami of degree `d`.

The origami is built square by square: starting with one square, each of the squares ``2, \dots, d`` is glued to a
random free edge of the squares built so far. Afterwards, the remaining free right edges are glued to the remaining
free left edges, and the remaining free top edges to the remaining free bottom edges, by random bijections. The
result is always connected. It is meant for testing; the distribution is not uniform on the equivalence classes of
origamis.

# Examples
```jldoctest
julia> degree(random_origami(5))
5
```
"""
random_origami(d::Integer) = random_origami(Random.default_rng(), d)

function random_origami(rng::AbstractRNG, d::Integer)
  @req d >= 1 "degree must be positive"
  # the neighbours of each square, 0 if the edge is still free
  right = zeros(Int, d)
  top = zeros(Int, d)
  left = zeros(Int, d)
  bottom = zeros(Int, d)
  neighbours = (right, top, left, bottom)
  opposite = (left, bottom, right, top)

  # glue the squares 2, ..., d one by one to a random free edge
  for new in 2:d
    free = [(i, dir) for i in 1:(new - 1) for dir in 1:4 if iszero(neighbours[dir][i])]
    i, dir = rand(rng, free)
    neighbours[dir][i] = new
    opposite[dir][new] = i
  end

  _glue_randomly!(rng, right, left)
  _glue_randomly!(rng, top, bottom)

  G = symmetric_group(d)
  return origami(perm(G, right), perm(G, top))
end

# Complete the partial permutation `succ` with inverse `pred`: each square without a successor gets a random square
# without a predecessor as successor. Since the gluings form a tree, there are no cycles yet and every such choice
# yields a permutation.
function _glue_randomly!(rng::AbstractRNG, succ::Vector{Int}, pred::Vector{Int})
  ends = findall(iszero, succ)
  starts = shuffle(rng, findall(iszero, pred))
  for (i, j) in zip(ends, starts)
    succ[i] = j
    pred[j] = i
  end
end

function staircase_origami(length::Integer, height::Integer, steps::Integer)
  sum_l_h = length + height
  G = symmetric_group(steps * sum_l_h)
  h = one(G)
  v = one(G)

  for step in 1:(steps - 1)
    h_start = (step - 1) * (sum_l_h) + 1
    h_end = (step - 1) * (sum_l_h) + length
    h = h * cperm(G, h_start:h_end)

    v_start = step * length + (step - 1) * height
    v_end = step * (sum_l_h) + 1
    v = v * cperm(G, v_start:v_end)
  end

  h_start = (steps - 1) * (sum_l_h) + 1
  h_end = (steps - 1) * (sum_l_h) + length
  h = h * cperm(G, h_start:h_end)

  v_start = steps * length + (steps - 1) * height
  v_end = steps * sum_l_h
  v = v * cperm(G, v_start:v_end)

  return normal_form(origami(h, v))
end

function x_origami(half_degree::Integer)
  G = symmetric_group(2*half_degree)
  sigma_h = cperm(G, 1:(2 * half_degree))
  sigma_v = one(G)

  for tile in 1:half_degree
    sigma_v = sigma_v * cperm(G, [2 * tile - 1, 2 * tile])
  end

  return normal_form(origami(sigma_h, sigma_v))
end

function elevator_origami(length::Integer, height::Integer, steps::Integer)
  # all cycles must live in the same symmetric group, otherwise multiplying
  # them fails with "the groups have different degrees"
  G = symmetric_group(steps * (length + height))

  sigma_h = one(G)
  for step in 1:steps
    h_start = (step - 1) * (length + height) + 1
    sigma_h = sigma_h * cperm(G, h_start:(h_start + length - 1))
  end

  sigma_v = one(G)
  for step in 1:(steps - 1)
    v_start = step * length + (step - 1) * height
    sigma_v = sigma_v * cperm(G, v_start:(step * (length + height) + 1))
  end
  if length > 1
    last_connection = collect(
      (steps * length + (steps - 1) * height):(steps * (length + height))
    )
    push!(last_connection, 1)
    sigma_v = sigma_v * cperm(G, last_connection)
  end

  return normal_form(origami(sigma_h, sigma_v))
end
