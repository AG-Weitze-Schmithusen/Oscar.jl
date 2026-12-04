@doc raw"""
    systolic_ratio(o::Origami)

Return the systolic ratio of `o`, that is, the square of the length of a shortest closed geodesic divided by the
area, where every square has area ``1``. The result is a floating point number.

# Examples
```jldoctest
julia> o = origami(cperm([1,8,4,6,2,3,5]), cperm([2,5,7,6,8]))
Origami ((1,8,4,6,2,3,5),(2,5,7,6,8), 8)

julia> systolic_ratio(o)
0.125
```
"""
function systolic_ratio(ori::Origami)
  return Float64(GAP.Globals.SystolicRatio(GapObj(ori)).systolic_ratio)
end

function systolic_ratio_bigger_one_over_pi_in_h11(max_degree::Int)
  oris = Origami[]
  for d in 1:max_degree
    oris_deg = origamis([1, 1], d)
    append!(oris, oris_deg)
  end
  systolic_ratios = map(systolic_ratio, oris)
  threshold = 1 / pi
  amount_bigger = count(x -> x > threshold, systolic_ratios)
  total = length(oris)
  percentage = (amount_bigger / total) * 100
  rounded_percentage = round(percentage; digits=2)
  return (total, amount_bigger, "$rounded_percentage%")
end
