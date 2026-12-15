@attributes mutable struct ModularGroup <: Group
  s::PermGroupElem
  t::PermGroupElem
  
  function ModularGroup(s::PermGroupElem, t::PermGroupElem; check::Bool)
    if check
      @req defines_coset_action_s_t(s, t) "s and t do not describe the action of the generators S and T on the cosets of a finite-index subgroup of SL(2,Z)"
    end
    return new(s, t)
  end
end

@attributes mutable struct ProjectiveModularGroup <: Group
  s::PermGroupElem
  t::PermGroupElem

  function ProjectiveModularGroup(s::PermGroupElem, t::PermGroupElem; check::Bool)
    if check
      @req defines_projective_coset_action(s, t) "s and t do not describe the action of the generators S and T on the cosets of a finite-index subgroup of PSL(2,Z)"
    end
    return new(s, t)
  end
end

struct ModularGroupElem <: GroupElem
  parent::ModularGroup
  mat::ZZMatrix
end

struct ProjectiveModularGroupElem <: GroupElem
  parent::ProjectiveModularGroup
  mat::ZZMatrix # normalized: mat[2, 1] > 0, or mat[2, 1] == 0 and mat[2, 2] > 0

  function ProjectiveModularGroupElem(G::ProjectiveModularGroup, A::ZZMatrix)
    c, d = A[2, 1], A[2, 2]
    if c < 0 || (iszero(c) && d < 0)
      A = -A
    end
    return new(G, A)
  end
end

Base.deepcopy_internal(x::ModularGroupElem, dict::IdDict) =
  ModularGroupElem(x.parent, Base.deepcopy_internal(x.mat, dict))

# a point of the projective line over QQ, with PosInf() for the point at infinity
const _CuspType = Union{QQFieldElem, PosInf}
