# Projective modular subgroups

## Construction of projective modular subgroups

```@docs
projective_modular_subgroup_via_right_action
projective_modular_subgroup_via_left_action
s_right_perm(G::ProjectiveModularGroup)
t_right_perm(G::ProjectiveModularGroup)
r_right_perm(G::ProjectiveModularGroup)
j_right_perm(G::ProjectiveModularGroup)
```

## Generators and membership

```@docs
word_gens(G::ProjectiveModularGroup)
projective_s_t_presentation
is_word_element_of(w::FPGroupElem, G::ProjectiveModularGroup)
is_word_element_of(w::AbstractString, G::ProjectiveModularGroup)
right_coset_representatives(G::ProjectiveModularGroup)
left_coset_representatives(G::ProjectiveModularGroup)
coset_right_action_of(A::ZZMatrix, G::ProjectiveModularGroup)
coset_left_action_of(A::ZZMatrix, G::ProjectiveModularGroup)
defines_projective_coset_action
```

## Conjugation and normal core

```@docs
conjugate_group(G::ProjectiveModularGroup, A::ZZMatrix)
normal_core(G::ProjectiveModularGroup)
```

## Cusps

```@docs
cusps(G::ProjectiveModularGroup)
cusp_width(c::Union{QQFieldElem, PosInf, IntegerUnion, Rational}, G::ProjectiveModularGroup)
are_equivalent_cusps(c1::Union{QQFieldElem, PosInf, IntegerUnion, Rational}, c2::Union{QQFieldElem, PosInf, IntegerUnion, Rational}, G::ProjectiveModularGroup)
coset_representative_of_cusp(c::Union{QQFieldElem, PosInf, IntegerUnion, Rational}, G::ProjectiveModularGroup)
```
