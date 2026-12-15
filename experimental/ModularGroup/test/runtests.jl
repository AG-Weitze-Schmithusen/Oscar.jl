# Construction of modular subgroups from coset actions, their generators,
# membership tests and the S/T decomposition of SL(2,Z) matrices.
@testset "Basic modular group operations" begin
  s = @perm (2, 3)
  t = @perm (1, 2)
  G = modular_subgroup_via_right_action(s, t)
  GL = modular_subgroup_via_left_action(s, t)
  S = Oscar._perm_group(G)

  @test (@inferred index(G)) == 3
  @test (@inferred index(GL)) == 3

  @test (@inferred s_right_perm(GL)) == S(s^-1)
  @test (@inferred t_right_perm(GL)) == S(t^-1)

  s = cperm([1,2], [3,4], [5,6], [7,8], [9,10])
  t = cperm([1,4], [2,5,9,10,8], [3,7,6])
  G = modular_subgroup_via_right_action(s, t)
  @test (@inferred r_right_perm(G)) == cperm([1,7,9,10,6], [2,3], [4,5,8])
  @test (@inferred j_right_perm(G)) == cperm([1,8,3], [2,4,6], [5,7,10])

  # all words live in the same cached presentation
  SL2Z = @inferred s_t_presentation()
  @test s_t_presentation() === SL2Z
  @test parent(s_t_decomposition(matrix(ZZ, [2 1; 1 1]))) === SL2Z

  # the projection onto the cached PSL2Z presentation keeps words letter by letter;
  # words are compared by syllables since == would need the word problem
  pr = @inferred sl2z_to_psl2z()
  @test sl2z_to_psl2z() === pr
  @test domain(pr) === SL2Z
  @test codomain(pr) === Oscar._PSL2Z_fp()
  w = s_t_decomposition(matrix(ZZ, [5 2; 2 1]))
  @test parent(pr(w)) === Oscar._PSL2Z_fp()
  @test syllables(pr(w)) == syllables(w)

  # words in the PSL2Z presentation are accepted exactly when -I acts trivially
  S, T = gens(Oscar._SL2Z_fp())
  Sp, Tp = gens(Oscar._PSL2Z_fp())
  H = modular_subgroup_via_right_action(cperm([2,3]), cperm([1,2]))   # contains -I
  Hp = projective_modular_subgroup_via_right_action(cperm([2,3]), cperm([1,2]))
  @test is_word_element_of(Tp^2, Hp)
  @test !is_word_element_of(Tp, Hp)
  @test is_word_element_of(Sp, Hp)
  @test is_word_element_of(pr(w), Hp) == is_word_element_of(w, H)
  @test is_word_element_of(T^2, H)
  @test !is_word_element_of(T, H)
  @test is_word_element_of(S, H)
  G12 = modular_subgroup_via_right_action(cperm([1,2,5,3], [4,8,10,9], [6,11,7,12]),
                                          cperm([1,4], [2,6], [3,7], [5,10], [8,12,9,11]))   # -I not in it
  @test_throws ArgumentError is_word_element_of(Tp^2, G12)
  @test_throws ArgumentError is_word_element_of(gen(free_group(2), 1), H)

  S, T = gens(SL2Z)
  actual_gens = @inferred word_gens(G)
  expected_gens = [
    S^-2,
    T^-2,
    S*T*S*T^-1*S^-1*T*S^-1,
    S*T^2*S*T^2*S^-1,
    S*T^5*S^-1
  ]
  @test all(is_word_element_of(w, G) for w in expected_gens)
  @test all(is_word_element_of(w, G) for w in actual_gens)

  actual_mat_gens = @inferred gens(G)
  expected_mat_gens = [[-1 0; 0 -1],
    [1 -2; 0 1],
    [2 -1; -3 2],
    [1 0; -5 1]
  ]
  @test all(m in G for m in actual_mat_gens)
  @test all(ZZMatrix(m) in G for m in expected_mat_gens)
  @test all(gen(G, i) in G for i in 1:length(actual_mat_gens))

  M = matrix(ZZ, [1 0; -4 1])
  @test (@inferred s_t_decomposition(M)) == S * T^4 * S^-1
  w = expected_gens[3]
  @test (@inferred Oscar._image_of_pt(w, G, 1)) == 1
  @test is_word_element_of(w, G)
end

@testset "Modular group equality, hashing and membership" begin
  s = cperm([1,2], [3,4], [5,6], [7,8], [9,10])
  t = cperm([1,4], [2,5,9,10,8], [3,7,6])
  G = modular_subgroup_via_right_action(s, t)

  # relabelling the cosets (fixing coset 1) yields the same subgroup
  c = cperm([2,3], [5,8,10])
  G2 = modular_subgroup_via_right_action(s^c, t^c)
  @test G == G2
  @test issubset(G, G2)
  @test hash(G) == hash(G2)
  @test length(Set([G, G2])) == 1

  # elements with equal matrices are equal and hash equally
  A = matrix(ZZ, [1 -2; 0 1])
  x = Oscar.ModularGroupElem(G, A)
  y = Oscar.ModularGroupElem(G, deepcopy(A))
  @test x == y
  @test hash(x) == hash(y)
  @test length(Set([x, y])) == 1
  @test x in G
  @test one(G) in G

  # elements can be created by calling the group, with a membership check by default
  @test (@inferred G(A)) == x
  @test parent(G(A)) === G
  @test G([1 -2; 0 1]) == x
  @test G([1, -2, 0, 1]) == x
  @test_throws ArgumentError G([1 1; 0 1])
  @test_throws ArgumentError G(identity_matrix(ZZ, 3))
  @test matrix(G([1 1; 0 1]; check = false)) == matrix(ZZ, [1 1; 0 1])
  H3 = modular_subgroup_via_right_action(cperm([2,3]), cperm([1,2]))
  @test parent(H3(G([1 0; 0 1]))) === H3
  @test_throws ArgumentError H3(G([1 1; 0 1]; check = false))

  # permutations from different symmetric groups are coerced
  H = modular_subgroup_via_right_action(cperm([2,3]), cperm([1,2]))
  @test index(H) == 3
  @test H != G
  S3 = symmetric_group(3)
  @test H == modular_subgroup_via_right_action(S3(cperm([2,3])), S3(cperm([1,2])))

  # the whole group SL(2,Z)
  W = modular_subgroup_via_right_action(cperm(), cperm())
  @test index(W) == 1
  @test matrix(ZZ, [1 0; 1 1]) in W
  @test isone(coset_right_action_of(A, W))

  # only 2x2 matrices of determinant 1 can be elements
  @test !(identity_matrix(ZZ, 3) in G)
  @test !(matrix(ZZ, [1 0; 0 -1]) in G)
  @test_throws ArgumentError s_t_decomposition(identity_matrix(ZZ, 3))
  @test_throws ArgumentError s_t_decomposition(matrix(ZZ, [1 0; 0 -1]))

  # membership must not be linear in the size of the matrix entries;
  # T^N lies in G iff N is a multiple of the length of the t-cycle of 1
  N = ZZ(2)^100
  @test matrix(ZZ, [1 N; 0 1]) in G
  @test !(matrix(ZZ, [1 N + 1; 0 1]) in G)

  # words are turned into matrices and coset actions correctly, also for huge exponents
  S, T = gens(s_t_presentation())
  @test all(Oscar._matrix_of_word(S^k) == matrix(ZZ, [0 -1; 1 0])^mod(k, 4) for k in -5:5)
  @test Oscar._matrix_of_word(T^N) == matrix(ZZ, [1 N; 0 1])
  M = matrix(ZZ, [N+1 N; 1 1])
  B = matrix(ZZ, [2 1; 1 1])
  @test Oscar._matrix_of_word(s_t_decomposition(M)) == M
  @test coset_right_action_of(matrix(ZZ, [1 N; 0 1]), G) == t_right_perm(G)^N
  @test coset_right_action_of(M * B, G) == coset_right_action_of(M, G) * coset_right_action_of(B, G)
  @test coset_left_action_of(M, G) == inv(coset_right_action_of(M, G))

  # order for some simple elements of SL(2,Z) must be correct
  x = Oscar.ModularGroupElem(W, matrix(ZZ, [1 0; 0 1]))
  @test order(x) == 1
  x = Oscar.ModularGroupElem(W, matrix(ZZ, [-1 0; 0 -1]))
  @test order(x) == 2
  x = Oscar.ModularGroupElem(W, matrix(ZZ, [0 -1; 1 0]))
  @test order(x) == 4

  # a nontrivial matrix with trace -2 has infinite order
  x = Oscar.ModularGroupElem(W, matrix(ZZ, [-1 1; 0 -1]))
  @test !is_finite_order(x)
  @test_throws Oscar.InfiniteOrderError order(x)

  # order must be infinite whenever the trace exceeds 2
  x = Oscar.ModularGroupElem(W, matrix(ZZ, [N -1; 1 0]))
  @test !is_finite_order(x)
  @test_throws Oscar.InfiniteOrderError order(x)
  # whenever the trace is 1, the order must be 6
  y = Oscar.ModularGroupElem(W, matrix(ZZ, [2 -3; 1 -1]))
  @test order(y) == 6

  @test_throws ArgumentError modular_subgroup_via_right_action(cperm([1,2,3]), cperm([1,2]))
  @test_throws ArgumentError modular_subgroup_via_left_action(cperm([1,2]), cperm([3,4]))

  # Powers of T belong to this subgroup exactly when the exponent is divisible by 3.
  @testset "Membership of powers of T" begin
    P = symmetric_group(3)
    G = modular_subgroup_via_right_action(one(P), P(cperm([1, 2, 3])))
    S, T = gens(s_t_presentation())

    for (n, expected) in [(-3, true), (-1, false), (0, true),
                          (1, false), (3, true)]
      A = matrix(ZZ, [1 n; 0 1])
      @test (A in G) == expected
      @test is_word_element_of(T^n, G) == expected
    end
  end

  # Left and right actions differ by inversion.
  @testset "Left and right coset actions" begin
    P = symmetric_group(3)
    s = one(P)
    t = P(cperm([1, 2, 3]))
    G = modular_subgroup_via_right_action(s, t)
    T = matrix(ZZ, [1 1; 0 1])

    @test index(G) == 3
    @test coset_right_action_of(T, G) == t
    @test coset_left_action_of(T, G) == t^-1

    H = modular_subgroup_via_left_action(s, t^-1)
    @test t_right_perm(H) == t
    @test H == G
  end

  # The i-th right coset representative maps the identity coset to coset i,
  # and the left coset representatives are their inverses.
  @testset "Coset representatives" begin
    s = cperm([1, 2], [3, 4], [5, 6], [7, 8], [9, 10])
    t = cperm([1, 4], [2, 5, 9, 10, 8], [3, 7, 6])
    G = modular_subgroup_via_right_action(s, t)
    S, T = gens(s_t_presentation())

    reps = @inferred right_coset_representatives(G)
    @test length(reps) == index(G)
    @test all(Oscar._image_of_pt(reps[i], G, 1) == i for i in 1:index(G))
    @test reps == [one(S), S, T*S, T, S*T, S*T*S, S*T^-1*S, S*T^-1, S*T^2, S*T^-2]

    @test right_coset_representatives(W) == [one(S)]

    lreps = @inferred left_coset_representatives(G)
    @test lreps == inv.(reps)
    @test all(Oscar._image_of_pt(inv(lreps[i]), G, 1) == i for i in 1:index(G))
    @test left_coset_representatives(W) == [one(S)]
  end

  # Equal indices do not imply equal subgroups or inclusion.
  @testset "Different subgroups of index three" begin
    P = symmetric_group(3)
    s = P(cperm([2, 3]))
    t = P(cperm([1, 2]))
    H = modular_subgroup_via_right_action(s, t)
    K = modular_subgroup_via_right_action(t, s)
    S = matrix(ZZ, [0 -1; 1 0])
    T = matrix(ZZ, [1 1; 0 1])

    @test index(H) == index(K) == 3
    @test S in H
    @test !(S in K)
    @test T in K
    @test !(T in H)
    @test H != K
    @test !issubset(H, K)
    @test !issubset(K, H)
  end

  # Relations and transitivity are separate requirements for a coset action.
  @testset "Invalid coset actions" begin
    P2 = symmetric_group(2)
    s = one(P2)
    t = P2(cperm([1, 2]))

    @test !defines_coset_action_s_t(s, t)
    @test_throws ArgumentError modular_subgroup_via_right_action(s, t)

    P3 = symmetric_group(3)
    u = P3(cperm([2, 3]))

    @test !defines_coset_action_s_t(u, u)
    @test_throws ArgumentError modular_subgroup_via_right_action(u, u)
  end

  # Invalid shapes and determinants cannot represent elements of SL(2,Z).
  @testset "Invalid matrices" begin
    bad_matrices = [
      identity_matrix(ZZ, 1),
      identity_matrix(ZZ, 3),
      matrix(ZZ, [1 0 0; 0 1 0]),
      zero_matrix(ZZ, 2, 2),
      matrix(ZZ, [1 0; 0 -1]),
      matrix(ZZ, [2 0; 0 1]),
    ]

    for A in bad_matrices
      @test !(A in W)
      @test !(A in H)
      @test_throws ArgumentError s_t_decomposition(A)
      @test_throws ArgumentError coset_right_action_of(A, H)
      @test_throws ArgumentError coset_left_action_of(A, H)
    end
  end

  # Finite-index modular subgroups are infinite, nonabelian and finitely generated.
  @testset "Group properties" begin
    for G in (W, H)
      @test !is_trivial(G)
      @test !is_finite(G)
      @test !is_abelian(G)
      @test !is_cyclic(G)
      @test is_finitely_generated(G)
    end
  end
end

# Cusps of subgroups of SL(2,Z) and PSL(2,Z): representatives, widths, equivalence and
# coset representatives, compared with the results of the GAP package ModularGroup.
@testset "Cusps" begin
  # contains -I, so that the projectivization is given by the same permutations
  @testset "Index $n" for (n, s, t, finite_cusps, widths) in [
    (
      10,
      cperm([1, 2], [3, 4], [5, 6], [7, 8], [9, 10]),
      cperm([1, 4], [2, 5, 9, 10, 8], [3, 7, 6]),
      QQ.([0, 1]),
      [2, 5, 3],
    ),
    (
      24,
      cperm(
        [1, 2], [3, 6], [4, 8], [5, 9], [7, 11], [10, 13], [12, 15], [14, 17], [16, 19],
        [18, 21], [20, 23], [22, 24],
      ),
      cperm(
        [1, 3, 7, 4], [2, 5], [6, 9, 8, 12, 14, 10], [11, 13, 16, 20, 18, 15],
        [17, 21, 22, 19], [23, 24],
      ),
      QQ.([0, 1, 2, 3//2, 5//3]),
      [4, 2, 6, 6, 4, 2],
    ),
    (
      144,
      cperm(
        [1, 2], [3, 7], [4, 9], [5, 11], [6, 13], [8, 16], [10, 19], [12, 21], [14, 24],
        [15, 26], [17, 28], [18, 29], [20, 32], [22, 35], [23, 36], [25, 38], [27, 40],
        [30, 44], [31, 42], [33, 48], [34, 50], [37, 54], [39, 53], [41, 58], [43, 60],
        [45, 61], [46, 63], [47, 65], [49, 68], [51, 71], [52, 56], [55, 75], [57, 78],
        [59, 81], [62, 83], [64, 85], [66, 86], [67, 87], [69, 89], [70, 90], [72, 93],
        [73, 80], [74, 96], [76, 99], [77, 101], [79, 103], [82, 106], [84, 108],
        [88, 111], [91, 115], [92, 110], [94, 119], [95, 121], [97, 124], [98, 125],
        [100, 127], [102, 128], [104, 130], [105, 117], [107, 113], [109, 134],
        [112, 131], [114, 135], [116, 137], [118, 138], [120, 129], [122, 139],
        [123, 140], [126, 142], [132, 141], [133, 143], [136, 144],
      ),
      cperm(
        [1, 3, 8, 17, 10, 4], [2, 5, 12, 22, 25, 14, 6], [7, 13, 23, 15],
        [9, 18, 30, 45, 62, 69, 49, 33, 20, 11], [16, 26, 39, 41, 27],
        [19, 31, 46, 64, 61, 43, 29], [21, 32, 47, 66, 51, 34],
        [24, 37, 55, 76, 100, 115, 135, 122, 95, 73, 53, 36],
        [28, 40, 57, 79, 104, 109, 84, 63, 81, 82, 59, 42],
        [35, 50, 70, 91, 116, 130, 120, 94, 72, 52], [38, 56, 77, 97, 74, 54], [44, 60],
        [48, 67, 65], [58, 80, 105, 131, 140, 124, 138, 119, 102, 78],
        [68, 88, 112, 110, 86, 87], [71, 92, 117, 121, 136, 114, 90],
        [75, 96, 123, 111, 89, 113, 98], [83, 85, 108, 133, 132, 107], [93, 118, 101],
        [99, 125, 141, 126], [103, 128, 129], [127, 142, 143, 134, 137], [139, 144],
      ),
      QQ.([
        0, 1, -1, 2, -2, -1//2, 1//2, 3, -1//3, 1//3, -3//2, -2//3, 5//2, -3//4, -2//5,
        2//5, -5//4, -2//7, 3//7, 8//3, 10//3, 4//9, 5//9
      ]),
      [6, 7, 4, 10, 5, 7, 6, 12, 12, 10, 6, 2, 3, 10, 6, 7, 7, 6, 3, 4, 3, 1, 5, 2],
    ),
  ]
    P = projective_modular_subgroup_via_right_action(s, t)
    @test index(P) == n
    @test (@inferred cusps(P)) == [PosInf(); finite_cusps]
    G = modular_subgroup_via_right_action(s, t)
    @test cusps(Oscar.projectivization(G)) == [PosInf(); finite_cusps]
    @test [@inferred(cusp_width(c, P)) for c in cusps(P)] == widths
    @test sum(widths) == n
    cs = cusps(P)
    @test [are_equivalent_cusps(c, d, P) for c in cs, d in cs] == [c == d for c in cs, d in cs]
    gens = [Oscar._matrix_of_word(w) for w in word_gens(P)]
    @test all(are_equivalent_cusps(c, Oscar.moebius_transformation(A, c), P) for c in cs, A in gens)
    cusp_of(c) = Oscar.moebius_transformation(
      Oscar._matrix_of_word(coset_representative_of_cusp(c, P)), PosInf()
    )
    @test all(cusp_of(c) == c for c in cs)
    @test all(cusp_of(Oscar.moebius_transformation(A, c)) == c for c in cs, A in gens)
    @test (@inferred cusps(G)) == cs
    @test [cusp_width(c, G) for c in cs] == widths
    @test [are_equivalent_cusps(c, d, G) for c in cs, d in cs] == [c == d for c in cs, d in cs]
    sl_cusp_of(c) = Oscar.moebius_transformation(
      Oscar._matrix_of_word(coset_representative_of_cusp(c, G)), PosInf()
    )
    @test all(are_equivalent_cusps(sl_cusp_of(c), c, G) for c in cs)
  end

  # the subgroup of SL(2,Z) generated by T^2 and [1 0; 2 1], which does not contain -I
  G = modular_subgroup_via_right_action(
    cperm([1, 2, 5, 3], [4, 8, 10, 9], [6, 11, 7, 12]),
    cperm([1, 4], [2, 6], [3, 7], [5, 10], [8, 12, 9, 11]),
  )
  @test matrix(ZZ, [1 2; 0 1]) in G
  @test matrix(ZZ, [1 0; 2 1]) in G
  @test !(matrix(ZZ, [-1 0; 0 -1]) in G)
  P = Oscar.projectivization(G)
  @test index(P) == 6
  @test cusps(P) == [PosInf(); QQ.([0, 1])]
  @test [cusp_width(c, P) for c in cusps(P)] == [2, 2, 2]
  # 2 = T^2(0) and 1//2 = [1 0; 2 1](infinity), given as Julia numbers
  @test cusp_width(2, P) == 2
  @test cusp_width(1//2, P) == 2
  @test are_equivalent_cusps(2, 0, P)
  @test are_equivalent_cusps(PosInf(), 1//2, P)
  @test !are_equivalent_cusps(2, PosInf(), P)
  @test cusps(G) == cusps(P)
  @test [cusp_width(c, G) for c in cusps(G)] == [2, 2, 2]
  @test are_equivalent_cusps(2, 0, G)
  @test !are_equivalent_cusps(2, PosInf(), G)
  for c in [PosInf(), QQ(0), QQ(1), QQ(2), QQ(1//2)]
    A = Oscar._matrix_of_word(coset_representative_of_cusp(c, G))
    @test are_equivalent_cusps(Oscar.moebius_transformation(A, PosInf()), c, G)
  end

  # example from the documentation of the GAP package
  P = projective_modular_subgroup_via_right_action(
    cperm([1, 2], [3, 7], [4, 8], [5, 9], [6, 10], [11, 12]),
    cperm([1, 3, 4], [2, 5, 6], [7, 10, 11], [8, 12, 9]),
  )
  @test !are_equivalent_cusps(PosInf(), 1, P)
  @test are_equivalent_cusps(-1, 1//2, P)
  @test are_equivalent_cusps(PosInf(), PosInf(), P)
  M = Oscar._matrix_of_word(coset_representative_of_cusp(4, P))
  @test M == matrix(ZZ, [1 -1; 1 0]) || M == matrix(ZZ, [-1 1; -1 0])
  @test isone(Oscar._matrix_of_word(coset_representative_of_cusp(PosInf(), P)))

  # example from the documentation of the GAP package, for SL(2,Z)
  G = modular_subgroup_via_right_action(
    cperm([1, 2, 6, 3], [4, 11, 15, 12], [5, 13, 16, 14], [7, 17, 9, 18], [8, 19, 10, 20], [21, 24, 22, 23]),
    cperm([1, 4, 5], [2, 7, 8], [3, 9, 10], [6, 15, 16], [11, 20, 21], [12, 19, 22], [13, 23, 17], [14, 24, 18]),
  )
  @test cusps(G) == [PosInf(); QQ.([0, 1, -1])]
  @test cusp_width(-1, G) == cusp_width(PosInf(), G) == 3
  @test !are_equivalent_cusps(PosInf(), 1, G)
  @test are_equivalent_cusps(-1, 1//2, G)
  @test Oscar._matrix_of_word(coset_representative_of_cusp(4, G)) == matrix(ZZ, [1 -1; 1 0])
end

# String membership and the GAP wrappers conjugate_group and normal_core for projective subgroups.
@testset "Projective string membership, conjugation and normal core" begin
  matrix_S = matrix(ZZ, [0 -1; 1 0])
  matrix_T = matrix(ZZ, [1 1; 0 1])

  # Gamma_0(2): a matrix belongs to G exactly when its lower-left entry is even.
  G = projective_modular_subgroup_via_right_action(cperm([1, 2]), cperm([2, 3]))
  for (text, expected) in [("S^2 * T", true), ("T", true), ("S", false), ("ST", false),
                           ("SST", true), ("s^-2*T", true), ("(S*T)^-3", true),
                           ("S*T^2*S^-1", true), ("S*T*S^-1", false),
                           ("T,S", true), ("S,T", false)]
    @test is_word_element_of(text, G) == expected
  end
  @test_throws ArgumentError is_word_element_of("", G)

  # Gamma_0(3): B lies in A^-1*K*A exactly when the lower-left entry of A*B*A^-1 is divisible by 3.
  K = projective_modular_subgroup_via_right_action(cperm([1, 2], [3, 4]), cperm([2, 3, 4]))
  A = matrix(ZZ, [0 -1; 1 1])
  H = conjugate_group(K, A)
  @test H isa Oscar.ProjectiveModularGroup
  @test index(H) == 4
  for M in (identity_matrix(ZZ, 2), matrix_S, matrix_T, matrix(ZZ, [2 1; -1 0]),
            matrix(ZZ, [1 0; 1 1]), matrix(ZZ, [1 0; 3 1]))
    @test (M in H) == iszero(mod((A*M*inv(A))[2, 1], 3))
  end
  @test conjugate_group(K, identity_matrix(ZZ, 2)) == K
  @test conjugate_group(K, -A) == H
  @test conjugate_group(H, inv(A)) == K
  @test_throws ArgumentError conjugate_group(K, matrix(ZZ, [2 0; 0 1]))

  N = normal_core(G)
  @test index(N) == 6
  @test issubset(N, G)
  @test conjugate_group(N, matrix_S) == N
  @test conjugate_group(N, matrix_T) == N
  @test normal_core(N) == N
end
