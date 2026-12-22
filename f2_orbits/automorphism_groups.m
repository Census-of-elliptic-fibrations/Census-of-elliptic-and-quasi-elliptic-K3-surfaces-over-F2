// automorphism_groups.m
//
// The group Aut(X, O, F) over F_2 of an elliptic K3 surface of the census: the automorphisms of X
// defined over F_2 that preserve the zero section O and the fibre class F.  They are allowed to
// move the base P^1.  In terms of the Weierstrass model [a1, 0, a3, a4, a6], they are the
// substitutions
//
//     (s, t) -> M (s, t),    x -> x + q,    y -> y + p x + r,        q = p^2 + a1 p,
//
// with M in GL(2, F_2) and p, r binary forms of degree 2 and 6, that leave the model unchanged
// (TransformNormalizedF2 in elliptic_fibration_orbits_f2.m).  Inversion on the fibres is the one
// with M = 1, p = a1, r = a3, so the group always has even order.
//
// Such a substitution is an automorphism of the graded ring F_2[s, t, x, y] (weights 1, 1, 4, 6),
// and it is determined by its action on the piece of degree 6, which has the basis
//
//     y,  x s^2,  x s t,  x t^2,  s^6,  s^5 t,  ...,  t^6.
//
// So the group is returned as a group of 11 x 11 matrices over F_2: row i is the image of the
// i-th element of this basis.
//
// Run Magma from the repository root.  Adapted from the uploaded version.

load "../elliptic_fibration_orbits_f2.m";

function EF2StabilizerSetup(prefix)
    // What is needed to find the automorphisms of every model with a given (a1, a3).
    //   Input:  prefix, a tuple <a1, a3> of binary forms of degree 2 and 6 over F_2
    //   Output: a tuple <pairs, shifts, kernel>, where
    //             pairs  lists <A, b, W, M, p> for each (M, p) that fixes (a1, a3): with r = 0 it
    //                    sends the vector z of (a4, a6) to z*A + b, and W is its 11 x 11 matrix;
    //             shifts is the 7 x 22 matrix whose rows are the changes of (a4, a6) made by
    //                    y -> y + r, for r in the basis s^6, ..., t^6;
    //             kernel lists the r, as vectors of length 7, that change nothing.
    a1 := prefix[1];
    a3 := prefix[2];
    R := EF2CheckModel([ Parent(a1) | a1,0,a3,0,0 ]);
    k := BaseRing(R);
    V22 := VectorSpace(k, 22);
    B2 := EF2BinaryBasis(R, 2);
    B6 := EF2BinaryBasis(R, 6);
    shifts := Matrix(k, 7, 22,
        &cat[ Eltseq(EF2PairVector(a1*r, r^2+a3*r)) : r in B6 ]);
    kernel := [ v : v in NullSpace(shifts) ];
    pairs := [* *];
    for g in GL(2, k) do
        M := Matrix(g);
        if EF2BaseChange(a1, M) ne a1 then continue; end if;
        b3 := EF2BaseChange(a3, M);
        for n in [0..7] do
            p := EF2FormFromMask(R, 2, n);
            q := p^2+a1*p;
            if b3+a1*q ne a3 then continue; end if;
            rows := [];
            for i in [1..22] do
                c, e := EF2PairFromVector(R, V22.i);
                c := EF2BaseChange(c, M);
                e := EF2BaseChange(e, M);
                rows cat:= Eltseq(EF2PairVector(c, e+q*c));
            end for;
            A := Matrix(k, 22, 22, rows);
            b := V22!EF2PairVector(q^2+p*a3, q^3);
            // The action on the piece of degree 6, with r = 0.
            w := [ k | 1 ] cat EF2Coefficients(p, 2) cat [ k | 0 : i in [1..7] ];
            for m in B2 do
                mm := EF2BaseChange(m, M);
                w cat:= [ k | 0 ] cat EF2Coefficients(mm, 2)
                        cat EF2Coefficients(q*mm, 6);
            end for;
            for f in B6 do
                w cat:= [ k | 0 : i in [1..4] ]
                        cat EF2Coefficients(EF2BaseChange(f, M), 6);
            end for;
            Append(~pairs, <A, b, Matrix(k, 11, 11, w), M, p>);
        end for;
    end for;
    return <pairs, shifts, kernel>;
end function;

function EF2AutomorphismElements(setup, z)
    // The automorphisms of the model with a given (a4, a6), for the prefix of the setup.
    //   Input:  setup, the output of EF2StabilizerSetup; z, the vector of (a4, a6) in F_2^22
    //   Output: a list of <i, r>: the automorphism is (M, p, r), with (M, p) the i-th pair of
    //           the setup and r a vector of length 7 (coefficients of s^6, ..., t^6)
    error if #BaseRing(setup[2]) ne 2 or Degree(z) ne 22,
        "EF2AutomorphismElements: needs a setup over F_2 and z in F_2^22";
    pairs := setup[1];
    out := [* *];
    for i in [1..#pairs] do
        // (M, p, r) sends z to z*A + b + r*shifts, so r must make up the difference.
        delta := z*pairs[i][1]+pairs[i][2]+z;
        ok, r0 := IsConsistent(setup[2], delta);
        if not ok then continue; end if;
        for v in setup[3] do
            Append(~out, <i, r0+v>);
        end for;
    end for;
    return out;
end function;

function EF2AutomorphismMatrix(setup, element)
    // The 11 x 11 matrix of an automorphism.
    //   Input:  setup, the output of EF2StabilizerSetup; element, a tuple <i, r> as above
    //   Output: an element of GL(11, F_2)
    W := setup[1][element[1]][3];
    for j in [1..7] do
        W[1, 4+j] := element[2][j];
    end for;
    return GL(11, BaseRing(W))!W;
end function;

function EF2GroupLabel(mats)
    // The isomorphism type of a group given by the list of all its elements.
    //   Input:  mats, a list of distinct elements of GL(11, F_2) that should form a group
    //   Output: its small group label "order.number" ("" when Magma cannot identify groups of
    //           that order), and its name from GroupName ("" when that fails)
    // It fails an assertion if the matrices do not form a group.
    error if #mats eq 0 or #BaseRing(mats[1]) ne 2, "EF2GroupLabel: needs elements of GL(11, F_2)";
    n := #mats;
    if n eq 1 then return "1.1", "C1"; end if;
    if n eq 2 then return "2.1", "C2"; end if;
    G := GL(11, BaseRing(mats[1]));
    gens := [ G | ];
    H := sub< G | >;
    for g in mats do
        if g in H then continue; end if;
        Append(~gens, g);
        H := sub< G | gens >;
        if #H ge n then break; end if;
    end for;
    assert #H eq n;                              // so the n matrices are exactly a group
    // The regular representation, for the small groups database.
    position := AssociativeArray(Integers());
    for i in [1..n] do
        position[EF2BitKey(Eltseq(mats[i]))] := i;
    end for;
    perms := [ [ position[EF2BitKey(Eltseq(mats[i]*g))] : i in [1..n] ] : g in gens ];
    P := PermutationGroup< n | perms >;
    assert #P eq n;
    label := "";
    if CanIdentifyGroup(n) then
        id := IdentifyGroup(P);
        label := Sprintf("%o.%o", id[1], id[2]);
    end if;
    name := "";
    try
        name := GroupName(P);
    catch e
        name := "";
    end try;
    return label, name;
end function;

function FibrationAutomorphismGroupF2(R, key : Check := true)
    // Aut(X, O, F) over F_2 for one surface.
    //   Input:  R, the polynomial ring F_2[s, t]; key, a census key; Check, a boolean (optional,
    //           true by default) that switches on the test described below.
    //   Output: the group, as a subgroup of GL(11, F_2); the list of its elements as tuples
    //           <M, p, r> with M a 2 x 2 matrix and p, r forms; its small group label; its name
    //
    // The automorphisms are not found by substituting into the model.  They are found by linear
    // algebra: EF2StabilizerSetup stores, for each (M, p) fixing (a1, a3), a matrix A and a vector
    // b such that the substitution sends the vector z of (a4, a6) to z*A + b, and
    // EF2AutomorphismElements solves for the r that bring it back to z.  So the answer is only as
    // correct as the formulas for A, b and shifts.
    //
    // Check tests those formulas.  For each triple (M, p, r) found, it carries out the actual
    // substitution with TransformNormalizedF2 and asserts that the result is the same model.  It
    // does not change the output; Check := false only skips the test, to save time.
    //
    // Check does not test two things:
    //   - that no automorphism is missing (run_automorphism_groups.m compares the order with the
    //     stabiliser order from the enumeration);
    //   - the 11 x 11 matrices (EF2GroupLabel asserts that they generate a group of the right
    //     order, and nothing more).
    model := FibrationFromKeyF2(R, key);
    k := BaseRing(R);
    setup := EF2StabilizerSetup(<model[1], model[3]>);
    z := VectorSpace(k, 22)!EF2PairVector(model[4], model[5]);
    elements := EF2AutomorphismElements(setup, z);
    B6 := EF2BinaryBasis(R, 6);
    triples := [* *];
    for e in elements do
        r := &+[ e[2][j]*B6[j] : j in [1..7] ];
        M := setup[1][e[1]][4];
        p := setup[1][e[1]][5];
        if Check then
            assert TransformNormalizedF2(model, M, p, r) eq model;
        end if;
        Append(~triples, <M, p, r>);
    end for;
    mats := [ EF2AutomorphismMatrix(setup, e) : e in elements ];
    label, name := EF2GroupLabel(mats);
    return sub< GL(11, k) | mats >, triples, label, name;
end function;

function FibrationAutomorphismGroupsF2(prefix, keys : CheckEvery := 1000)
    // The groups of all the given models with one (a1, a3).
    //   Input:  prefix, a tuple <a1, a3>; keys, census keys whose models have that (a1, a3).
    //           CheckEvery, an integer (optional, 1000 by default): one model in every CheckEvery
    //           gets the test of Check in FibrationAutomorphismGroupF2, that is, each of its
    //           automorphisms is substituted into it with TransformNormalizedF2 and must give
    //           the same model.  CheckEvery := 1 tests every model.
    //   Output: three lists aligned with keys: the orders, the small group labels, the names
    a1 := prefix[1];
    a3 := prefix[2];
    R := Parent(a1);
    k := BaseRing(R);
    V22 := VectorSpace(k, 22);
    B6 := EF2BinaryBasis(R, 6);
    setup := EF2StabilizerSetup(prefix);
    known := AssociativeArray(Strings());        // the elements of a group -> <label, name>
    orders := [ Integers() | ];
    labels := [ Strings() | ];
    names := [ Strings() | ];
    baseorders := [ Integers() | ];
    for j in [1..#keys] do
        z := EF2VectorFromMask(V22, keys[j] mod 2^22);
        elements := EF2AutomorphismElements(setup, z);
        if (j-1) mod CheckEvery eq 0 then
            model := FibrationFromKeyF2(R, keys[j]);
            assert model[1] eq a1 and model[3] eq a3;
            for e in elements do
                r := &+[ e[2][i]*B6[i] : i in [1..7] ];
                assert TransformNormalizedF2(model, setup[1][e[1]][4],
                    setup[1][e[1]][5], r) eq model;
            end for;
        end if;
        id := Sprint([ 128*e[1]+EF2BitKey(Eltseq(e[2])) : e in elements ]);
        found, value := IsDefined(known, id);
        if not found then
            label, name := EF2GroupLabel(
                [ EF2AutomorphismMatrix(setup, e) : e in elements ]);
            value := <label, name>;
            known[id] := value;
        end if;
        Append(~orders, #elements);
        Append(~baseorders, #{setup[1][e[1]][4] : e in elements});
        Append(~labels, value[1]);
        Append(~names, value[2]);
    end for;
    return orders, labels, names, baseorders;
end function;
