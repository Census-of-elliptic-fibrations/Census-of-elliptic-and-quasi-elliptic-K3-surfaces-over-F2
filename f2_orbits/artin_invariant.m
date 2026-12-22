// artin_invariant.m
//
// ArtinInvariant(E, P2): the Artin invariant of a supersingular elliptic K3 surface over F_2,
// as it was computed for the census.  This file only defines functions; it runs nothing.
//
// Start Magma inside f2_orbits/ and type
//     load "artin_invariant.m";
// It loads the shared definitions of oscar_artin_census.m (its Parts 1 to 4, which it copies
// to work/defs.m, as split.sh does), then matrices.m, split_count.m and general_count.m.
//
// Example:
//     E := CensusCurveFromKey(4718592);
//     P2 := "1 -32 480 -4480 29120 -139776 512448 -1462272 3264000 -5570560 6336512 0 -25346048 89128960 -208896000 374341632 -524746752 572522496 -477102080 293601280 -125829120 33554432 -4194304";
//     sigma, sections := ArtinInvariant(E, P2);
// (P2 is the one of that key in supersingular_rows.csv.)  combined.csv has sigma = 3 and 184
// sections for this key.

// The definitions of oscar_artin_census.m, without its run (Parts 5 and 6).
ArtinDefsText := Read("oscar_artin_census.m");
ArtinDefsCut := Index(ArtinDefsText, "\n// Part 5.");
error if ArtinDefsCut eq 0, "artin_invariant.m: Part 5 not found in oscar_artin_census.m";
System("mkdir -p work");
Write("work/defs.m", Substring(ArtinDefsText, 1, ArtinDefsCut) : Overwrite := true);
delete ArtinDefsText;

load "work/defs.m";
load "matrices.m";
load "split_count.m";
load "general_count.m";

function ArtinInvariant(E, P2 : Check := false)
    // The Artin invariant of a supersingular elliptic K3 surface over F_2.
    //   Input:  E,  an elliptic curve over F_2(t) with polynomial a_i, deg a_i <= 2i and
    //               a2 = 0, minimal at every place (for example CensusCurveFromKey(key))
    //           P2, the polynomial P_2 of the surface: either the census string (integers
    //               separated by spaces, constant term first) or a polynomial with integer
    //               coefficients (from P2FromData)
    //           Check, a boolean (optional, false by default): also test sigma against the
    //               level bound, the theta series and the cohomological method, as the census
    //               runs did
    //   Output: sigma, an integer in [1..10], with disc NS(X over the closure) = -2^(2 sigma);
    //           the number of non-zero sections P with (P.O) = 0 over the algebraic closure
    //   It uses the single-place method (SplitCount) when it applies, and the section algebra
    //   (GeneralCount) otherwise.  The second one uses random elements: the result does not
    //   depend on them, but set the seed with SetSeed for a repeatable run.
    //   It stops with an error if the field is not F_2(t), if the model is not as above, or if
    //   the surface is not supersingular.  Minimality is not checked.
    K := BaseRing(E);
    error if Type(K) ne FldFunRat or #BaseRing(K) ne 2,
        "ArtinInvariant: E must be defined over F_2(t)";
    a, w := PolynomialModel(E);
    error if w ne 2, "ArtinInvariant: not a K3 model, deg a_i <= 2i fails or the surface is rational";
    error if a[2] ne 0, "ArtinInvariant: the model must have a2 = 0";
    if Type(P2) ne MonStgElt then
        P2 := Join([ Sprint(c) : c in Coefficients(P2) ], " ");
    end if;
    m, orders := SupersingularFrobeniusOrder(P2);
    error if m eq 0, "ArtinInvariant: the surface is not supersingular";

    sigma, sections := SplitCount(E);
    if sigma eq 0 then
        sigma, sections := GeneralCount(E, m);
    end if;

    if Check then
        error if sigma gt LevelUpperBound(m, orders), "ArtinInvariant: sigma is above the level bound";
        error if sigma notin CensusThetaSet(E), "ArtinInvariant: sigma is not allowed by the theta series";
        error if sigma notin ArtinInvariantCohomology(E, P2),
            "ArtinInvariant: sigma is not allowed by the cohomological method";
    end if;
    return sigma, sections;
end function;
