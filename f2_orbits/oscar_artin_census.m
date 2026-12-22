// oscar_artin_census.m
//
// EVERYTHING FOR THE ARTIN INVARIANTS OF THE SUPERSINGULAR CENSUS SURFACES IN ONE FILE.  It loads
// nothing.  For each row of infile (rows first..last) it computes sigma by the full count of the
// sections with (P.O) = 0 over F_(2^m), checks it against the level bound, the theta series and
// (where it applies) the chain method, and appends one line to outfile.
//
// Start Magma in the repository root (the folder of the git clone): it reads
// alvaros_experimental_code/supersingular_rows.csv and writes into alvaros_experimental_code/.
// For example, with 16 GB:
//     cd Census-of-elliptic-and-quasi-elliptic-K3-surfaces-over-F2
//     magma -b first:=1 last:=300 alvaros_experimental_code/run_in_magma/oscar_artin_census.m < /dev/null
// If the input cannot be read it prints one message and runs nothing.
// Expected cost: about 16 s per surface on average (1 s to 2 min): about 80 minutes for 300 rows,
// about 35 CPU hours for all 7922.  Peak memory not measured.  Ctrl-C (or scancel) stops it; the
// same command continues where it stopped.
//
// Options (name:=value on the command line):
//     first, last  the range of data rows (default: all 7922)
//     infile       default alvaros_experimental_code/supersingular_rows.csv
//     outfile      default alvaros_experimental_code/artin_census.csv
//     errfile      default alvaros_experimental_code/artin_census_errors.csv
//     chain        1 (default) to run the chain check, 0 not to
//
// Output columns: key, m, sigma, sections (number of sections with (P.O) = 0 over the algebraic
// closure), bound (the level bound B), chain (sigma from the chain method, or ""), check ("ok", or
// the failed checks: "sigma>B", "theta", "chain"), seconds.
//
// Built by build_oscar_files.sh from the sources (change those, not this file):
//   Part 1  alvaros_experimental_code/function_census2.m: PolynomialModel, SectionIdeal,
//           FibreRootCounts, BaseChangeModel, SectionWeight
//   Part 2  alvaros_experimental_code/artin_invariant_bounds.m: SupersingularFrobeniusOrder,
//           LevelUpperBound, ThetaCoefficients, ThetaAdmissibleSigmas,
//           SupersingularArtinInvariantByVariety
//   Part 3  alvaros_experimental_code/artin_alt_cohomology.m (the chain check)
//   Parts 4, 6  alvaros_experimental_code/run_census_artin.m


// =======================================================================================
// Part 1.  From alvaros_experimental_code/function_census2.m
// =======================================================================================

function PolynomialModel(E)
    // The coefficients of E as polynomials, and the weight of the model.
    //   Input:  E, an elliptic curve over a rational function field F_q(t) with polynomial a_i
    //   Output: the sequence [a1, a2, a3, a4, a6] of polynomials in t; the least w >= 1 such that
    //           deg a_i <= i*w for all i
    F := BaseRing(E);
    error if Type(F) ne FldFunRat, "PolynomialModel: E must be over a rational function field";
    a := aInvariants(E);
    error if &or[ Denominator(c) ne 1 : c in a ], "PolynomialModel: the a_i must be polynomials";
    polys := [ Numerator(c) : c in a ];
    weights := [1, 2, 3, 4, 6];
    return polys, Max([1] cat [ Ceiling(Degree(polys[i]) / weights[i]) : i in [1..5] ]);
end function;


function SectionIdeal(E, e, Z : FieldEquations := false)
    // The polynomial system whose solutions are the sections with (P.O) = e and denominator Z,
    // before discarding the solutions where X and Z have a common factor.
    //   Input:  E, as in PolynomialModel; e, the value of (P.O); Z, a monic polynomial over the
    //           constant field k with Degree(Z) <= e; FieldEquations, if true, adds c^q = c for
    //           every unknown c, keeping only the sections over k(t) (much faster for q = 2)
    //   Output: the ideal I in a polynomial ring over k whose variables are the coefficients of X
    //           (2e + 2w + 1 of them, constant term first) followed by those of Y (3e + 3w + 1);
    //           the degrees dx = 2e + 2w and dy = 3e + 3w of X and Y
    k := BaseRing(BaseRing(E));
    polys, w := PolynomialModel(E);
    dx := 2*e + 2*w;
    dy := 3*e + 3*w;
    S := PolynomialRing(k, dx + dy + 2, "grevlex");
    P := PolynomialRing(S);
    t := P.1;
    A := [];
    for f in polys do
        c := Coefficients(f);
        Append(~A, &+[ P | (S ! c[i])*t^(i-1) : i in [1..#c] ]);
    end for;
    z := Coefficients(Z);
    ZP := &+[ P | (S ! z[i])*t^(i-1) : i in [1..#z] ];
    X := &+[ P | S.i*t^(i-1) : i in [1..dx + 1] ];
    Y := &+[ P | S.(dx + 1 + i)*t^(i-1) : i in [1..dy + 1] ];
    equation := Y^2 + A[1]*X*Y*ZP + A[3]*Y*ZP^3 - X^3 - A[2]*X^2*ZP^2 - A[4]*X*ZP^4 - A[5]*ZP^6;
    equations := Coefficients(equation);
    if FieldEquations then
        equations cat:= [ S.i^#k - S.i : i in [1..Rank(S)] ];
    end if;
    I := ideal< S | equations >;
    error if not FieldEquations and (1 notin I) and not IsZeroDimensional(I), "SectionIdeal: the system is not zero-dimensional; is the model minimal?";
    return I, dx, dy;
end function;


function FibreRootCounts(ks)
    // The number of vectors of norm 2 and of norm 4 in the root lattice of a fibre.
    //   Input:  ks, a Kodaira symbol as a string ("I4", "IV*", "I0*", ...)
    //   Output: two integers n2, n4; both 0 for an irreducible fibre
    A := func< n | < n*(n + 1), Binomial(n + 1, 2)*Binomial(n - 1, 2) > >;
    D := func< n | < 2*n*(n - 1), 16*Binomial(n, 4) + 2*n > >;
    case ks:
        when "I0", "I1", "II": r := < 0, 0 >;
        when "III": r := A(1);
        when "IV": r := A(2);
        when "IV*": r := < 72, 270 >;
        when "III*": r := < 126, 756 >;
        when "II*": r := < 240, 2160 >;
    else
        if ks[#ks] eq "*" then
            r := D(StringToInteger(Substring(ks, 2, #ks - 2)) + 4);
        else
            r := A(StringToInteger(Substring(ks, 2, #ks - 1)) - 1);
        end if;
    end case;
    return r[1], r[2];
end function;


function BaseChangeModel(E, L)
    // The same polynomial model over a larger constant field.
    //   Input:  E, as in PolynomialModel, over k(t); L, an extension of k
    //   Output: the elliptic curve over L(t) with the same coefficients
    polys := PolynomialModel(E);
    FL := FunctionField(L);
    RL := PolynomialRing(L);
    return EllipticCurve([ FL | Evaluate(RL ! [ L ! c : c in Coefficients(f) ], FL.1) : f in polys ]);
end function;


function SectionWeight(Ed, LI, w, x, y)
    // The number of vectors of least norm in the coset of W/R given by a section with (P.O) = 0.
    //   Input:  Ed, an elliptic curve over L(t) with polynomial coefficients, minimal at every
    //           place, of weight w; LI, LocalInformation(Ed); w, the weight (2 for a K3);
    //           x, y, polynomials in t of degrees <= 2w, <= 3w, a point of Ed with (P.O) = 0
    //   Output: the product over the singular fibres over the algebraic closure of m_v(P): 1 if P
    //           meets the identity component, otherwise the number of vectors of least norm in
    //           the class of R_v^*/R_v of the component P meets
    F := BaseRing(Ed);
    T := F.1;
    a1, a2, a3, a4, a6 := Explode(aInvariants(Ed));
    b2, b4, b6, b8 := Explode(bInvariants(Ed));
    psi2 := 2*y + a1*x + a3;
    dfdx := 3*x^2 + 2*a2*x + a4 - a1*y;
    psi3 := 3*x^4 + b2*x^3 + 3*b4*x^2 + 3*b6*x + b8;
    disc := Discriminant(Ed);
    weight := 1;
    for I in LI do
        Pl, vD, _, _, KS := Explode(I);
        ks := Sprint(KS);
        if ks in ["I0", "I1", "II", "II*"] then continue; end if;
        FP := FunctionField(Pl);
        // At infinity the model is rescaled by u = 1/t^w; a quantity of weight k changes by u^k.
        shift := Valuation(FP ! T, Pl) lt 0 select w else 0;
        V := func< f, k | f eq 0 select 10^9 else Valuation(FP ! f, Pl) + k*shift >;
        error if V(disc, 12) ne vD, "SectionWeight: the model is not minimal at a fibre of type", ks;
        error if V(x, 2) lt 0, "SectionWeight: the section is not integral, so (P.O) > 0";
        if V(dfdx, 4) le 0 or V(psi2, 3) le 0 then continue; end if;   // a smooth point: identity component
        if ks[#ks] ne "*" and ks notin ["II", "III", "IV"] then
            // Multiplicative, I_N: the component is +-i with i = min(v(psi_2), N/2), and the class
            // of A_(N-1)^* has Binomial(N, i) least vectors.
            N := StringToInteger(Substring(ks, 2, #ks - 1));
            i := Min(V(psi2, 3), N div 2);
            error if i lt 1 or (IsOdd(N) and V(psi2, 3) gt N div 2), "SectionWeight: unexpected v(psi_2) at a fibre of type", ks;
            m := Binomial(N, i);
        else
            c := V(psi3, 8) ge 3*V(psi2, 3) select 2*V(psi2, 3)/3 else V(psi3, 8)/4;
            m := 0;
            case ks:
                when "III": if c eq 1/2 then m := 2; end if;
                when "IV": if c eq 2/3 then m := 3; end if;
                when "IV*": if c eq 4/3 then m := 27; end if;
                when "III*": if c eq 3/2 then m := 56; end if;
            else
                // I_n^*, root lattice D_r with r = n + 4: the vector class has c = 1 and 2r least
                // vectors, the two spinor classes have c = r/4 and 2^(r-1) (all 8 for D_4).
                r := StringToInteger(Substring(ks, 2, #ks - 2)) + 4;
                if c eq 1 then m := 2*r; elif c eq r/4 then m := 2^(r - 1); end if;
            end case;
            error if m eq 0, "SectionWeight: local contribution", c, "is not possible at a fibre of type", ks;
        end if;
        weight *:= m^Degree(Pl);
    end for;
    return weight;
end function;




// =======================================================================================
// Part 2.  From alvaros_experimental_code/artin_invariant_bounds.m
// =======================================================================================

function SupersingularFrobeniusOrder(P2)
    // The order of Frobenius on the geometric Neron-Severi lattice of a supersingular K3 surface.
    //   Input:  P2, the census string of P_2 (integers separated by spaces, constant term first),
    //           P_2(T) = prod (1 - gamma_i T) over the 22 eigenvalues of the Frobenius of F_2
    //   Output: m, the lcm of the orders of the roots of unity gamma_i/2; the sorted sequence of
    //           those orders, one entry for each cyclotomic factor of P_2(t/2), with multiplicity.
    //           If some gamma_i/2 is not a root of unity (the surface is not supersingular), m = 0
    //           and the sequence is empty.
    c := [ StringToInteger(x) : x in Split(P2, " ") ];
    error if #c ne 23 or Abs(c[23]) ne 2^22,
        "SupersingularFrobeniusOrder: P2 must have degree 22 and leading coefficient +-2^22 (K3 over F_2)";
    Qx := PolynomialRing(Rationals());
    f := Qx ! [ c[i]/2^(i - 1) : i in [1..#c] ];
    orders := [ Integers() | ];
    for fac in Factorization(f) do
        g := fac[1]/LeadingCoefficient(fac[1]);
        found := 0;
        for e in [1..100] do                              // EulerPhi(e) <= 22 forces e <= 66
            if EulerPhi(e) eq Degree(g) and g eq Qx ! CyclotomicPolynomial(e) then
                found := e;
                break;
            end if;
        end for;
        if found eq 0 then return 0, [ Integers() | ]; end if;
        orders cat:= [ found : i in [1..fac[2]] ];
    end for;
    Sort(~orders);
    return LCM(orders), orders;
end function;


function LevelUpperBound(m, orders)
    // The upper bound for sigma from Artin-Tate and Brauer descent at every level d | m.
    //   Input:  m, orders, as returned by SupersingularFrobeniusOrder
    //   Output: B, the least over the divisors d of m of floor((d + min(22 - rho_d, m - d))/2),
    //           where rho_d, the rank of NS over F_(2^d), is the sum of EulerPhi(e) over the orders
    //           e dividing d; and a d where the least value is reached.  B <= m/2 (d = m).
    error if &+[ Integers() | EulerPhi(e) : e in orders ] ne 22,
        "LevelUpperBound: the orders must account for the 22 eigenvalues of a K3 surface";
    best := m div 2;
    arg := m;
    for d in Divisors(m) do
        rho := &+[ Integers() | EulerPhi(e) : e in orders | d mod e eq 0 ];
        b := (d + Min(22 - rho, m - d)) div 2;
        if b lt best then
            best := b;
            arg := d;
        end if;
    end for;
    return best, arg;
end function;


function ThetaCoefficients(N2, sigma, T)
    // The theta series of the frame W and of its dual, for given N_2 and sigma.
    //   Input:  N2, the number of vectors of norm 2 of W; sigma, an integer; T, a positive integer
    //   Output: two sequences of T rationals.  The first is [N_2, N_4, ..., N_(2T)], the numbers of
    //           vectors of W of norm 2, 4, ..., 2T.  The second is the numbers of vectors of the
    //           dual of W of norm 1, 2, ..., T.  They are what M_10(Gamma_0(2)) forces; if some
    //           entry is not a non-negative even integer, no such W exists.
    // With A = 2 E_2(2 tau) - E_2(tau), B = E_4(tau), B' = E_4(2 tau), a basis of the space is
    // A B^2, A B'^2, A B B', and the Fricke involution sends them to -16 A B'^2, -A B^2/16, -A B B'.
    s := func< n, k | &+[ d^k : d in Divisors(n) ] >;
    P := PolynomialRing(Rationals());
    x := P.1;
    A := P ! ([ 1 ] cat [ 24*(s(n, 1) - (IsEven(n) select 2*s(n div 2, 1) else 0)) : n in [1..T] ]);
    B := P ! ([ 1 ] cat [ 240*s(n, 3) : n in [1..T] ]);
    B2 := P ! ([ 1 ] cat [ IsEven(n) select 240*s(n div 2, 3) else 0 : n in [1..T] ]);
    f1 := (A*B^2) mod x^(T + 1);
    f2 := (A*B2^2) mod x^(T + 1);
    f3 := (A*B*B2) mod x^(T + 1);
    // theta_W = X f1 + Y f2 + Z f3 with: constant term 1; coefficient of q equal to N_2;
    // constant term of the dual, 2^(sigma - 5) (16 X + Y/16 + Z), equal to 1.
    c := (Rationals() ! 2)^(5 - sigma);
    a1 := Coefficient(f1, 1) - Coefficient(f3, 1);
    b1 := Coefficient(f2, 1) - Coefficient(f3, 1);
    r1 := N2 - Coefficient(f3, 1);
    a2 := 15;
    b2 := -15/16;
    r2 := c - 1;
    det := a1*b2 - a2*b1;
    X := (r1*b2 - r2*b1)/det;
    Y := (a1*r2 - a2*r1)/det;
    Z := 1 - X - Y;
    th := X*f1 + Y*f2 + Z*f3;
    du := (16*X*f2 + (Y/16)*f1 + Z*f3)/c;
    return [ Coefficient(th, n) : n in [1..T] ], [ Coefficient(du, n) : n in [1..T] ];
end function;


function ThetaAdmissibleSigmas(N2, n4R : T := 10)
    // The values of sigma that the theta series allows (stage 1b).
    //   Input:  N2, the number of roots of R; n4R, the number of vectors of norm 4 of R (both over
    //           the algebraic closure); T, how many coefficients of each theta series to test
    //   Output: the sequence of sigma in [1..10] for which the first T coefficients of theta_W and
    //           of the dual are non-negative even integers and N_4 >= n4R
    out := [ Integers() | ];
    for sigma in [1..10] do
        th, du := ThetaCoefficients(N2, sigma, T);
        ok := forall{ v : v in th cat du | Denominator(v) eq 1 and v ge 0 and IsEven(Numerator(v)) };
        if ok and th[2] ge n4R then Append(~out, sigma); end if;
    end for;
    return out;
end function;


function SupersingularArtinInvariantByVariety(E, m : Verbose := false)
    // The Artin invariant of a supersingular census surface, from all the sections with (P.O) = 0,
    // listed as points over F_(2^m) (no prime decomposition, which made SupersingularArtinInvariant
    // slow).
    //   Input:  E, a census model over F_2(t) of a supersingular K3 surface; m, the order of
    //           Frobenius on NS over the algebraic closure (SupersingularFrobeniusOrder), so that
    //           every section is defined over F_(2^m); Verbose, if true, prints the time of each step
    //   Output: sigma; the number of non-zero sections with (P.O) = 0 over the algebraic closure
    //   It stops with an error if N_4 - 16 N_2 + 136 is not 2^(17 - sigma).
    error if #BaseRing(BaseRing(E)) ne 2, "SupersingularArtinInvariantByVariety: E must be over F_2(t)";
    error if &+[ Integers() | Degree(I[1])*I[2] : I in LocalInformation(E) ] ne 24,
        "SupersingularArtinInvariantByVariety: not a K3 surface (the Euler number is not 24)";
    clock := Cputime();
    k := BaseRing(BaseRing(E));
    n2s := [ Integers() | ];
    n4R := 0;
    for I in LocalInformation(E) do
        n2, n4 := FibreRootCounts(Sprint(I[5]));
        for j in [1..Degree(I[1])] do
            Append(~n2s, n2);
            n4R +:= n4;
        end for;
    end for;
    N2 := &+([ 0 ] cat n2s);
    n4R +:= (N2^2 - &+([ 0 ] cat [ n^2 : n in n2s ])) div 2;

    I, dx := SectionIdeal(E, 0, PolynomialRing(k) ! 1);
    Groebner(I);
    if Verbose then printf "  [%os] Groebner basis\n", Cputime(clock); end if;
    count := 0;
    weighted := 0;
    if 1 notin I then
        L := GF(2, m);
        sols := VarietySequence(I, L);
        if Verbose then printf "  [%os] %o solutions over F_(2^%o)\n", Cputime(clock), #sols, m; end if;
        Ed := BaseChangeModel(E, L);
        LI := N2 eq 0 select [] else LocalInformation(Ed);
        RL := PolynomialRing(L);
        T := BaseRing(Ed).1;
        done := {};
        for s in sols do
            if s in done then continue; end if;
            // The Frobenius orbit of s; all its points have the same weight.
            orbit := [ s ];
            next := [ c^2 : c in s ];
            while next ne s do
                Append(~orbit, next);
                next := [ c^2 : c in next ];
            end while;
            for o in orbit do Include(~done, o); end for;
            x := Evaluate(RL ! s[1..dx + 1], T);
            y := Evaluate(RL ! s[dx + 2..#s], T);
            error if not IsPoint(Ed, [x, y]), "SupersingularArtinInvariantByVariety: a solution is not a point";
            weight := N2 eq 0 select 1 else SectionWeight(Ed, LI, 2, x, y);
            count +:= #orbit;
            weighted +:= #orbit*weight;
        end for;
        if Verbose then printf "  [%os] %o sections, total weight %o\n", Cputime(clock), count, weighted; end if;
    end if;

    S := n4R + weighted - 16*N2 + 136;
    e := Valuation(S, 2);
    error if S ne 2^e or e lt 7 or e gt 16, "SupersingularArtinInvariantByVariety: N_4 - 16 N_2 + 136 =", S, "is not 2^(17 - sigma)";
    return 17 - e, count;
end function;




// =======================================================================================
// Part 3.  alvaros_experimental_code/artin_alt_cohomology.m
// =======================================================================================

// artin_alt_cohomology.m
//
// The Artin invariant of a supersingular elliptic K3 surface over F_2 from cohomology, with no
// search for sections.  It defines
//
//     ArtinInvariantCohomology(E, P2)
//
// and helper functions whose names start with Coh.  It loads nothing and prints nothing.  It
// calls PolynomialModel, FibreRootCounts, SupersingularFrobeniusOrder and ThetaAdmissibleSigmas
// of artin_invariants_paste.m, which must be defined before this file is loaded.
//
// ---------------------------------------------------------------------------------------
// The method
// ---------------------------------------------------------------------------------------
//
// (1) Criterion (proved; see the report).  Let H = H^2_dR(X), with its Hodge filtration
//     F^2 < F^1 < H, its conjugate filtration G_0 < G_1 < H and the inverse Cartier map
//     phi : F^1/F^2 -> G_1/G_0.  Put V_1 = G_0 = Frobenius(H^2(X, O)) and
//     V_(j+1) = G_0 + phi(V_j mod F^2).  For a supersingular K3 surface V_j is in F^1 for all j,
//     dim V_j = min(j, sigma), and the chain stops growing exactly at j = sigma.  So
//         sigma = dim of the span of v_0, phi(v_0), phi^2(v_0), ...,   v_0 = Frobenius(f),
//     where f spans H^2(X, O).
//
// (2) The chain on P^1 (CohChainLength).  For a1 = 1, a2 = 0 the relative de Rham cohomology has
//     the basis omega = dx/(x + a3), u = a3 omega + x omega, with
//         nabla(u) = 0,   nabla(omega) = (Delta'/Delta) u dt,   Delta = a6 + a3 a4 + a4^2 + a3^4 + a3^3,
//     Frobenius(u) = u, and the chain lives in the first hypercohomology of the complex
//     V^flat -> V^sharp (x) Omega^1 on P^1 (the reduction mod 2 of the intersection complex of
//     the Gauss-Manin crystal).  The classes of F^1 are represented by 1-forms (A omega + B u) dt
//     and phi((A omega + B u) dt) = C^(-1)(B dt) u.  The local lattices are
//         good fibre                 V^flat = V^sharp = < omega, x omega >
//         I_n, n odd                 the u-component may have a simple pole
//         I_n, n even                one more class per fibre (the mod 2 trace of the root
//                                    Theta_1 + Theta_3 + ...), with nabla(alpha omega) = alpha(v)
//         IV, IV* (tame, f = 2)      V^flat = < s omega, (x - x0) omega >,
//                                    V^sharp = < omega, (x - x0) omega / s >, with s a local
//                                    parameter and x0 the x-coordinate of the singular point of
//                                    the Weierstrass fibre.
//     All of it is linear algebra over F_2 with polynomials of degree < 64.
//
// Scope of (2): a1 = 1, a2 = 0 and the fibre at t = infinity (the only zero of a1) good, IV or IV*.
// Then every other singular fibre is multiplicative.  For the other surfaces (a1 = 0, or a wild
// additive fibre at infinity: II, III, I_n^*, III^*, II^*) the local lattices are not known and
// the function returns a range.
//
// Status of (2): the lattices at the fibres I_n with n even, IV and IV^* are derived by analogy
// (reduction mod 2 of the integral intersection complex; Deligne lattice of a tame connection),
// not proved.  Tested in JavaScript: it gives the known sigma on all 31 surfaces of the 56
// test surfaces that are in its scope, and on all 2974 supersingular surfaces of census.csv in
// its scope the result satisfies every check below and lies in the set of (3).
//
// (3) The range (CohModuleSigmas; proved).  A = NS^dual/NS is a cyclic F_2[g]-module, g the
//     Frobenius of F_2 (see the report), with a non-degenerate g-invariant quadratic form of
//     minus type.  So the minimal polynomial Q of g on A has degree 2 sigma, is self-reciprocal,
//     divides the product of the distinct Phi_e mod 2, has an even power of x + 1, and if x + 1
//     does not divide Q then an odd number of self-reciprocal irreducible factors of Q have odd
//     multiplicity.
// ---------------------------------------------------------------------------------------


function CohModuleSigmas(orders)
    // The values of sigma allowed by the structure of the discriminant group as a Frobenius module.
    //   Input:  orders, the sequence of the orders e of the cyclotomic factors Phi_e of P_2(t/2),
    //           with multiplicity (second value of SupersingularFrobeniusOrder)
    //   Output: the sorted sequence of the sigma in [1..10] such that 2 sigma is the degree of a
    //           polynomial Q over F_2 with: Q = prod pi^(k_pi) over the irreducible factors pi of
    //           the Phi_e' mod 2 (e' the odd parts of the orders); k_pi <= kappa(e'), the sum of
    //           EulerPhi(2^a) over the distinct orders 2^a e'; k_pi equal for pi and its
    //           reciprocal; k_(x+1) even; and, if k_(x+1) = 0, an odd number of self-reciprocal pi
    //           with k_pi odd.
    error if &+[ Integers() | EulerPhi(e) : e in orders ] ne 22,
        "CohModuleSigmas: the orders must account for the 22 eigenvalues of a K3 surface";
    distinct := Sort(SetToSequence(SequenceToSet(orders)));
    kappa := AssociativeArray(Integers());
    for e in distinct do
        a := Valuation(e, 2);
        odd := e div 2^a;
        if not IsDefined(kappa, odd) then kappa[odd] := 0; end if;
        kappa[odd] +:= EulerPhi(2^a);
    end for;
    // A state is the integer d + 100*parity + 1000*z: d the degree so far, parity the number mod 2
    // of self-reciprocal factors with odd multiplicity, z = 1 if the multiplicity of x + 1 is 0.
    k1max := IsDefined(kappa, 1) select kappa[1] else 0;
    states := { Integers() | k1 + (k1 eq 0 select 1000 else 0) : k1 in [0..k1max by 2] };
    for odd in Sort(SetToSequence(Keys(kappa))) do
        if odd eq 1 then continue; end if;
        f := Modorder(2, odd);                            // the degree of the irreducible factors
        n := EulerPhi(odd) div f;                         // their number
        selfrec := IsEven(f) and Modexp(2, f div 2, odd) eq odd - 1;
        units := selfrec select n else n div 2;           // factors, or pairs of reciprocal factors
        weight := selfrec select f else 2*f;
        for i in [1..units] do
            next := { Integers() | };
            for s in states do
                d := s mod 100;
                parity := (s div 100) mod 10;
                z := s div 1000;
                for k in [0..kappa[odd]] do
                    d2 := d + weight*k;
                    if d2 le 20 then
                        p2 := selfrec select (parity + k) mod 2 else parity;
                        Include(~next, d2 + 100*p2 + 1000*z);
                    end if;
                end for;
            end for;
            states := next;
        end for;
    end for;
    out := { Integers() | };
    for s in states do
        d := s mod 100;
        parity := (s div 100) mod 10;
        z := s div 1000;
        if d ge 2 and IsEven(d) and not (z eq 1 and parity eq 0) then Include(~out, d div 2); end if;
    end for;
    return Sort(SetToSequence(out));
end function;


function CohHighPart(g, a)
    // The terms of high degree of a polynomial.
    //   Input:  g, a univariate polynomial; a, an integer
    //   Output: the sum of the terms of g of degree > a (g itself if a < 0)
    if a lt 0 then return g; end if;
    return g - (g mod Parent(g).1^(a + 1));
end function;


function CohRow(NA, NB, c, nA, nB, nC)
    // The coefficient vector of a class of the chain.
    //   Input:  NA, NB, c, polynomials over F_2 of degrees < nA, < nB, < nC
    //   Output: the sequence of their coefficients, nA + nB + nC elements of F_2
    return [ Coefficient(NA, i) : i in [0..nA - 1] ] cat [ Coefficient(NB, i) : i in [0..nB - 1] ]
           cat [ Coefficient(c, i) : i in [0..nC - 1] ];
end function;


function CohKodairaAtInfinity(E, LI)
    // The Kodaira type of the fibre at t = infinity.
    //   Input:  E, an elliptic curve over F_2(t); LI, LocalInformation(E)
    //   Output: the Kodaira symbol as a string; "I0" if infinity is not in LI
    T := BaseRing(E).1;
    for I in LI do
        Pl := I[1];
        FP := FunctionField(Pl);
        if Valuation(FP ! T, Pl) lt 0 then return Sprint(I[5]); end if;
    end for;
    return "I0";
end function;


function CohChainLength(a3, a4, a6, kodairaInf)
    // The length of the chain v_0, phi(v_0), phi^2(v_0), ... for the surface
    // y^2 + xy + a3 y = x^3 + a4 x + a6.
    //   Input:  a3, a4, a6, polynomials in t over F_2 of degrees <= 6, 8, 12 (a census model with
    //           a1 = 1, a2 = 0, minimal at every place, of a supersingular K3 surface);
    //           kodairaInf, the Kodaira symbol of the fibre at t = infinity, as a string
    //   Output: true and sigma if the fibre at infinity is good, IV or IV* and every check passes;
    //           false and 0 otherwise (not in the scope, or a check failed: a representative not
    //           regular at infinity, a class outside F^1, a degree out of range)
    // A class is the triple (NA, NB, c): the 1-form (NA omega + NB u) dt / Po, Po the product of
    // the places with an odd power in Delta, and c mod Pe (Pe the product of the others) for the
    // classes of the fibres I_n with n even.
    R := Parent(a3);
    error if #BaseRing(R) ne 2 or Degree(a3) gt 6 or Degree(a4) gt 8 or Degree(a6) gt 12,
        "CohChainLength: needs a model over F_2 with deg a_i <= 2i";
    t := R.1;
    Delta := a6 + a3*a4 + a4^2 + a3^4 + a3^3;
    if Delta eq 0 then return false, 0; end if;

    // The lattices at infinity, diagonal in the basis omega, u + p omega:
    // V^flat = < t^a omega, t^-2 (u + p omega) >, V^sharp = < t^2 omega, t^-b2 (u + p omega) >.
    if kodairaInf eq "I0" then
        if Degree(Delta) ne 24 or Degree(a3) ne 6 then return false, 0; end if;
        p := a3;
        a := 2;
        b2 := 2;
    elif kodairaInf in ["IV", "IV*"] then
        p := a3 + Coefficient(a4, 8)*t^4;                 // x0 = a4(infinity), a square root in F_2
        a := 1;
        b2 := 1;
    else
        return false, 0;
    end if;

    Po := R ! 1;
    Pe := R ! 1;
    for fac in Factorization(Delta) do
        if IsOdd(fac[2]) then Po *:= fac[1]; else Pe *:= fac[1]; end if;
    end for;
    Kn, rr := Quotrem(Po*Derivative(Delta), Delta);       // Delta'/Delta = Kn/Po
    if rr ne 0 then return false, 0; end if;
    dPo := Derivative(Po);
    dinv := R ! 0;
    if Degree(Po) gt 0 then
        g, dinv := XGCD(dPo, Po);
        if g ne 1 then return false, 0; end if;
    end if;
    m0 := Max(b2 + 2, Degree(p));

    nA := 64;
    nB := 64;
    nC := Max(Degree(Pe), 1);
    ncols := nA + nB + nC;

    // The coboundaries nabla(alpha omega), alpha of degree <= a.
    rows := [];
    for i in [0..a] do
        al := t^i;
        Append(~rows, CohRow(Derivative(al)*Po, al*Kn, al mod Pe, nA, nB, nC));
    end for;
    rk := Rank(Matrix(GF(2), #rows, ncols, &cat rows));

    // v_0 = Frobenius(f) = nabla(P0 omega), P0 the terms of degree > a of p/t^2.
    P0 := CohHighPart(p div t^2, a);
    NA := Derivative(P0)*Po;
    NB := P0*Kn;
    c := P0 mod Pe;
    sigma := 0;
    while true do
        if Degree(NA) ge nA or Degree(NB) ge nB then return false, 0; end if;
        // The representative must be regular at infinity.
        if NB ne 0 and Degree(NB) - Degree(Po) gt -b2 - 2 then return false, 0; end if;
        AB := NA + NB*p;
        if AB ne 0 and Degree(AB) - Degree(Po) gt 0 then return false, 0; end if;

        Append(~rows, CohRow(NA, NB, c, nA, nB, nC));
        newrk := Rank(Matrix(GF(2), #rows, ncols, &cat rows));
        if newrk eq rk then break; end if;
        rk := newrk;
        sigma +:= 1;
        if sigma gt 10 then return false, 0; end if;

        // phi: B dt -> C^(-1)(B dt) = (B^2 t + h') dt, h = H/Po the function with simple poles
        // that makes the poles of B^2 t + h' simple; then the part at infinity is moved to the
        // affine line, which adds nabla(corr omega).
        corr := R ! 0;
        if Degree(Po) gt 0 then
            H := (NB^2*t*dinv) mod Po;
            Q, rr := Quotrem(NB^2*t + Derivative(H)*Po + H*dPo, Po);
            if rr ne 0 then return false, 0; end if;
            for j in [1..m0 - 2 by 2] do
                if Coefficient((H*t^j) div Po, 0) ne 0 then       // the coefficient of t^-j of h
                    if j lt 2 then return false, 0; end if;       // the class would leave F^1
                    corr +:= CohHighPart(p div t^j, a);
                end if;
            end for;
        else
            if NB ne 0 then return false, 0; end if;
            Q := R ! 0;
        end if;
        NA := Derivative(corr)*Po;
        NB := Q + corr*Kn;
        c := (c^2 + corr) mod Pe;
    end while;
    return true, sigma;
end function;


function ArtinInvariantCohomology(E, P2 : UseChain := true)
    // The Artin invariant of a supersingular census surface from cohomology, without sections.
    //   Input:  E, an elliptic curve over F_2(t) as CurveFromKey returns it (polynomial a_i,
    //           deg a_i <= 2i, minimal at every place) of a supersingular K3 surface; P2, its
    //           census string; UseChain, if false only the proved range (3) is returned
    //   Output: a sequence of integers, the possible values of sigma.
    //           [sigma] if a1 = 1, a2 = 0 and the fibre at infinity is good, IV or IV* (the chain
    //           of CohChainLength; not fully proved, see the top of the file).  Otherwise the
    //           values allowed by CohModuleSigmas and by ThetaAdmissibleSigmas.
    //   It stops with an error if P2 is not supersingular.
    error if #BaseRing(BaseRing(E)) ne 2, "ArtinInvariantCohomology: E must be over F_2(t)";
    m, orders := SupersingularFrobeniusOrder(P2);
    error if m eq 0, "ArtinInvariantCohomology: P2 is not supersingular";

    LI := LocalInformation(E);
    n2s := [ Integers() | ];
    n4R := 0;
    for I in LI do
        n2, n4 := FibreRootCounts(Sprint(I[5]));
        for j in [1..Degree(I[1])] do
            Append(~n2s, n2);
            n4R +:= n4;
        end for;
    end for;
    N2 := &+([ 0 ] cat n2s);
    n4R +:= (N2^2 - &+([ 0 ] cat [ n^2 : n in n2s ])) div 2;
    theta := ThetaAdmissibleSigmas(N2, n4R);
    cands := [ s : s in CohModuleSigmas(orders) | s in theta ];

    if UseChain then
        polys := PolynomialModel(E);
        if polys[1] eq 1 and polys[2] eq 0 then
            ok, sigma := CohChainLength(polys[3], polys[4], polys[5], CohKodairaAtInfinity(E, LI));
            if ok and sigma in cands then return [ sigma ]; end if;
        end if;
    end if;
    return cands;
end function;


// =======================================================================================
// Part 4.  Functions of the run (from alvaros_experimental_code/run_census_artin.m)
// =======================================================================================

function CensusCurveFromKey(key)
    // The census model of an orbit key, as FibrationFromKeyF2 reads it, with s = 1 and t = T.
    //   Input:  key, an integer in [0, 2^32)
    //   Output: the elliptic curve [a1, 0, a3, a4, a6] over F_2(T); the coefficient of T^i in the
    //           form of degree d with mask n is the bit (n div 2^(d - i)) mod 2
    error if Type(key) ne RngIntElt or key lt 0 or key ge 2^32,
        "CensusCurveFromKey: the key must be an integer in [0, 2^32)";
    K := RationalFunctionField(GF(2));
    form := func< n, d | &+[ K | ((n div 2^(d - i)) mod 2)*K.1^i : i in [0..d] ] >;
    return EllipticCurve([ K | form(key div 2^29, 2), 0, form((key div 2^22) mod 2^7, 6),
                               form((key div 2^13) mod 2^9, 8), form(key mod 2^13, 12) ]);
end function;


function CensusThetaSet(E)
    // The values of sigma that the theta series allows for a census surface.
    //   Input:  E, a census model over F_2(t)
    //   Output: ThetaAdmissibleSigmas(N_2, n4R) for the root lattice of its reducible fibres
    error if Characteristic(BaseRing(E)) ne 2, "CensusThetaSet: characteristic 2 only";
    error if &+[ Integers() | Degree(I[1])*I[2] : I in LocalInformation(E) ] ne 24,
        "CensusThetaSet: not a K3 surface (the Euler number is not 24)";
    n2s := [ Integers() | ];
    n4R := 0;
    for I in LocalInformation(E) do
        n2, n4 := FibreRootCounts(Sprint(I[5]));
        for j in [1..Degree(I[1])] do
            Append(~n2s, n2);
            n4R +:= n4;
        end for;
    end for;
    N2 := &+([ 0 ] cat n2s);
    n4R +:= (N2^2 - &+([ 0 ] cat [ n^2 : n in n2s ])) div 2;
    return ThetaAdmissibleSigmas(N2, n4R);
end function;




// =======================================================================================
// Part 5.  Options and the check that the input can be read
// =======================================================================================

// Options: on the command line as name:=value (strings), or assigned in the session (integers).
AsInteger := func< x | Type(x) eq MonStgElt select StringToInteger(x) else x >;
first := assigned first select AsInteger(first) else 1;
last := assigned last select AsInteger(last) else 10^9;
chain := assigned chain select AsInteger(chain) eq 1 else true;
if not assigned infile then infile := "alvaros_experimental_code/supersingular_rows.csv"; end if;
if not assigned outfile then outfile := "alvaros_experimental_code/artin_census.csv"; end if;
if not assigned errfile then errfile := "alvaros_experimental_code/artin_census_errors.csv"; end if;
needed := [ infile ];
// Stop early, with one message, if an input file cannot be read.
readable := true;
for name in needed do
    try
        G := Open(name, "r");
        delete G;
    catch e
        readable := false;
        printf "Cannot read %o.  Start Magma in the repository root (cd into the git clone first), or give the file names with full paths.  Nothing was run.\n", name;
    end try;
end for;


// =======================================================================================
// Part 6.  The run
// =======================================================================================

if readable then
header := "key,m,sigma,sections,bound,chain,check,seconds";

// Keys already done, if the output file exists.
done := { Integers() | };
try
    G := Open(outfile, "r");
    line := Gets(G);
    while not IsEof(line) do
        if #line gt 0 and line ne header then Include(~done, StringToInteger(Split(line, ",")[1])); end if;
        line := Gets(G);
    end while;
    delete G;
catch e
    done := { Integers() | };
end try;
fresh := #done eq 0;
F := Open(outfile, "a");
if fresh then Puts(F, header); end if;
Ferr := Open(errfile, "a");

I := Open(infile, "r");
_ := Gets(I);                                                      // the header
row := 0;
count := 0;
failed := 0;
flagged := 0;
start := Cputime();
line := Gets(I);
while not IsEof(line) and row lt last do
    row +:= 1;
    if row lt first or #line eq 0 then line := Gets(I); continue; end if;
    c := Split(line, ",");
    key := StringToInteger(c[1]);
    if key in done then line := Gets(I); continue; end if;
    P2 := c[2];
    try
        E := CensusCurveFromKey(key);
        m, orders := SupersingularFrobeniusOrder(P2);
        error if m eq 0, "P2 is not supersingular";
        clock := Cputime();
        sigma, sections := SupersingularArtinInvariantByVariety(E, m);
        seconds := Cputime(clock);
        B := LevelUpperBound(m, orders);
        problems := [ ];
        if sigma gt B then Append(~problems, "sigma>B"); end if;
        if sigma notin CensusThetaSet(E) then Append(~problems, "theta"); end if;
        chainvalue := "";
        if chain then
            cands := ArtinInvariantCohomology(E, P2);
            if #cands eq 1 then
                chainvalue := Sprint(cands[1]);
                if cands[1] ne sigma then Append(~problems, "chain"); end if;
            elif sigma notin cands then
                Append(~problems, "chain");
            end if;
        end if;
        if #problems gt 0 then flagged +:= 1; end if;
        Puts(F, Join([ Sprint(key), Sprint(m), Sprint(sigma), Sprint(sections), Sprint(B), chainvalue,
                       #problems eq 0 select "ok" else Join(problems, " "), Sprint(RealField(4) ! seconds) ], ","));
        Flush(F);
    catch e
        Puts(Ferr, Sprint(row) cat "," cat Sprint(key) cat "," cat Join(Split(Join(Split(Sprint(e`Object), "\n"), " "), ","), ";"));
        Flush(Ferr);
        failed +:= 1;
    end try;
    count +:= 1;
    if count mod 25 eq 0 then
        printf "row %o: %o surfaces done, %o flagged, %o errors, %o s\n", row, count, flagged, failed, Cputime(start);
    end if;
    line := Gets(I);
end while;
delete F;
delete Ferr;
printf "Done: %o surfaces (rows %o to %o), %o flagged, %o errors in %o, %o s\n", count, first, row, flagged, failed, errfile, Cputime(start);
end if;
