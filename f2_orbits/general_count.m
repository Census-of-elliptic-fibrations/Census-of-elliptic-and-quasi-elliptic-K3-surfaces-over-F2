// general_count.m
//
// The section algebra method for the Artin invariant (definitions only; general.m is the
// run).  Load after the definitions of oscar_artin_census.m (work/defs.m) and matrices.m,
// as general.m and artin_invariant.m do.
//
// PlacesAndRoots(E)
//   Input:  E, a census model over F_2(t)
//   Output: the list of <Kodaira type, f> for the fibres other than I1, II and II*, with f
//           the irreducible polynomial of the place (0 for infinity); N_2; n_4(R)
// Weight(A, bad, pt)
//   Input:  A, the model [a1, a2, a3, a4, a6] as polynomials in t, with a2 = 0; bad, the
//           first output of PlacesAndRoots; pt, the 12 coefficients of a section (x, y) with
//           (P.O) = 0 over a finite field
//   Output: m(P), the number of vectors of norm 4 of the frame in the coset of the section
// GeneralCount(E, m)
//   Input:  E, a census model over F_2(t) of a supersingular K3 surface; m, the order of
//           Frobenius on NS (from SupersingularFrobeniusOrder), used only as a check
//   Output: sigma; the number of sections with (P.O) = 0 over the algebraic closure; the
//           dimension of the section algebra; its number of field factors; the weighted
//           count.  It uses random elements (Orbits), so set the seed for a repeatable run.

function PlacesAndRoots(E)
    bad:=[* *]; n2:=0; n4:=0;
    A:=PolynomialModel(E); R:=Parent(A[1]);
    for l in LocalInformation(E) do
        code:=Sprint(l[5]); deg:=Degree(l[1]);
        r,q:=FibreRootCounts(code);
        for i in [1..deg] do n4+:=q+n2*r; n2+:=r; end for;
        if code in ["I1","II","II*","I0"] then continue; end if;
        pl:=l[1]; FP:=FunctionField(pl);
        inf:=Valuation(FP!BaseRing(E).1,pl) lt 0;
        f:=inf select R!0 else R!UniformizingElement(pl);
        assert inf or (Degree(f) eq deg and IsIrreducible(f));
        Append(~bad,<code,f>);
    end for;
    return bad,n2,n4;
end function;

// SectionWeight of the uploaded script evaluated in the orbit's own field.
// Local types are geometric. Over a constant extension only the place
// splitting matters. Use f=0 for infinity, in the minimal chart.
function Weight(A,bad,pt)
    L:=Universe(pt); R:=PolynomialRing(L);
    error if Characteristic(L) ne 2 or #pt ne 12 or exists{i:i in [1..5]|Degree(A[i]) gt [2,4,6,8,12][i]},
        "Weight: needs characteristic 2, deg a_i <= 2i and the 12 coefficients of a section";
    a1,a2,a3,a4,a6:=Explode([R!g:g in A]);
    x:=R!pt[1..5]; y:=R!pt[6..12];
    assert a2 eq 0 and y^2+a1*x*y+a3*y eq x^3+a4*x+a6;
    U:=x^2+a4+a1*y; V:=a1*x+a3;
    W:=x^4+a1^2*x^3+a1*a3*x^2+a3^2*x+a1^2*a6+a1*a3*a4+a4^2;
    weight:=1;
    for b in bad do
        ks:=b[1]; f:=R!b[2];
        if f eq 0 then factors:=[<R!0,1>];
        else
            if GCD(f,GCD(U,V)) eq 1 then continue; end if;
            factors:=Factorization(f);
        end if;
        for pair in factors do
            h:=pair[1];
            val:=func<g,w|g eq 0 select 10^9 else h eq 0 select w-Degree(g) else Valuation(g,h)>;
            v:=val(V,6);
            if v eq 0 or val(U,8) eq 0 then continue; end if;
            if ks[#ks] ne "*" and ks notin ["III","IV"] then
                N:=StringToInteger(ks[2..#ks]);
                assert IsEven(N) or v le N div 2;
                mult:=Binomial(N,Min(v,N div 2));
            else
                c:=Min(2*v/3,val(W,16)/4);
                case ks:
                when "III": assert c eq 1/2; mult:=2;
                when "IV": assert c eq 2/3; mult:=3;
                when "IV*": assert c eq 4/3; mult:=27;
                when "III*": assert c eq 3/2; mult:=56;
                else
                    r:=StringToInteger(ks[2..#ks-1])+4;
                    assert c in [1,r/4];
                    mult:=c eq 1 select 2*r else 2^(r-1);
                end case;
            end if;
            weight*:=mult^(h eq 0 select 1 else Degree(h));
        end for;
    end for;
    return weight;
end function;

function GeneralCount(E,m)
    error if #BaseRing(BaseRing(E)) ne 2, "GeneralCount: E must be over F_2(t)";
    chkA,chkW:=PolynomialModel(E);
    error if chkW ne 2 or chkA[2] ne 0, "GeneralCount: needs deg a_i <= 2i (K3) and a2 = 0";
    bad,n2,n4:=PlacesAndRoots(E);
    A:=PolynomialModel(E);
    I:=SectionIdeal(E,0,PolynomialRing(GF(2))!1);
    count:=0; weighted:=0; len:=0; norb:=0;
    if 1 notin I then
        len:=QuotientDimension(I);
        M,F:=Border(I);
        R:=ReducedMultiplication(M,F);
        pts:=Orbits(R,0);
        norb:=#pts;
        for pt in pts do
            d:=Degree(Universe(pt));
            assert m mod d eq 0;
            assert forall{p:p in PrimeDivisors(d)|exists{x:x in pt|x^(2^(d div p)) ne x}};
            count+:=d;
            weighted+:=d*Weight(A,bad,pt);
        end for;
        assert count eq Nrows(R[1]);
    end if;
    pow:=n4+weighted-16*n2+136;
    assert pow in {2^j:j in [7..16]};
    return 17-Valuation(pow,2),count,len,norb,weighted;
end function;
