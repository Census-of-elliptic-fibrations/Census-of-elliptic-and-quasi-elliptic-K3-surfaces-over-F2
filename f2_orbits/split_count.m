// split_count.m
//
// The single-place method for the Artin invariant (definitions only; split.m is the run).
// Load after the definitions of oscar_artin_census.m (work/defs.m), as split.m and
// artin_invariant.m do.
//
// Len(I)
//   Input:  I, an ideal of a polynomial ring over F_2 that is zero-dimensional or the whole ring
//   Output: the dimension of the quotient by I over F_2 (0 when 1 is in I)
// Part(I, conditions)
//   Input:  I, as above; conditions, a sequence of polynomials of the same ring
//   Output: the length of the part of V(I) supported where the conditions vanish, and the
//           ideal I + (conditions)
// SplitCount(E)
//   Input:  E, a census model over F_2(t) (from CensusCurveFromKey) of a supersingular K3
//           surface
//   Output: sigma and the number of sections with (P.O) = 0 over the algebraic closure; or
//           0, 0 when the method does not apply.  It applies when every singular fibre is
//           I1, II or II*, except for at most one fibre, at a rational place, of type In,
//           III, IV, I0* or IV*.

function Len(I)
    return 1 in I select 0 else QuotientDimension(I);
end function;
function Part(I,conditions)
    // At a point where the ideal J vanishes, its powers eventually vanish
    // scheme-theoretically. Equality at two successive powers suffices.
    S:=Generic(I);
    J:=ideal<S|conditions>;
    L:=I+J; K:=L; v:=Len(K);
    for j in [2..50] do
        K:=I+K*J;
        u:=Len(K);
        if u eq v then return v,L; end if;
        v:=u;
    end for;
    error "length did not stabilize";
end function;
function SplitCount(E)
    error if #BaseRing(BaseRing(E)) ne 2, "SplitCount: E must be over F_2(t)";
    chkA,chkW:=PolynomialModel(E);
    error if chkW ne 2 or chkA[2] ne 0, "SplitCount: needs deg a_i <= 2i (K3) and a2 = 0";
    n2:=0; n4:=0; place:=0;
    for l in LocalInformation(E) do
        code:=Sprint(l[5]);
        r,q:=FibreRootCounts(code);
        deg:=Degree(l[1]);
        for i in [1..deg] do n4+:=q+n2*r; n2+:=r; end for;
        if code in ["I1","II","II*"] then continue; end if;
        if place ne 0 or deg ne 1 then return 0,0; end if;
        place:=1; ks:=code; pl:=l[1];
        if code[#code] eq "*" and code notin ["I0*","IV*"] then return 0,0; end if;
    end for;
    I:=SectionIdeal(E,0,PolynomialRing(GF(2))!1);
    if place eq 0 then
        count:=Len(I); weighted:=count;
    else
        T:=BaseRing(E).1; FP:=FunctionField(pl);
        inf:=Valuation(FP!T,pl) lt 0;
        c:=inf select 0 else (Valuation(FP!T,pl) gt 0 select 0 else 1);
        U<t>:=PolynomialRing(GF(2));
        loc:=func<f,w|inf select U![Coefficient(f,w-i):i in [0..w]]
                             else Evaluate(f,t+c)>;
        a:=PolynomialModel(E);
        a1:=loc(a[1],2); a3:=loc(a[3],6); a4:=loc(a[4],8); a6:=loc(a[5],12);
        S:=Generic(I); P<z>:=PolynomialRing(S);
        x:=P![S.(inf select 5-i else i+1):i in [0..4]];
        y:=P![S.(inf select 12-i else i+6):i in [0..6]];
        x:=Evaluate(x,z+c); y:=Evaluate(y,z+c);
        if ks in ["III","IV","I0*","IV*"] then
            xc:=U!Coefficient(a4,0); yc:=U!Coefficient(a6,0);
            assert Coefficient(a1,0) eq 0 and Coefficient(a3,0) eq 0;
            wt:=ks eq "III" select [2] else ks eq "IV" select [3] else ks eq "I0*" select [8] else [27];
        else
            n:=StringToInteger(ks[2..#ks]); d:=n div 2;
            assert Coefficient(a1,0) eq 1;
            inv:=InverseMod(a1,t^d);
            xc:=(a3*inv) mod t^d; yc:=((xc^2+a4)*inv) mod t^d;
            wt:=[Binomial(n,j):j in [1..d]];
        end if;
        weighted:=0; count:=0; mult:=1;
        for j in [1..#wt] do
            h:=Len(I);
            if h eq 0 then break; end if;
            b,J:=Part(I,[Coefficient(x,j-1)+Coefficient(xc,j-1),
                         Coefficient(y,j-1)+Coefficient(yc,j-1)]);
            assert h ge b;
            weighted+:=(h-b)*mult; count+:=h-b;
            mult:=wt[j]; I:=J;
        end for;
        h:=Len(I); weighted+:=h*mult; count+:=h;
    end if;
    pow:=n4+weighted-16*n2+136;
    assert pow in {2^j:j in [7..16]};
    return 17-Valuation(pow,2),count;
end function;
