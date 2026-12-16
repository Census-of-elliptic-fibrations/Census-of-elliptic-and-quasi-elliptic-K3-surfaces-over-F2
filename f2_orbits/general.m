// Run from f2_orbits with the definitions from the uploaded Artin script.
load "work/defs.m";
load "matrices.m";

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

function ComputeRow(key,P2,offset)
    SetSeed((key+offset) mod 2^30);
    E:=CensusCurveFromKey(key);
    m,ord:=SupersingularFrobeniusOrder(P2);
    assert m gt 0;
    sig,ct,len,norb,wt:=GeneralCount(E,m);
    B:=LevelUpperBound(m,ord);
    assert sig le B and sig in CensusThetaSet(E);
    alt:=ArtinInvariantCohomology(E,P2);
    assert sig in alt;
    return Sprintf("%o,%o,%o,%o,%o,%o,ok,%o,%o,%o",key,m,sig,ct,B,#alt eq 1 select Sprint(alt[1]) else "",len,norb,wt);
end function;

if not assigned infile then infile:="work/test.in"; end if;
if not assigned outfile then outfile:="work/test.csv"; end if;
F:=Open(infile,"r"); G:=Open(outfile,"a");
offset:=assigned offset select StringToInteger(offset) else 0;
k:=0;
while true do
    line:=Gets(F); if IsEof(line) then break; end if;
    cols:=Split(line,","); key:=StringToInteger(cols[1]);
    clock:=Cputime();
    try
        row:=ComputeRow(key,cols[2],offset);
        Puts(G,row); Flush(G); k+:=1;
        printf "%o %o s\n",row,Cputime(clock);
    catch e
        print "FAIL",key,e;
    end try;
end while;
delete G;
print "DONE",k,Cputime();
