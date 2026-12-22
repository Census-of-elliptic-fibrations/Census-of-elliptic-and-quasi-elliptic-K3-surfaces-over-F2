// Standard monomial border. Rows act on the right, in increasing grevlex.
function Border(I)
    S:=Generic(I); K:=BaseRing(S); Q:=quo<S|I>;
    error if #K ne 2, "Border: the ideal must be over F_2";
    B:=[S!b:b in MonomialBasis(Q)];
    n:=#B; r:=Rank(S);
    V:=VectorSpace(K,n);
    idx:=AssociativeArray(S); NF:=AssociativeArray(S);
    for l in [1..n] do idx[B[l]]:=l; NF[B[l]]:=V.l; end for;
    for g in GroebnerBasis(I) do
        m:=Monomials(g);
        v:=V!0;
        for j in [2..#m] do v[idx[m[j]]]:=1; end for;
        NF[m[1]]:=v;
    end for;
    M:=[ZeroMatrix(K,n,n):i in [1..r]];
    pos:=AssociativeArray(S);
    for j in [1..n] do
        for i in [1..r] do
            m:=B[j]*S.i;
            if not IsDefined(pos,m) then pos[m]:=[]; end if;
            Append(~pos[m],<j,i>);
        end for;
    end for;
    for m in Sort(Setseq(Keys(pos))) do
        ok,v:=IsDefined(NF,m);
        if not ok then
            found:=false;
            for i in [1..r] do
                if Degree(m,i) eq 0 then continue; end if;
                u:=m div S.i;
                if IsDefined(idx,u) then continue; end if;
                if not IsDefined(NF,u) then continue; end if;
                v:=NF[u]*M[i]; found:=true; break;
            end for;
            assert found;
            NF[m]:=v;
        end if;
        for p in pos[m] do M[p[2]][p[1]]:=v; end for;
    end for;
    // F is squaring. The stabilized image is a copy of the reduced algebra.
    F:=ZeroMatrix(K,n,n); F[1]:=V.1;
    for l in [2..n] do
        i:=pos[B[l]][1][2];
        v:=F[idx[B[l] div S.i]];
        F[l]:=(v*M[i])*M[i];
    end for;
    return M,F;
end function;

function ReducedMultiplication(M,F)
    n:=Nrows(F); k:=BaseRing(F);
    error if #k ne 2, "ReducedMultiplication: only over F_2";
    while Rank(F) ne Rank(F^2) do F:=F^2; end while;
    if Rank(F) eq n then return M; end if;
    // ker(F) is the nilradical. Use the nonpivot monomials as quotient basis.
    N:=EchelonForm(BasisMatrix(NullSpace(F)));
    piv:=[PivotColumn(N,i):i in [1..Nrows(N)]];
    keep:=Sort(Setseq({1..n} diff Seqset(piv)));
    A:=ColumnSubmatrix(N,keep);
    return [Submatrix(X,keep,keep)+Submatrix(X,keep,piv)*A:X in M];
end function;

// Decompose a product of finite fields. An element acting with a simple
// irreducible factor p singles out a copy of F2[z]/p. The first row of
// each multiplication matrix in its companion basis gives that coordinate.
function Orbits(M,depth)
    k:=BaseRing(M[1]); n:=Nrows(M[1]);
    error if #M ne 12, "Orbits: expects 12 multiplication matrices (K3 model, sections with (P.O) = 0)";
    error if depth gt 60, "failed to separate the factors";
    U:=ZeroMatrix(k,n,n);
    for i in [1..12] do
        if Random(1) eq 1 then U+:=M[i]; end if;
    end for;
    if depth ge 1 then
        // Use a polynomial in the generators to split repeated factors.
        for i in [1..Min(12,depth+1)] do
            W:=ZeroMatrix(k,n,n);
            for j in [1..12] do if Random(1) eq 1 then W+:=M[j]; end if; end for;
            U:=U*W+M[Random(1,12)];
        end for;
    end if;
    C,T,blocks:=PrimaryRationalForm(U);
    assert forall{b:b in blocks|b[2] eq 1};
    inv:=T^-1;
    pos:=AssociativeArray(Parent(blocks[1][1]));
    a:=1;
    for b in blocks do
        p:=b[1]; d:=Degree(p);
        if not IsDefined(pos,p) then pos[p]:=[]; end if;
        pos[p] cat:= [a..a+d-1]; a+:=d;
    end for;
    result:=[* *];
    for p in Keys(pos) do
        d:=Degree(p); ind:=pos[p];
        if #ind eq d then
            v:=T[ind[1]];
            W:=Matrix([v*X:X in M])*ColumnSubmatrix(inv,ind);
            L:=ext<k|p>;
            pt:=[L!Eltseq(W[i]):i in [1..12]];
            Append(~result,pt);
        else
            B:=RowSubmatrix(T,ind); D:=ColumnSubmatrix(inv,ind);
            subM:=[B*X*D:X in M];
            result cat:= $$ (subM,depth+1);
        end if;
    end for;
    return result;
end function;
