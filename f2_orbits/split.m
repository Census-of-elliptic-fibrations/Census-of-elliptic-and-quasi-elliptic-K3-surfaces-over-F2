// Load the definitions through CensusThetaSet from the uploaded oscar_artin_census.m.
load "work/defs.m";
load "split_count.m";
F:=Open("supersingular_rows.csv","r"); _:=Gets(F);
if not assigned last then last:="7922"; end if;
if not assigned outfile then outfile:="split.csv"; end if;
header:="key,m,sigma,sections,bound,chain,check";
done:={Integers()|};
if assigned resume then
    H:=Open(outfile,"r");
    assert Gets(H) eq header;
    while true do
        row:=Gets(H); if IsEof(row) then break; end if;
        c:=Split(row,",");
        assert c[#c] eq "ok";
        key:=StringToInteger(c[1]); assert key notin done;
        Include(~done,key);
    end while;
    delete H;
    G:=Open(outfile,"a");
else
    G:=Open(outfile,"w"); Puts(G,header);
end if;
k:=0;
for i in [1..StringToInteger(last)] do
    line:=Split(Gets(F),",");
    key:=StringToInteger(line[1]); if key in done then continue; end if; E:=CensusCurveFromKey(key);
    sig,ct:=SplitCount(E);
    if sig eq 0 then continue; end if;
    m,ord:=SupersingularFrobeniusOrder(line[2]);
    B:=LevelUpperBound(m,ord);
    assert sig le B and sig in CensusThetaSet(E);
    alt:=ArtinInvariantCohomology(E,line[2]);
    assert sig in alt;
    Puts(G,Sprintf("%o,%o,%o,%o,%o,%o,ok",key,m,sig,ct,B,#alt eq 1 select Sprint(alt[1]) else ""));
    Flush(G);
    k+:=1;
    if k mod 50 eq 0 then print i,k,Cputime(); end if;
end for;
delete G;
print "DONE",k,Cputime();
