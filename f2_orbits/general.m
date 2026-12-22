// Run from f2_orbits with the definitions from the uploaded Artin script.
load "work/defs.m";
load "matrices.m";
load "general_count.m";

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
