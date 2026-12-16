load "automorphism_groups.m";
load "../k3_minimality_f2.m";
R<s,t> := PolynomialRing(GF(2),2);
F := Open("work/excluded","r");
n := 0;
while true do
    l := Gets(F); if IsEof(l) then break; end if;
    E := FibrationFromKeyF2(R,StringToInteger(l));
    assert FibrationDiscriminantF2(E) ne 0 and not IsEverywhereMinimalF2(E);
    n +:= 1;
end while;
assert n eq 4134;
print "All extra elliptic keys are nonminimal.";
F := Open("candidates.csv","r"); _ := Gets(F);
G := Open("../quasi-elliptic.txt","r");
for i in [1..720] do
    l := Gets(G);
    a := eval l;
    b := FibrationFromKeyF2(R,StringToInteger(Split(Gets(F),",")[1]));
    assert [R|c:c in a] eq b;
end for;
assert IsEof(Gets(F)) and IsEof(Gets(G));
print "All 720 quasi candidates in order.";
