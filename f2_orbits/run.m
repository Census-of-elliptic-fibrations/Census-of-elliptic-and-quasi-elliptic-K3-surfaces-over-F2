load "automorphism_groups.m";
R<s,t> := PolynomialRing(GF(2),2);
prefixes := FibrationOrbitPrefixesF2(R);
assert #prefixes eq 88;
if not assigned first then first := "1"; end if;
if not assigned last then last := "88"; end if;
if not assigned outfile then outfile := "raw.csv"; end if;
F := Open(outfile,"w");
Puts(F,"key,aut_order,small_group,name,base_image_order,aut_over_base,base_fixed_classes,normalized_orbit,full_orbit");
clock := Cputime();
for i in [StringToInteger(first)..StringToInteger(last)] do
    keys,info,stabs := FibrationFiberOrbitKeysF2(prefixes[i] : GenericSmoothOnly := i ne 1);
    orders,labels,names,base := FibrationAutomorphismGroupsF2(prefixes[i],keys : CheckEvery := i le 2 select 1 else 1000);
    assert orders eq stabs;
    for j in [1..#keys] do
        a := orders[j]; b := base[j];
        assert 6 mod b eq 0 and a mod b eq 0 and 6144 mod a eq 0;
        assert i eq 1 or IsEven(a div b);
        Puts(F,Sprintf("%o,%o,%o,\"%o\",%o,%o,%o,%o,%o",keys[j],a,labels[j],names[j],b,a div b,6 div b,6144 div a,196608 div a));
    end for;
    Flush(F);
    printf "prefix %o, keys %o, cpu %o s\n",i,#keys,Cputime(clock);
end for;
delete F;
print "FINISHED";
