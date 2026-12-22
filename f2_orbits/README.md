# Automorphisms, marked orbits and Artin invariants

Two computations on the elliptic surfaces of the census, with the code that produced them.

1. **Aut(X, O, F) over F₂** for every census key: the automorphisms of the Weierstrass model that preserve the zero section O and the fibre class F, allowing base change by PGL₂(F₂). These are the substitutions (s, t) → M(s, t), x → x + q, y → y + px + r with q = p² + a₁p.
2. **The Artin invariant σ** of the 7,922 supersingular surfaces, by counting the sections with (P.O) = 0 over the algebraic closure.

The same abstract K3 surface can underlie several rows, so these counts are of marked fibrations. Neither the full automorphism group of the surface nor its orbits on all fibrations are computed here.

## Data

| File | Rows | Columns |
|---|---|---|
| `elliptic.csv.gz` | 1,397,598 | `key`, `aut_order`, `small_group` (the label "order.number"), `name`, `base_image_order` (the order b of the image in PGL₂(F₂)), `aut_over_base` (the kernel, of order a/b), `base_fixed_classes` (6/b), `normalized_orbit` (6144/a), `full_orbit` (196608/a) |
| `combined.csv` | 7,922 | `key`, `m` (the order of Frobenius on NS(X̄)), `sigma`, `sections`, `bound`, `chain`, `check` |
| `split.csv` | 2,480 | the same, for the keys settled by the single-place method |
| `general.csv` | 5,442 | the same, plus `length` (the dimension of the section algebra), `orbits` (its number of field factors) and `weight` (the weighted section count) |

`combined.csv` is the union of the other two; the two methods cover disjoint sets of keys.

## Code

| File | What it does |
|---|---|
| `automorphism_groups.m` | the automorphism group of one model, as 11 × 11 matrices over F₂, with its small group label |
| `run.m`, `run.sh` | runs it over the 88 prefixes (a₁, a₃), in parallel, and concatenates the output |
| `join.py` | builds `supersingular_rows.csv` and `elliptic.csv.gz` from `../census.csv.zip`, whose SHA-256 it pins, and checks that every key occurs once |
| `verify.m` | checks that the keys left out of `elliptic.csv.gz` are not everywhere minimal |
| `artin_invariant.m` | `ArtinInvariant(E, P2)`: σ of one supersingular surface and its number of sections with (P.O) = 0, by the single-place method when it applies and the section algebra otherwise; definitions only, for interactive use |
| `split_count.m`, `general_count.m` | the definitions of the two methods (`SplitCount`, `GeneralCount`), loaded by the run scripts below and by `artin_invariant.m` |
| `split.m`, `split.sh` | σ by the single-place method: only I₁, II or II\* fibres, plus at most one rational fibre of type Iₙ, III, IV, I₀\* or IV\* |
| `general.m`, `matrices.m`, `matrix_run.py` | σ for the remaining keys, by removing multiplicities in the section algebra with Frobenius; no restriction on the fibres |
| `crosscheck.sh`, `regression.sh` | both methods against the unmodified variety count of `oscar_artin_census.m` |
| `compare.py` | joins the results and writes `combined.csv` |
| `oscar_artin_census.m` | the original count of σ over F₂^m, used by the two methods for their shared definitions and as the reference |

## Reproducing

Run from inside this folder, with Magma 2.29-10 and Python 3.

```
bash run.sh
python3 join.py ../census.csv.zip
magma -b verify.m </dev/null
bash split.sh
bash regression.sh
python3 matrix_run.py --pilot --workers 2
bash crosscheck.sh
python3 matrix_run.py --workers 4
python3 compare.py
```

`compare.py` also compares with an independent run in a sibling folder `../../census_f2/out`, which is not part of this repository; without it the comparison step is skipped.

## Checks

- Every one of the 1,402,452 stabiliser orders agrees with the linear system for r. Each automorphism was substituted into its model for every element on prefixes 1 and 2, and on one model in a thousand elsewhere.
- Every published key occurs exactly once, and the 4,134 keys left out were confirmed not to be everywhere minimal.
- All 7,922 input keys occur exactly once in `combined.csv`, every internal check passed, and every σ is within its own bound.
- The 35 keys that the original variety count had also finished agree.
- All 56 σ computed earlier by the original method agree (17 of them from `split.csv`, 39 from `general.csv`).
- The key set of `elliptic.csv.gz` is exactly that of the census, and the key set of `combined.csv` is exactly the set of census rows with ρ(X̄) = 22.

## Not included

The quasi-elliptic automorphism and Artin data, and the extension of the section count to odd primes, are left for the quasi-elliptic part of the census.
