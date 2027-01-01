# The completed NNNLO CF^3 coefficient

Reviewed snapshot: `9e220ed00927f9499b179eb977e5398fc8a0e136` on
`physics-reset/lean-reproduction`. The last missing chord class,
`F3_J3_P08`, was published in `8c639c155f4dd30d6e7841eedf7d4bf128930773`.
This note completes the numerical-input endpoint of
`docs/NNNLO_CF3_ANALYTIC_CLOSURE.md`. It does not modify a production source,
master integral, solver setting, running job, or another color workstream.

## 1. Results and conventions

Use `a = alpha_s/(4*pi)` and the formal pure-CF variable `t = a CF`.
The Born-normalized critical numerator is

    U_* = C1/C1_free(d_*)
        = 1 - 6 t + 21 t^2 + u3 t^3 + other colors + O(a^4),

    u3 = 639/5 + (8592/5) zeta(3) - 2208 zeta(5)
       = -96.1219009671139773087449373558557789395... .

This is the coefficient of `a^3 CF^3` in the normalized C1 numerator,
not an absolute source-convention-dependent C1 and not CJ.

The independently matched current input is reused:

    V_* = CJ/CJ_free(d_*)
        = 1 + 3 t - (3/2) t^2 - (69/2) t^3 + other colors + O(a^4).

Consequently

    rho3,FFF = [t^3](U_*/V_*)
             = 3/10 + (8592/5) zeta(3) - 2208 zeta(5)
             = -223.6219009671139773087449373558557789395...,

    aE3,FFF = -rho3,FFF/2
            = -3/20 - (4296/5) zeta(3) + 1104 zeta(5)
            = 111.8109504835569886543724686779278894697... .

The complete pure-CF angular series through this order is therefore

    a_E = -1/2 + (9/2) t - (99/4) t^2
          + [-3/20 - (4296/5) zeta(3) + 1104 zeta(5)] t^3
          + other colors + O(a^4).

In the alternative coupling convention alpha_s/pi, the coefficient of
`(alpha_s/pi)^3 CF^3` is

    -3/1280 - (537/40) zeta(3) + (69/4) zeta(5)
    = 1.747046101305577947724569823092623272965... .

Do not multiply a class by another orientation factor or divide the final
answer by another Born coefficient. Both operations were already fixed in
production and in the analytical closure.

## 2. What was summed

There are 105 ordered three-chord parents before the established exclusions,
39 seed orbits, and 30 orbits with retained source support. The 30 completed
classes cover 83 ordered parents with retained sources, 239 source
representatives, and 865 original retained stress placements. The original
1995-slot census contains 210 null current-metric contacts and 920 placements
with an untouched bare Landau one-loop self-energy; these exclusions are
reused, not newly inferred from the final number.

The published non-adjacent class list is:

- J1: P05, P08, P09, P14 (including the stated J7 and within-J1 partners).
- J2: P02, P05, P08, P09 (including the stated J6 and within-J2 partners).
- J3: P05, P08, P10, P11 (including the stated J5 and within-J3 partners).
- J4: P05, P08, P09/P11, P12/P14, P15.

The remaining thirteen ADJACENT classes are all completed calculated zeros,
not missing contributions. Their 47 individually nonzero source values were
integrated and assembled in the production handoff at
`results/lean/soft_nnnlo_batches/ADJACENT/SUMMARY.md`.

For J1/J2/J3 the input below is the published FULL CLASS value, already including
its partners. For J4 P09/P11 and P12/P14 the published representative is multiplied
by two ONCE. Other J4 representatives have no extra partner factor. The original
color trace gives coefficient one for CF^3 in every retained chord class;
classes whose full polynomial also contains CA must still be included.

## 3. Exact batch sums and actual pole cancellation

These rows already include symmetry partners. The ADJACENT rows are separate
from the non-adjacent J1-J4 rows.

| Batch | 1/epsilon coefficient | Finite coefficient |
|---|---:|---|
| J1 (with J7 partners) | -1 | 29/3 |
| J2 (with J6 partners) | -9 | -3127/10 + (2522/5) zeta(3) - 288 zeta(5) |
| J3 (with J5 partners) | -8 | 8476/5 + (49724/15) zeta(3) - (16816/3) zeta(5) |
| J4 | 18 | -37931/30 - (31514/15) zeta(3) + (11056/3) zeta(5) |
| All 13 ADJACENT classes | 0 | 0 |
| Total | **0** | **639/5 + (8592/5) zeta(3) - 2208 zeta(5)** |

No pole was removed by hand. The simple poles give `-1-9-8+18=0`; all
higher negative powers are absent from the summed completed class outputs.
The coefficients of zeta(7), zeta(3)^2 and pi^4 also cancel in the total.
Their cancellation is a result of addition, not a restriction on a source.

The last J3 P08 completion is consequential: its full-class pole is
`-(8/3+4 zeta(3))/epsilon`, opposite to the original J4 P08 seed pole.
It was not determined by imposing that relation.

## 4. From the bare sum to C1 and the observable

Reuse the source-action result in `NNNLO_CF3_ANALYTIC_CLOSURE.md`:
for the COMPLETE projected pure-CF^3 source sum the net additional UV/source
counterterm is zero before epsilon expansion. Individual sources and seeds
are not assigned zero counterterms. The local external-current counterterm
has zero support under the null A1 contraction.

The source-complete hard quadratic response is identified with the soft
coefficient using the established OPE/regions construction. This publication
does not replace that argument with an assertion that every individual soft
region is zero; it does not supply a new graphwise R-star forest table.
The bare total's independently obtained pole cancellation is now available,
which was the missing completion condition in the analytical-closure note.

Beta0 and beta1 contain CA or TF nf. Their critical-curve contributions at
order a^3 have no CF^3 term. Hence the bare finite total above equals u3,FFF^*
in this complete-source construction. The already-derived ratio algebra gives

    rho1,F = -9,
    rho2,FF = 99/2,
    rho3,FFF = u3 - (-69/2) - 3*(99/2) - (-3/2)*(-9)
             = u3 - 255/2.

The detector-return correction

    beta0*x21 + beta1*x11 - beta0^2*x12

also has no CF^3 coefficient. The result for aE3 therefore requires NO new
RR/RV detector moment and does not consume the separately owned detector
workstream. Its general-color dimensional slopes remain distinct inputs.

## 5. External comparison, performed after forward assembly

The forward numerator, ratio and observable were formed from the above class
results before checking the final observable in Riembau and Son,
arXiv:2509.02669v2, Eq. (7). Dividing our a^3 coefficient by 4^3 gives exactly

    -3/1280 - (537/40) zeta(3) + (69/4) zeta(5),

with symbolic difference zero from that equation. This is a final validation,
not an inverse extraction of u3 or a fitted missing class. The independent CJ
input had already been matched from the nonsinglet Adler function (Baikov,
Chetyrkin and Kuhn, arXiv:1001.3606); that existing literature import is not
newly integrated here. Universal propagator master expansions remain reused
inputs from the production FORCER pipeline.

## 6. Reproduction and scope of the present verification

Run

    python scripts/lean/soft_nnnlo_cf3_complete/assemble.py --out NEW/result.json

The frozen `class_inputs.json` contains exact expressions transcribed from the
pinned complete-class STATUS records, their Git blobs, class membership and
coverage. This is deliberately a CLASS-LEVEL assembly input, not a claim that
all raw production files were downloaded and checked again in this session.

The executed calculation binds the unchanged census and catalogue code by
Git blob, rechecks label/color membership without repeating the old momentum
witness campaign, sums all thirty classes with exact arithmetic, checks all
negative powers, and performs the ratio/normalization algebra. In particular,
no absent class is treated as zero and no already-applied partner weight is
repeated. Optional `--check-repo-records` additionally verifies the full record
bytes on an actual checkout; that option was NOT executed in the present
class-excerpt runtime. Large native files, source traces, solver relations and
master evaluations were not rerun.

The publication records a forward completion using accepted production
outputs, not an independent-author rerun of the complete four-loop calculation.
Its scope is the massless nonsinglet CF^3 coefficient under the established
source/soft-extraction conventions. No other NNNLO color is declared complete,
and no new agents or integration jobs are required for this CF^3 assembly.

Primary references:
- https://arxiv.org/html/2509.02669v2 , Eq. (7): final observable comparison.
- https://arxiv.org/html/1001.3606 : independent current normalization already
  matched in the analytical-closure note.
