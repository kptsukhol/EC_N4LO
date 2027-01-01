# Parity-even charge moment at order a³ ε

Let F = CF, A = CA, f = TF nf, a = αs/(4π), μ = Q and d = 4 − 2ε.
Use the massless flavor-changing vector current and divide by the net
charge of the primary pair. Bₙ denotes the bare longitudinal charge cut
at order n divided by the full d-dimensional Born rate. It includes
the MS-bar measure factors. Lₙ is coupling-renormalized and R is the
inclusive rate in the same units, with R₀ = 1. The two-particle
longitudinal projection vanishes. Write ℓ = L/R and X = 1 − (3 − 2ε)ℓ.

The JSON records the exact shifts for all six colors and the assembled
slopes for each complete set of bare cuts. At each color add the following to the bare-cut combination.

    X31 = 2 [ε⁰]B₃ − 3 [ε¹]B₃ + X31_offset
    X31_offset = (2 [ε⁰] − 3 [ε¹])(CT₃ + state₃)

The FFf and FAf offsets, with zₖ = ζ(k), are

    FFf   1888/3 − 1334 z₂ − 3616 z₂²/3 + 3136 z₃ + 256 z₂ z₃ + 1408 z₅
    FAf  −388240/9 + 96158 z₂/9 + 12224 z₂²/15 + 5456 z₃ − 1024 z₂ z₃ − 2368 z₅.

The respective counterterm poles are −28/(3ε) and
176/(9ε²) + 8852/(27ε). These are subtraction terms. No bare cut
coefficient is inferred from them. For Fff, using the bare two-bubble
VRR result yields X31 = −455728/81 + 8992 z₂/9 + 256 z₃/3.

## Derivation and checks

The charge data in scripts/lean/n4lo_x40/dis/charge/even_x22/even_x22.json
supply B₁ through ε³ and B₂ through ε². For each color we recombine RR
and RV, check the NNLO counterterm, poles and normalized X₂, and then use

    β₀ = (11 A − 4 f)/3
    β₁ = (34 A² − 20 A f)/3 − 4 F f
    L₂ = B₂ − β₀ B₁/ε
    CT₃ = −2 β₀ B₂/ε + (β₀²/ε² − β₁/(2ε)) B₁
        = −2 β₀ L₂/ε − (β₀²/ε² + β₁/(2ε)) B₁
    state₃ = −ℓ₂ R₁ − B₁ R₂ = −L₂ R₁ + B₁ (R₁² − R₂).

Both equivalent forms agree through ε¹. The coupling factors follow
from substituting a Zₐ in the bare cuts. The rate identity follows by
multiplying ℓ R = L. There is no current renormalization for this vector source.

For the spectral rate, write Aₖ for the polarization coefficient of
exp[(k+1)ε log(μ²/(−q²−i0))]. The local contact term has zero discontinuity.
Dividing by Born gives Dₙ = sin(nπε)/sin(πε). We recover A₁ through ε
from A₀ R₁/D₂, using the explicit real plus virtual R₁ from the NNLO
charge assembly and the Born bubble

    A₀ = 4(1−ε)(1−z₂ ε²/2 + O(ε³)) / [ε(3−2ε)(1−2ε)].

With [A]ⱼ = [εʲ]A, use the finite three-loop MS polarization p₂ and
additive anomalous dimension γ₂ in the normalization of
scripts/lean/n4lo_x31/inputs.py (Baikov et al., arXiv:1206.1284).
The local subtraction and the scale derivative of the renormalized
polarization fix the nonlocal powers as

    A₂ = 2 β₀ [A₁]₋₁/(3ε²) + (γ₂ + 3 β₀ [A₁]₀)/(3ε)
         + p₂ + β₀ [A₁]₁ + O(ε)
    R₂ = (D₃ A₂ − β₀ D₂ A₁/ε)/A₀.

The ε² term of Dₙ matters here. These R₁ and R₂ agree with
results/lean/n4lo_x31/inputs.json. Only the common inclusive rate is
taken across observables. The longitudinal cuts require charge weights.

The stored charge vvr_FFf/series.wl and numeric.wl are hash-checked.
PA + NA + NB + PE reproduces VVR at every power from −6 through 1,
and its sum agrees with the numerical series to better than 10⁻⁴³.
This checks the stored interference without reintegrating it.
For Fff the script starts with the chain's bare cut, checks each
counterterm, renormalized coefficient and X against even_chain.json.
The soft comparison in even_reference.json is read only after forward
assembly and tests X30 alone.

## Replay

With Wolfram 15, set EC_HOME to the checkout (default ~/EC_N4LO).
Without Q31_CUTS the output reports all shifts, the FFf VVR and Fff.
Other colors are reported under pending. To add one or more colors, use

    Q31_CUTS=/path/to/bare_cuts.json WolframKernel -noprompt -script even_x31.wls

The input has the form color → cut → string epsilon power → exact
coefficient. Supply every power from the lowest retained pole through
+1 including explicit internal zeros. Use rational arithmetic with *
and ^ or **, z2 through z9, and the ln2, h and g constants of
scripts/lean/n4lo_x31/constants. The output reduces z4, z6, z8 to
powers of z2. All coefficients are stripped of their color monomials.

| Color | Required cuts |
| --- | --- |
| FFF, FFA, FAA | RRR, VRR, VVR, VVsR |
| FFf | RRR, VRR. Stored VVR is added once and checked if supplied. |
| FAf | RRR, VRR, VVR |
| Fff | VRR. The stored chain is always used as a regression. |

For this non-singlet current a bare one-loop three-particle amplitude
has no independent fermion loop, so the one-loop square VVsR vanishes
in all f colors. The Fff chain has only the four-particle cut. These
absent cuts may be supplied explicitly as zero rows. Missing required
cuts, gaps, insufficient depth, residual poles and finite mismatches
stop execution. The [full replay](README.md#replay) checks the
bare input, subtraction and physical matching.
