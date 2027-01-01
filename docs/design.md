# A ten-band graphic EQ fitted from its response

The designer has two independent tasks. It constructs one digital bell for a
given peak gain and sample rate, then adjusts all ten gains using errors in the
combined magnitude response. Only the second task sees the slider settings.

## Rate-dependent sections

Work in power ratios. For a boost of `g` dB, set
`p = expm1(g ln(10) / 10)` and `r = expm1(0.30 g ln(10) / 10)`.
The desired power at the center `f0` is `1 + p` and one octave below is `1 + r`.
The lower octave is a useful anchor even for the top band at 44.1 kHz, where
an upper octave does not exist below Nyquist.

An analog bell with frequency ratio `y = f / f0` has power

$$
M(y) = 1 + \frac{p\beta}{(y - 1/y)^2 + \beta},
\qquad \beta = \frac{2.25r}{p-r}.
$$

The factor 2.25 follows from the lower anchor at `y = 1/2`. Evaluate this
curve at Nyquist, `y = fs/(2 f0)`. Define `U = (y - 1/y)^2`,
`alpha = U/(U + beta)` and `n = sqrt(M(y))`. This sets the digital boundary
gain for each section. As sample rate increases, that gain approaches unity.
The fit uses neither a per-rate coefficient table nor the 2019 polynomial.

In the bilinear variable `s = (1 - z^-1)/(1 + z^-1)`, use

$$
H(s) = \frac{ns^2 + bs + u}{s^2 + as + u}.
$$

On the unit circle let `x = tan²(pi f/fs)`, with `x0` at the center and `xl`
at the lower anchor. The denominator power is `L(x) = (u - x)² + a²x` and
the numerator power is `R(x) = (u - nx)² + b²x`. A stationary peak of the
right height follows by requiring a double root at `x0`,

$$
(1+p)L(x)-R(x) = p\alpha(x-x_0)^2.
$$

Matching the constant terms gives `u = x0 sqrt(alpha)`. At the lower anchor
`R(xl) = (1 + r)L(xl)`, so the two positive damping terms follow directly.

$$
P = L(x_l) = \frac{p\alpha}{p-r}(x_l-x_0)^2,
\quad a^2 = \frac{P-(u-x_l)^2}{x_l},
\quad b^2 = \frac{(1+r)P-(u-nx_l)^2}{x_l}.
$$

Expand the polynomials in `z^-1` and normalize by the leading denominator
coefficient. For cuts exchange the polynomials before normalization. Below
`1e-10` dB in absolute gain, use exact identity. Each update rejects invalid
damping terms, internal gains outside ±24 dB and rows failing strict pole
or zero stability checks. The input contract applies to slider gains.

## Feedback

Start with the ten target gains `t` as the section gains `g`, in dB. In one
pass, evaluate the product of the current sections' squared magnitudes at
the ten centers and the active geometric midpoints. Convert each product to
dB. Define `e[i]` as command minus measured gain at a center. At a midpoint
use the arithmetic mean of its adjacent dB commands as the target and call
the resulting error `d[i]`.

```text
weight[i] = 0.30 * max(0, 1 - abs(t[i+1] - t[i]) / 6)
m[i]      = weight[i] * d[i]
g[i]     += 0.37 * (e[i] + m[i-1] + m[i])
```

Missing end terms are zero. All gains change simultaneously. Rebuild the
rows after the eighteenth update. A call uses fixed-size local arrays, at
most 3,420 section-frequency evaluations and 190 section constructions.
It forms no matrix of individual responses. The local weight vanishes at
6 dB of contrast so the fit can prioritize the endpoints of steep slopes.

The lower-anchor fraction and midpoint weight are independent parameters.
Testing both at 0.30 reduced the 44.1 kHz corner maximum from about
0.773 dB with the initial 0.29 and 0.35 settings to 0.719 dB. The step
and pass count are empirical. These measurements do not prove convergence
or a uniform bound for every possible input.

## Validation

Run `ctest --test-dir build -V`. The scorer evaluates the returned
coefficients with complex arithmetic independently of the fitter. For every
one of the 1,024 ±12 dB presets, it scores absolute error at all ten centers
and 500 logarithmically spaced points including both ends of each interval
whose two commands agree. It assigns no ideal curve to sloped intervals
or frequencies outside the end bands. All figures below are dB maxima.

| Rate (Hz) | Exact centers only | Exact with flats | IEC with flats | 2019 tuning on exact grid |
|---:|---:|---:|---:|---:|
| 44100  | 0.383 | 0.719 | 0.719 | 0.966 |
| 48000  | 0.366 | 0.709 | 0.709 | 0.958* |
| 88200  | 0.342 | 0.677 | 0.678 | 2.158* |
| 96000  | 0.342 | 0.677 | 0.678 | 2.257* |
| 176400 | 0.342 | 0.676 | 0.677 | 2.655* |
| 192000 | 0.342 | 0.676 | 0.677 | 2.683* |

\* Only **44.1 kHz** is the authors' published configuration. The other
numbers in that column are exploratory extrapolations. For each, the digital
frequencies and weighted fit were recomputed at the listed rate while retaining
the published prototypes, bandwidth adjustments and Nyquist coefficients.
They show the effect of reusing that tuning, not the performance of an
independently retuned SGE. Only the 44.1 kHz baseline is used by the tests.

At 44.1 kHz, the feedback design had lower peak error on **1,020 of 1,024**
paired presets. Its peak error for the paper's Figure 3 preset was 0.717104 dB,
against 0.788767 dB. A separate seeded check covers 8,192 mixed settings,
including nonstandard sample rates and repeated adjacent commands. It uses
81 samples per flat span and measured 0.809418 dB maximum. A hand-selected
interior case in `tests/test.cpp` also exceeds the binary corner maximum.

The tests additionally check DC, peak, lower-octave and Nyquist gains, pole
locations, reciprocal cuts, small commands, exact bypass and invalid inputs.
With [catenae at b25cf99](https://github.com/tap/catenae/tree/b25cf9955001acd465d561834063aff0b7b12656)
the integration test measures the complex impulse response of two five-section
stages at all ten centers. It exercises in-place blocks and persistent state.
It does not test live retuning. Narrowing the final rows to float can lose
more than 1 dB of accuracy in the bass at high sample rates.

## Reference and reproduction

Juho Liski, Jussi Rämö and Vesa Välimäki,
[Graphic Equalizer Design with Symmetric Biquad Filters](https://acris.aalto.fi/ws/portalfiles/portal/40756967/ELEC_Liski_Graphic_equalizer_IEEEWASPAA.pdf),
WASPAA 2019. The symmetric-response objective and the comparison protocol
draw on this work. No external equalizer implementation is linked or bundled.

`tests/sge-44100.txt` contains measured peak errors in preset order, eight
per line. Read the preset index as ten bits, bass first, zero for −12 dB
and one for +12 dB. The data came from a double-precision numerical
reconstruction of the published Eq. 6 fit and companion section definitions.
Two evaluations using weighted normal equations and a weighted rectangular
least-squares solve agreed to within 0.000001 dB. Neither solver is part of cateq.

For an independent check, put the authors' unmodified
[companion files](https://research.spa.aalto.fi/publications/papers/waspaa19-sge/)
`sge.m`, `interactionMatrixSGE.m` and `peq_SGE.m` on the MATLAB path.
Use a `db` function with the authors' voltage-magnitude convention.
From the repository root run

```matlab
addpath('tests')
[center_error, peak_error] = check_sge();
```

The driver includes the separate gain returned by `sge` and checks all
1,024 measurements against the stored data with 0.000001 dB tolerance.
MATLAB is optional and is outside the normal CMake test run.
