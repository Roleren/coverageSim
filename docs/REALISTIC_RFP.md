# Realistic RFP simulation settings (opt-in)

```r
options(coverageSim.codon_bias = codon_bias_preset("realistic"))   # t57 base, pause_sd 1.0, pause_prob 0.7 (t75)
extra <- realistic_rfp_settings()   # dmn_alpha_scale = 6, learned fragment_geometry (A-site, frame_bias strength 0.25)
exp <- do.call(simNGScoverage, c(list(simGenome = g, count_table = counts, ...), extra))
```

`codon_bias_preset("t57")` and all defaults are unchanged.

Read geometry (since 2026-12-02): the geometry bank `rfp_geometry_bank()`, 493 public human libraries from 265
studies (unique mappers, CDS reads per length 25-36 after each library's own P-site shift, >= 1e6 CDS reads, >= 6
lengths, frame 0 >= 0.6, <= 2 per study; `analysis/geometry_bank/build_geometry_bank.R`). Each simulated library
gets one real library's geometry (`geometry_unit = "study"` or `"library"`). Lengths a library's P-shift did not
accept are absent, so >= 31 nt reads are rarer than in whole-library length distributions. Figure:
`analysis/geometry_bank/figure_srr12651187_vs_bank.R`. A length whose shift is >= 2 nt from the library's modal
shift is moved by whole codons to the frame-equivalent shift nearest the mode: the frame counts cannot show a shift
one codon off, but that length's start / stop peaks would sit 3 nt from the other lengths.

Legacy geometry (`realistic_rfp_settings(geometry = "legacy_SRR12651187")`, used for the t69 / t75 numbers below):
SRR12651187, 6 M read subsample, 2264 canonical transcripts, `learn_fragment_geometry()` (lengths 25-36, offsets
with >= 5% of the length's best in-frame fraction). Its length shares are from all reads of the library (rRNA
fragments included: SRR12651187 is a 2-5A / RNase L study), which makes them bimodal (26 and 31 nt) while its CDS
reads peak at 29 nt. Frame bias for both: `learn_end_bias(by_length = TRUE)$frame_bias` of SRR12651187 at 0.25.

## Which bank library a seed gets (2026-12-04)

`geometry_seed` picks the real study (and library) from the bank. Default `geometry_pick = "random"`: the seed draws a
permutation of the bank, so different seeds are independent random draws of real studies. `geometry_pick =
"sequential"` keeps the earlier rule, under which consecutive seeds picked neighbouring studies in name order
(reproduces runs before 2026-12-04; e.g. seed 1 gave SRR12730636, now SRR24474729). In
`"realistic_heterogeneous_multistudy"` with `frame_spread = TRUE` the gene-level frame variation is sd 0.08 instead of
0.15: the wide bank already carries each library's frame leakage (sd 0.15 pulled frame 0 down, slope 0.76 against the
bank library).

## Frame spread between studies (opt-in, 2026-12-03)

`realistic_rfp_settings(frame_spread = TRUE)` / `simulation_preset("realistic", frame_spread = TRUE)` (also
`"realistic_heterogeneous_multistudy"`): every simulated library gets the frame-0 share of its real bank library, so
simulated studies differ in periodicity like real ones. Default off; the defaults are unchanged.

- **Why**: with the default settings simulated frame 0 hardly follows the bank library (sim = 0.32 + 0.38 x bank
  frame 0; 5 studies 0.59-0.62 for bank libraries 0.73-0.80). The bank geometry already carries each library's
  measured frame leakage (offsets -1 / +1, RNase smear included); the default RNase kernel `c(0.5, 2, 1, 10, 2, 1,
  0.5)` moves 35% of the signal out of frame on top of it, and the SRR12651187 frame bias pulls every library toward
  the same profile.
- **What it changes**: (1) the wide bank `rfp_geometry_bank(wide = TRUE)`: same build with pooled frame 0 >= 0.4
  instead of 0.6 (`Rscript analysis/geometry_bank/build_geometry_bank.R 0.4`; 881 libraries from 460 studies, frame 0
  0.40-0.88, median 0.60; source libraries p10 / median / p90 0.43 / 0.58 / 0.75); (2) no frame bias table; (3) a
  frame-keeping RNase kernel `c(0.5, 0, 0, 10, 0, 0, 0.5)` (smear only at +-3 nt).
- **Result** (400 genes, 1 library per draw, P-site offsets chosen per length by max frame 0, 1e5 P-sites; 10 draws):
  "realistic" frame 0 0.41-0.74 (p10 / median / p90 0.43 / 0.55 / 0.71), slope 0.97 against the bank library, mean
  difference +0.005. "realistic_heterogeneous_multistudy": 0.39-0.66 (before 0.48-0.58), slope 0.76: its gene-level
  frame variation (sd 0.15) moves about 12% of each gene's signal out of frame on top of the bank's leakage, which
  already contains real gene-level variation.
- "clean" and "noisy" are not affected (own geometry, own RNase kernel).

## Narrower window band than real (conservative false-flag test)
With these settings the simulated replicate window noise is below real at E >= 50 (rel sd .09/.08/.07 vs real .16/.14/.18)
because real data has extra library-specific density noise that the knobs cannot add without also moving the frame.
False density flags against the true simulated alphas fall to 0.2-0.3% (nominal 5%): a false-flag test on simulated
null genes is conservative, i.e. it understates the real false-positive rate. Per-nt clumping is 3.4x Poisson (real 2.7).
Gene-level frame variation (real sd 0.06-0.15) was 0.005 in this setup; it is available as `frame_variation_options()` (on in `realistic_heterogeneous_multistudy`).

## t69 before / after (3 seeds; high / mid depth; t57 = before)
| metric | before (t57) | after (realistic) | real / target |
|---|---|---|---|
| false density flags vs truth E, real band | 4.0 / 2.6% | 0.3 / 0.2% | <=5% |
| same vs A-site table E (t57 def.) | 20 / 15% | 5 / 4% | |
| codon r 600-1200 | 0.52 / 0.53 | 0.52 / 0.51 | 0.54 / 0.45 |
| codon r 1200-2500 | 0.56 / 0.53 | 0.63 / 0.62 | 0.56 / 0.57 |
| rel sd window totals, E 15/28/56/112/212/445/806 | .30/.24/.20/.19/.16/.17/.19 | .25/.19/.15/.12/.09/.08/.07 | .31/.25/.18/.17/.16/.14/.18 |
| shared misfit sd vs truth E | 0.007 / 0.045 | 0.015 / 0.000 | 0.18-0.25 |
| replicate window frame sd (psi0 ratio) | 0.164 (3.1) | 0.064 (1.3) | 0.052 |
| false frame flags fail / not understood, human band | 4.7 / 2.9% | 0 / 0% | 3.4 / 3.2 (thinned real) |
| per-nt count clumping (x Poisson) | 6.2 | 3.4 | 2.7 |
| pooled frame 0/1/2 after real-style single offset per length | .65/.12/.24 | .62/.15/.23 | .62/.17/.20 |
| gene-level shared frame sd | 0.016 | 0.005 | 0.06-0.15 |

Caveats: n = 3 seeds; geometry and frame strength chosen on one seed (101, mid depth). Frame 1 vs 2 asymmetry remains.

## t75 update (2026-11-19): pause 1.0 / 0.7

backclaude t75 (300 genes, human lengths, 2 seeds, real references SRR12651187 and SRR32491292, full pshifted reads,
agreed pausing metric = max / median of occupied frame-0 codon sites, skew over frame-0 sites, zero share; script
`pause_metric.R` in open_workspace/backclaude/t75/scripts). The preset moved from 0.8 / 1.0 to 1.0 / 0.7:

| setting (+ realistic_rfp_settings) | clump x Poisson | frame sd | false flags | peak 300-999 reads | p95 peak | skew | zero share |
|---|---|---|---|---|---|---|---|
| real (2 libraries) | 2.7 | 0.052 | - | 9.0-12.0 | 28-33 | 3.4-3.9 | 0.57-0.60 |
| 0.8 / 1.0 (old) | 3.46 | 0.072 | - | 6.7 | 11.5 | 1.88 | 0.35 |
| 1.0 / 0.7 (now) | 4.25 | 0.067 | 0.5-0.6% | 9.0 | 15.9 | 2.62 | 0.37 |
| 1.2 / 0.7 | 5.91 | - | - | 13.5 | 27.9 | 3.59 | 0.41 |

Still off: p95 peak, skew, zero share (replicate-shared zero masks: `codon_bias_options(zero_prob)`, used by the noisy preset) and clumping.
