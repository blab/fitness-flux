---
title: "Response to eLife reviews: Fitness flux in SARS-CoV-2 and influenza H3N2"
authors:
  - name: Trevor Bedford
    affiliations: [fredhutch, hhmi]
affiliations:
  - id: fredhutch
    name: Vaccine and Infectious Disease Division, Fred Hutchinson Cancer Center, Seattle, WA, USA
  - id: hhmi
    name: Howard Hughes Medical Institute, Seattle, WA, USA
date: 2026-12-07
citation: false
---

I thank the Reviewing Editor and all three reviewers for their thoughtful, constructive feedback on the first Reviewed Preprint (`eLife 15: RP112601`). I have revised the analysis and manuscript (`v2.1.0`, available with interactive figures at [blab.github.io/fitness-flux/](https://blab.github.io/fitness-flux/) and full revision diff at [github.com/blab/fitness-flux/compare/v1.0.0...v2.1.0](https://github.com/blab/fitness-flux/compare/v1.0.0...v2.1.0)).

### Summary of major revisions

- **Single-window anchored MLR ([PR #23](https://github.com/blab/fitness-flux/pull/23)):** I fixed the original numerical underflow issue in evofr that prompted the windowed / scaffolded analysis. I replaced sliding seasonal windows and cross-window scaffolding with single continuous multi-year anchored fits across the entire study period for SARS-CoV-2 clades, H3N2 subclades and SARS-CoV-2 Pango lineages.
- **Time-varying clade fitness as primary analysis ([PR #24](https://github.com/blab/fitness-flux/pull/24)):** I relaxed constant clade fitness using Gaussian process smoothing. Gaussian process deviation $\sigma_\delta = 0.003$/day was selected by multi-scale block cross-validation. This includes exact Mustonen–Lässig cumulative fitness flux $\Phi(t)$, interactive "Varying fitness" / "Constant fitness" toggles across Figures 1–7 and a summary comparison of constant- versus time-varying model metrics in Table 1.
- **Data refresh through September 2026 and proportional lineage collapse ([PR #25](https://github.com/blab/fitness-flux/pull/25)):** I extended all three datasets through September 2026 (61 SARS-CoV-2 clades, 35 H3N2 subclades including clade K, 406 Pango lineages with 390 unique parent-to-child branches). I switched Pango lineage collapse to a $\ge 1\%$ peak 28-day rolling frequency and $\ge 100$ sequence floor to better account for waning genomic surveillance.
- **Combined mutation-count + PLM regression and text clarifications:** Added nested multiple regressions combining substitution counts with EvEscape and ESM-2 scores, clarified cumulative fitness flux versus absolute $R_e$ on a shifting immune seascape, clarified empirical versus modeled frequency evaluation of Fisher's fundamental theorem, verified invariance to Pango-lineage resolution and generation-time assumptions, and clarified reference invariance of fitness flux.

---

## Reviewing Editor

### Consultation summary

**_Following the consultation, I would like to highlight the issue concerning the assumption of a single, time-independent fitness for each clade. For antigenically evolving viruses, clade fitness changes with dynamic clade-specific population immunity, and this cannot in general be represented by a common window offset $c_w$. Since fitness flux depends on relative fitness differences rather than on an absolute fitness scale, a single global $f_i$ is not necessary for its calculation. In principle the window-specific (time-dependent) fitness estimates, $f_{i,w}$ could be used instead. How consequential is the assumption of time-independent clade fitness for the estimated fitness flux? This could potentially be assessed by examining how many windows contribute substantially to individual clade fitness estimates and whether the existing $f_{i,w}$ estimates show systematic changes across windows._**

**_The interpretation of cumulative fitness flux in relation to changes in absolute fitness over time should also be clarified._**

I agree that this constant fitness vs time-varying fitness point is important. As discussed in reviewer response 2.3 ([GitHub issue #10](https://github.com/blab/fitness-flux/issues/10)), I implemented time-varying clade fitness as the new primary analysis. I've added Table 1 in Methods comparing constant- and time-varying model metrics, added toggles to the figures in [blab.github.io/fitness-flux/](https://blab.github.io/fitness-flux/) and also detail the exact differences between results with time-varying clade fitness and constant clade fitness in [github.com/blab/fitness-flux/pull/24](https://github.com/blab/fitness-flux/pull/24). I find that switching to time-varying clade fitness results in slight *increases* to measured cumulative fitness flux, where SARS-CoV-2 goes from 3.63 with constant clade fitness to 3.98 with time-varying clade fitness, and H3N2 goes from 0.63 to 0.80 (Table 1).

And yes, I've updated to provide an interpretation of absolute fitness vs cumulative fitness flux in review response 2.2 ([GitHub issue #9](https://github.com/blab/fitness-flux/issues/9)).

---

## Reviewer 1

### 1.1 Retrospective MLR evaluation vs. zero-shot S1 predictor

**_After posing the question, I came to the conclusion that the comparison between S1 mutations and EVEscape was a fair one. The question here is that the details of the relationship between S1 mutations and fitness is derived in retrospect, from a large quantity of data, whereas PLM-based scores are advertised as having utility on the basis of only a single genome sequence. However, comparison was made with a fine-tuned model, which in some ways levels the playing field. Maybe further discussion could have been added around this point?_**

The assessment of fitness effects via MLR required a large quantity of data. However, the *predictor* of spike S1 mutations is incredibly naive. There's no data / no model behind it. I've clarified in the manuscript with:

>Although estimating the benchmark fitness deltas via MLR requires extensive surveillance data, counting spike S1 substitutions itself uses no training data or fitted parameters, making it just as zero-shot as pretrained ESM-2 and pre-pandemic EvEscape.

### 1.2 Fisher's fundamental theorem check

**_I wasn't clear about whether the comparison with Fisher's fundamental theorem was a useful check on the analysis, or simply an inevitable consequence of any estimate of fitness scores. The fitness of a strain is measured in relative terms, as the difference in a fitness score relative to the mean of that score for the whole population. More rapid adaptation occurs when the relative difference to the mean is large, which may necessarily correlate with an increased overall variance in the fitness of strains._**

I agree here that it's hard to imagine a situation where selection breaks with Fisher's fundamental theorem, but this is exactly the point. Additionally, the fact that it's not just a correlation with variance in fitness but the 1:1 relatinoship between fitness variance and fitness flux that's important. However, this only makes sense when empirical clade frequencies are analyzed. I've clarified this in Methods with

> In both constant- and time-varying analyses, mean fitness, fitness variance $\mathrm{Var}[f(t)]$ and cumulative fitness flux $\Phi(t)$ are evaluated using empirical rolling clade frequencies (7-day for SARS-CoV-2 and 14-day for H3N2) rather than MLR-modeled frequencies, with instantaneous fitness flux $\phi(t)$ estimated by centered finite differences of $\Phi(t)$ over 14-day windows for SARS-CoV-2 and 60-day windows for H3N2.

and in Results with

> For the MLR-modeled trajectories themselves, $\phi(t) = \mathrm{Var}[f(t)]$ holds identically by construction. Evaluating both quantities using empirical clade frequencies $x_i(t)$ instead tests how closely observed clade turnover follows deterministic selection at the inferred growth rates, with departures from the 1:1 line reflecting stochastic seeding, sampling noise or fitness misspecification.

### 1.3 Prior biological knowledge, emerging variants and H3N2 clade K

**_Thinking about application to a potential future emergent pathogen, to what extent is prior knowledge being leveraged in these methods? While a comparison is made of fitness gain versus statistics of multiple genes, in one sense we 'know' that the more accessible parts of the viral glycoprotein are going to be of higher relevance for viral fitness and evolution, simply from an understanding of the necessary geometry of antibody-viral interactions. Similar knowledge is leveraged in the Luksza and Lassig 2014 study: Characterising fitness by a number of epitope substitutions in that case rests on biological knowledge of which are the important epitope sites. The EVE family of methods use a similar approach where factors such as residue accessibility are combined with outputs from protein language models. But does this work have implications for how we evaluate emerging variants of existing viruses, notably SARS-CoV-2 or influenza? The H3N2/K substrain of influenza makes me want to ask this question: In that case a large number of non-synonymous changes in HA was not accompanied by a noticeable increase in the severity of seasonal influenza._**

I appreciate this thread. Yes, this work has implications for evaluating competing co-circulating variants. Before we observe spread, we can predict that clades or lineages with more S1 substitutions are likely to be successful. In the case of H3N2 clade K, its many nonsynonymous substitutions caused it to sweep rapidly (fitting the pattern). Regarding "severity", the rapid sweep of clade K was associated with a large influenza season, but not incredibly so.

:::figure{#fig:clade-k src=figures/h3n2-clade-k-season.png}
**US ILINet weekly outpatient influenza-like illness summary, 2025–2026 and prior seasons.**
:::

This relationship between evolutionary success and epidemiological impact is an interesting one. I've worked on this separately in [bedford.io/papers/perofsky-flu-antigenic-epi/](https://bedford.io/papers/perofsky-flu-antigenic-epi/) and [bedford.io/papers/figgins-relative-fitness-mechanisms/](https://bedford.io/papers/figgins-relative-fitness-mechanisms/).

### 1.4 Combined models of substitution counts and PLMs

**_What is the implication of this work for the use of PLM-based models for understanding virus evolution? One analysis that was not done is evaluating the performance of combined models, encompassing both mutation counts and PLM data. Models such as EVEscape already utilise multiple metrics alongside PLMs. Do PLMs contribute addition knowledge to a 'number of mutations on the outside of the glycoprotein' count?_**

This was a helpful pointer! I tested this directly by fitting nested multiple regressions combining substitution counts with EvEscape and ESM-2 semanticity (pretrained and fine-tuned) on the matched complete-case set of $n = 221$ parent-to-child branches where all three deep-learning scores are available.

Because the predictors sit on different scales and a handful of large founder jumps (e.g. BA.1, BA.2) carry high leverage, I report $R^2$, $\Delta R^2$, standardized partial slopes $\beta^*$ and 50$\times$10-fold cross-validated RMSE:

| Model | $R^2$ | $\Delta R^2$ vs. baseline | Added $\beta^*$ | 10-fold CV RMSE |
|---|---:|---:|---:|---:|
| EvEscape alone | 0.688 | — | — | 0.132 |
| ESM-2 fine-tuned alone | 0.669 | — | — | 0.151 |
| ESM-2 pretrained alone | 0.195 | — | — | 0.207 |
| **Spike S1 count alone** | **0.865** | — | — | **0.0925** |
| S1 + EvEscape | 0.867 | +0.0023 | +0.095 | 0.0920 |
| S1 + ESM-2 pretrained | 0.865 | +0.0001 | +0.013 | 0.0929 |
| S1 + ESM-2 fine-tuned | 0.867 | +0.0027 | +0.098 | 0.1004 |
| **RBD + non-RBD S1** | **0.875** | **+0.0100** *(vs. S1)* | — | **0.0925** |
| RBD + non-RBD S1 + EvEscape | 0.875 | +0.0006 | +0.050 | 0.0927 |
| RBD + non-RBD S1 + ESM-2 pretrained | 0.875 | +0.0007 | +0.030 | 0.0927 |
| RBD + non-RBD S1 + ESM-2 fine-tuned | 0.880 | +0.0052 | +0.139 | 0.0990 |
| **Four-region model (Fig. 10)** | **0.888** | — | — | **0.0881** |
| Four-region + EvEscape | 0.889 | +0.0007 | +0.054 | 0.0883 |
| Four-region + ESM-2 pretrained | 0.888 | +0.0001 | +0.010 | 0.0885 |
| Four-region + ESM-2 fine-tuned | 0.892 | +0.0035 | +0.116 | 0.0928 |
| Four-region + all three PLMs | 0.892 | +0.0042 | — | 0.0959 |

I added a brief two-sentence summary of this nested-regression result to the end of "Predicting fitness effects" in the manuscript:

> To test whether these deep-learning scores add predictive signal beyond substitution counts, we also fit nested multiple regressions on the matched set of 221 branches with both EvEscape and ESM-2 scores. Adding EvEscape, pretrained ESM-2 semanticity or fine-tuned ESM-2 semanticity to the four-region substitution-count model (or to RBD and non-RBD S1 counts alone) yields minimal gain in explained variance ($\Delta R^2 \le 0.004$ over four-region $R^2 = 0.89$, robust $p \ge 0.23$), whereas adding spike S1 count to any single deep-learning score substantially improves fit ($\Delta R^2 = 0.18\text{–}0.67$, robust $p < 10^{-5}$).

### 1.5 Window splitting in Figure 1

**_On first reading, I found the split of the data into windows, shown in Figure 1, slightly odd. Some further explanation of the underlying rationale could be added to the figure legend._**

The original rationale for splitting into overlapping analysis windows was due to a technical limitation in the evofr software I used for MLR analysis, where numerical underflows occurred with the $p_i$ initial frequency of more recent 2025 clades. In [evofr 0.2.2](https://github.com/blab/evofr/releases/tag/0.2.2) I fixed the underflows and in this work I've moved to a cleaner single-window analysis. Figures 1 and 2 were updated to make this single-window analysis clear. Downstream numbers updated very slightly.

### 1.6 Outliers and Spearman vs. Pearson correlations in Figure 11 (formerly Figure 12)

**_From visual inspection, I was concerned about outliers in the correlations of Figure 12. Spearman rank correlations are provided, which is helpful in this respect, though the analysis focuses on the r values. I note that the comparisons with PLM models do better on Spearman rank than on the r values._**

I report both Pearson $r$ and Spearman $\rho$ in Fig. 11 for exactly this reason. Large founder jumps (such as BA.1, BA.2 and BA.2.86) have high leverage and raise Pearson $r$ relative to Spearman $\rho$ for S1 and EvEscape (while pulling down Pearson $r$ for pretrained ESM-2, where large jumps deviate from linearity). Importantly, the conclusion is unchanged under Spearman rank correlation or when large jumps are removed. On the matched set of $n = 221$ branches with all predictors, spike S1 ($\rho = 0.683$) outperforms fine-tuned ESM-2 ($\rho = 0.613$), pretrained ESM-2 ($\rho = 0.563$) and EvEscape ($\rho = 0.450$). Similarly, excluding large founder jumps ($\Delta\text{S1} \le 5$, $n = 213$) leaves spike S1 ahead on both Pearson and Spearman ($r = 0.674$, $\rho = 0.642$) vs. fine-tuned ESM-2 ($r = 0.495$, $\rho = 0.565$), pretrained ESM-2 ($r = 0.234$, $\rho = 0.518$) and EvEscape ($r = 0.419$, $\rho = 0.389$).

### 1.7 Sensitivity to the pre-Omicron / Omicron generation-time switch

**_The switch in generation time between pre-Omicron and Omicron strains is quite a sharp one. I don't think this makes a huge difference overall, but it might have some effect on the confidence with which specific claims about changes in gain of fitness flux can be made: Further exploration of this might be worthwhile._**

This is a good point. Because per-generation cumulative fitness flux scales linearly with $\tau$, changing $\tau$ from 5.0 days (pre-Omicron) to 3.2 days (post-Omicron) does accentuate the early-vs-late contrast. Note first that in the updated time-varying clade analysis, $\bar{\tau}(t) = \sum_i x_i(t)\,\tau_i$ transitions continuously with Omicron's frequency rather than as a hard step, so its sharpness reflects the rapid Omicron sweep itself.

To check sensitivity, I recomputed the SARS-CoV-2 fitness-flux metrics under a graduated transition (`5.0 d` ancestral $\to$ `4.7 d` Alpha $\to$ `4.1 d` Delta $\to$ `3.2 d` Omicron, following Hart et al. 2022) and under fixed $\tau$ across the entire study period:

| Generation-time assumption | Doubling time (Jan 2021–Jun 2022 $\to$ Jul 2022–Sep 2026) | Slowdown | Yearly flux 2021 $\to$ 2024–2026 | Drop |
|---|---|---:|---|---:|
| Primary (`5.0 d` pre-Omicron $\to$ `3.2 d` Omicron) | 5.1 mo $\to$ 2.25 yr | 5.3× | 20.5 $\to$ 1.3–2.5 | 10.8× |
| Graduated (`5.0` $\to$ `4.7` $\to$ `4.1` $\to$ `3.2 d`) | 5.5 mo $\to$ 2.25 yr | 4.9× | 16.7 $\to$ 1.3–2.5 | 8.8× |
| Constant `3.2 d` throughout | 6.6 mo $\to$ 2.25 yr | 4.1× | 10.0 $\to$ 1.3–2.5 | 5.3× |
| Constant `5.0 d` throughout | 4.2 mo $\to$ 1.44 yr | 4.1× | 24.3 $\to$ 3.3–6.0 | 5.3× |

Even with no generation-time switch at all, the doubling time still slows 4.1× and yearly fitness flux still drops 5.3× between 2021 and 2024–2026. So the main conclusions on deceleration are robust to how $\tau$ is parameterized.

---

## Reviewer 2

### 2.1 Novelty relative to prior work

**_The main conclusions that (i) the rate of adaptation of SARS-CoV-2 has decreased after Jun 2022 and is lower than in Influenza H3N2 and (ii) that mutations in Spike S1 are the main drivers of evolution are not novel._**

I think you mean that the rate of adaptation of SARS-CoV-2 is *higher* than influenza H3N2? Even after decelerating post-mid-2022, SARS-CoV-2's fitness flux ($1.3\text{–}2.5 \times 10^{-3}$ per gen in 2024–2026; doubling every 2.2 yr) remains ~3× higher than seasonal H3N2 ($0.6 \times 10^{-3}$ per gen; doubling every 8.8 yr), not lower.

Earlier comparative work (including Kistler et al 2022 and Kistler and Bedford 2023) relied on sequence-based mutational proxies (dN/dS and McDonald–Kreitman), whereas here I quantify adaptation directly on a per-generation fitness-flux scale. This direct measurement is what I'm trying to emphasize with this paper. Previous work (Roemer et al 2023 and Markov et al 2023) shows the qualitative shift from large early VOC jumps to incremental Omicron sub-lineage evolution, but here I'm quantifying this in per-generation terms.

So yes, I agree that the big picture conclusions are known, but I believe that the direct quantification is valuable.

### 2.2 Interpretation of cumulative fitness flux vs. absolute fitness

**_At the core, the multinomial logistic regression assumes a time-independent fitness value for each viral clade, while the clade fitness is not constant and depends on the population immunity, which will change over time. As a result, the fitness increase can be wrongly interpreted: The author observes a doubling of the mean fitness every 6 months from Jan 2021 to Jun 2022, and every 2.4 years from July 2022 to Dec 2025. We would then expect that the mean fitness in Dec 2025, $\bar{f}_t$, has increased more than 2 to the power 4, as compared to the mean fitness in Jan 2021, $\bar{f}_0$ ($\bar{f}_t > 2^4 \bar{f}_0$). Is the mean viral fitness in Dec 2025 more than 16 times higher than in Jan 2021? Fitness differences between viral populations at different times cannot be meaningfully compared because the fitness landscape is time-dependent. The increase in fitness, without accounting for the change in population immunity, is in part an artifact of the multinomial regression._**

Fitness flux as measured by multinomial regression captures Red Queen dynamics and running to stand still (i.e. fitness flux to maintain $R_e$ of ~1). This is why Figures 3 and 4 are labeled as "Cumulative fitness flux" rather than "Fitness". I'm not ascribing any changes in absolute fitness. I've tried to clarify with a new paragraph after fitness flux is introduced:

> Crucially, cumulative fitness flux $\Phi(t)$ does not measure an absolute increase in effective reproduction number $R_e$ over time. On a shifting immune landscape, absolute viral fitness stays near $R_e \approx 1$ on average because accumulating population immunity continually erodes the transmission potential of existing strains. Integrating $\phi(t)$ isolates only the evolutionary component of fitness change, summing the local competitive advantages through which successive variants outcompete their contemporaries to maintain circulation against that moving immune baseline. The virus population continually climbs a fitness seascape that sinks beneath it. Fitness flux measures the rate of climb, even when no net altitude is gained, and cumulative fitness flux measures distance climbed, not absolute elevation.

### 2.3 Time-dependent fitness landscape and time-varying clade fitness

**_The multinomial regression treats the fitness landscape on which the virus evolves as static. However the fitness landscape is actually time-dependent, as population immunity changes. For a static fitness landscape, the cumulative fitness flux is the mean population fitness. However, for a dynamic fitness landscape, this is no longer the case: the (mean population) fitness changes both because of adaptation, and because of changes in the fitness landscape, i.e., an increase in population immunity will decrease fitness non-uniformly, also affecting individual selection coefficients $s_i(t)$. This leads to cases where the cumulative fitness flux between $t_0$ and $t_n$ can be positive, but the fitness remains the same. This study neglects the time-dependence of the fitness landscape and therefore incorrectly calculates the fitness flux, leading to an overestimation of the rate of adaptation._**

To address this, I implemented time-varying clade fitness. This is now the primary analysis. I've added Table 1 in Methods comparing constant- and time-varying model metrics, added toggles to the figures in [blab.github.io/fitness-flux/](https://blab.github.io/fitness-flux/) and also detail the exact differences between results with time-varying clade fitness and constant clade fitness in [github.com/blab/fitness-flux/pull/24](https://github.com/blab/fitness-flux/pull/24).

You can see that time-varying clade fitness causes clades to show a bit of variation in cumulative fitness flux, but not actually a whole lot. I see faster fitness flux when accounting for time-varying clade fitness (constant was an *underestimate*). Cumulative fitness flux $\Delta\Phi$ goes from 3.63 with constant clade fitness to 3.98 with time-varying clade fitness for SARS-CoV-2 and goes from 0.63 to 0.80 for H3N2 (Table 1).

The manuscript has been revised to do this swap in primary analysis. The full list of edits is visible at [github.com/blab/fitness-flux/pull/24](https://github.com/blab/fitness-flux/pull/24). This includes Results text:

> In practice, a clade's fitness need not remain constant over multiple months, whether from changing genetic composition of the clade or from shifting population immunity. We relax this assumption by replacing $f_i \, t$ with $\int_0^t f_i(u) \, du$, giving
>
> $$\mathrm{Pr}(X = i) = x_i(t) = \frac{p_i \, \mathrm{exp}\!\left(\int_0^t f_i(u) \, du\right)}{\sum_j p_j \, \mathrm{exp}\!\left(\int_0^t f_j(u) \, du\right)},$$
>
> where each clade's time-varying growth rate $f_i(t) = \mu_i + \delta_i(t)$ combines a constant baseline rate $\mu_i$ with a smooth zero-mean Gaussian process deviation $\delta_i(t)$ over the clade's active circulation span (see Methods). Setting $\delta_i(t) = 0$ recovers the constant-fitness MLR model with $f_i(t) = \mu_i$.

and Methods text:

> For the primary clade analysis, we use the anchored time-varying MLR model `TimeVaryingMLR` in evofr v0.3.0. Each clade's daily growth rate is modeled as $f_i^{\mathrm{day}}(t) = \mu_i^{\mathrm{day}} + \delta_i(t)$, with logits anchored at the clade's count-weighted median sampling date to prevent intercept underflow across multi-year spans. The temporal deviation $\delta_i(t)$ is placed on a piecewise-linear basis with knots every 90 days across that clade's observed circulation window and given a Matérn-3/2 Gaussian process prior with a 180-day length scale and marginal standard deviation $\sigma_\delta = 0.003$ per day. Each basis is orthogonalized against $\mu_i^{\mathrm{day}}$ under sequence count weights and tapered back to zero over 60 days outside the clade's observed span so extinct clades do not drift. We chose $\sigma_\delta = 0.003$ per day by cross-validation across 14-, 60- and 120-day held-out blocks, where it improves held-out likelihood across all three timescales in both viruses. We fit the model with NUTS in NumPyro, alongside parallel constant-fitness fits with $\delta_i(t) = 0$ (Table 1).

### 2.4 Citation list consistency

**_I find that the citation list in the eLife draft does not match the citation list on blab.github.io/fitness-flux._**

Thanks for pointing this out! I'll try to make sure these stay in sync.

### 2.5 Independence from clade coarse-graining (Pango lineages)

**_One additional analysis that I am curious about is whether the conclusions about the rate of adaptation are independent of the clade coarse-graining. If the analysis of the cumulative fitness flux in Figure 3 is repeated using the pangolin clades, are the same rates of adaptation obtained?_**

Repeating the cumulative fitness flux analysis across all 406 SARS-CoV-2 Pango lineages yields very consistent adaptation rates and preserves the sharp post-mid-2022 slowdown:

| Partitioning | Variants | $\Delta\Phi$ (2020–Sep 2026) | Doubling (Jan 2021–Jun 2022) | Doubling (Jul 2022–Sep 2026) | 2021 flux | 2024–2026 flux |
|---|---:|---:|---:|---:|---:|---:|
| Nextstrain clades (constant) | 61 | 3.63 | 5.1 mo | 2.7 yr | 19.6 | 1.0–1.8 |
| Nextstrain clades (varying, Fig. 3) | 61 | 3.98 | 5.1 mo | 2.2 yr | 20.5 | 1.3–2.5 |
| Pango lineages (constant) | 406 | 4.42 | 5.0 mo | 1.6 yr | 20.5 | 2.1–3.6 |

Here's Figure 3 swapped to Pango lineages:

:::figure{#fig:pango-flux src=figures/time-vs-fitness-sarscov2-lineages.png}
**Cumulative SARS-CoV-2 fitness flux across 406 Pango lineages.**
:::

I added a brief sentence in Methods summarizing this Pango lineage comparison:

> This Pango lineage analysis gives similar fitness flux estimates to the clade-level analysis, with a 5.0-month early doubling time and a 1.6-year late doubling time.

---

## Reviewer 3

### 3.1 Scaffolding, temporal comparability and absolute fitness

**_Interpretation of fitness flux: I'm not entirely convinced that mean population fitness can be meaningfully compared through time, at least not as a measure of fitness change on an absolute scale. Here, mean population fitness is defined as the weighted sum of the relative fitness of each variant, so changes in mean pop fitness necessarily reflect changes in relative fitness. To obtain a fitness value of each variant that is comparable across time, a "scaffolding approach" is used to estimate window-specific effect and the global fitness ($f_i$) of each variant. The major assumption here is that by accounting for the window-specific effects, the global fitness of each variant becomes directly comparable. This assumption seems somewhat suspect. It seems impossible to know whether the window-specific effect is capturing the full environmentally-dependent component of fitness in a given window. There could also be a high degree of temporal autocorrelation in window-specific effects between neighboring windows due to similarities in environment that would decay over time._**

**_To put this in another way, say we directly competed a 2020 SARS-CoV-2 variant with a 2025 variant in the distant future after all host-immunity to these strains had waned. Would we really be confident in estimating the fitness advantage of the 2025 variant over the 2020 variant? Or would these estimates of relative strain fitness still reflect the environments in which they were measured in, including the NPIs that were in effect in 2020 and the complex immune structure of the host population in 2025?_**

Thanks for asking about this. A couple directions here:

1. I fixed the windowing approach to instead use a single continuous multi-year window in [github.com/blab/fitness-flux/pull/23](https://github.com/blab/fitness-flux/pull/23) and I also swapped to time-varying clade fitness in [github.com/blab/fitness-flux/pull/24](https://github.com/blab/fitness-flux/pull/24).

2. I added a paragraph in the text to clarify the interaction between fitness flux and absolute fitness:

> Crucially, cumulative fitness flux $\Phi(t)$ does not measure an absolute increase in effective reproduction number $R_e$ over time. On a shifting immune landscape, absolute viral fitness stays near $R_e \approx 1$ on average because accumulating population immunity continually erodes the transmission potential of existing strains. Integrating $\phi(t)$ isolates only the evolutionary component of fitness change, summing the local competitive advantages through which successive variants outcompete their contemporaries to maintain circulation against that moving immune baseline. The virus population continually climbs a fitness seascape that sinks beneath it. Fitness flux measures the rate of climb, even when no net altitude is gained, and cumulative fitness flux measures distance climbed, not absolute elevation.

Regarding the 2020 variant vs the 2025 variant in the distant future, you're absolutely correct that their absolute fitness differences will likely have decayed to nearly zero. However, cumulative fitness flux is measuring the cumulative steps taken towards higher fitness, even if changing immunity causes steps upward in altitude to sink. It's effectively how many flights on the stairmaster did the 2020 variant climb? How many flights did the 2025 variant climb? Measuring distance climbed, not absolute elevation.

### 3.2 Separating intrinsic transmissibility from immune escape (Meijers et al., 2023)

**_Inability to separate different components of fitness: Earlier work, like Meijers et al. for SARS-CoV-2 (Cell, 2023), decomposed overall changes in fitness into different components of fitness such as changes in intrinsic fitness (transmission potential) and immune escape. While the current model is simpler, in some ways this earlier work was more elegant and more powerful in its ability to explain what components of fitness drove the overall change in population-level fitness._**

I view these approaches as tackling different ends of the trade-off between mechanistic detail and empirical readout. Decomposing fitness into intrinsic transmissibility versus immune escape, as in Meijers et al. (2023), requires substantial external inputs and modeling assumptions (variant-specific neutralization titers, reconstructed infection and vaccination histories, and a parametric mapping from titers to cross-immunity and waning). Here the deliberate goal is a simpler, empirical measure of the overall tempo of adaptation derived directly from variant frequency dynamics alone. Because it relies only on sequence counts and an approximate generation time, it avoids strong parametric assumptions about host immunity, allows SARS-CoV-2 and seasonal influenza H3N2 to be placed directly on the same per-generation scale, and extends readily to pathogens without extensive serological characterization. In that sense, frequency-based fitness flux also provides a clean empirical benchmark against which more detailed mechanistic models can be tested.

### 3.3 Model fit and frequency updates in Figure 1

**_"The match between the empirical frequencies (dotted trajectories) and MLR frequencies (solid trajectories) indicates the model fits well despite having few parameters." — How impressive this is depends on how often the MLR frequency projections are updated. Maybe clearly state this in the text or Figure 1 legend?_**

With swapping the primary analysis to time-varying clade fitness, I now have a modestly flexible model. I've just removed this statement about fitting well despite few parameters.

### 3.4 Interventions that decrease fitness variance

**_"interventions that decrease variance in fitness across the virus population would be expected to slow adaptation". While I think this is a valid point, I'm wondering what type of interventions would act to decrease fitness variation?_**

Yes, this is a good point. I've added a sentence to make this clear:

> For example, vaccination that preferentially blocks emerging, higher-fitness variants would compress fitness differences across circulating strains and slow adaptation, whereas vaccination targeting older variants would widen the relative advantage of escaped variants and speed adaptation.

### 3.5 Direct vs. indirect measures of viral adaptation

**_"Most measures of viral adaptation are indirect". Codon substitution models may be indirect, but there are lots of ways to directly quantify viral fitness. Nearly all phylodynamic and time series based approaches do quantify fitness directly in terms of growth rates._**

I agree that it's standard to get epidemic growth rates from phylodynamic or time-series analyses. However, that sentence refers specifically to measures of the rate of viral adaptation (canonically inferred from mutation patterns such as dN/dS or McDonald–Kreitman tests) rather than epidemic growth rates in general. While standard phylodynamic (e.g., birth–death or coalescent) and epidemiological time-series models estimate overall epidemic growth rates or $R_e(t)$, they generally do not separate fitness across dozens of co-circulating clades or scale to 400+ competing lineages over multi-year spans. Where direct variant-frequency and phylogenetic fitness methods do exist, I credit them explicitly (van Dorp et al. 2021, Volz 2023, Obermeyer et al. 2022, Abousamra et al. 2024, Lefrancq et al. 2025).

### 3.6 Reference invariance vs. "absolute scale"

**_"these [fitness flux] numbers carry an absolute scale". I'm not sure I agree. The way fitness flux is defined in terms of changes in mean population fitness, which is measured relative to a reference, implies that changes in fitness are also quantified on a relative scale._**

Thanks for pointing this out. Yes, this use of "absolute" was confusing. I've clarified this sentence to:

> Importantly, these numbers are invariant to the choice of reference, carry interpretable per-generation units and connect back to epidemiological impact (Figgins and Bedford, 2026).

Regarding "relative to a reference", although individual clade fitnesses are anchored to a pivot, all the fitness flux measurements are invariant to choice of reference. Changing that reference only adds a constant offset that cancels out when measuring fitness differences and fitness flux.
