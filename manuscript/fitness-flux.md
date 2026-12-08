---
title: Fitness flux in SARS-CoV-2 and influenza H3N2
authors:
  - name: Trevor Bedford
    affiliations: [fredhutch, hhmi]
affiliations:
  - id: fredhutch
    name: Vaccine and Infectious Disease Division, Fred Hutchinson Cancer Center, Seattle, WA, USA
  - id: hhmi
    name: Howard Hughes Medical Institute, Seattle, WA, USA
date: 2026-07-10
updated: 2026-12-07
version:
  name: v2.0.0
  url: https://github.com/blab/fitness-flux/releases/tag/v2.0.0
links:
  - name: github.com
    url: https://github.com/blab/fitness-flux
  - name: bedford.io
    url: https://bedford.io/papers/bedford-fitness-flux
  - name: elifesciences.org
    url: https://elifesciences.org/reviewed-preprints/112601
citation: "Bedford T. 2026. Fitness flux in SARS-CoV-2 and influenza H3N2. eLife 15: RP112601."  
---

## Abstract

The tempo of viral adaptation is usually read indirectly from the composition of mutations, through measures such as dN/dS.
Here we measure it directly from the dynamics of variant frequencies, where we use multinomial logistic regression to estimate a fitness for each co-circulating variant.
We aggregate these estimates to derive the rate of change of mean population fitness, referred to as fitness flux.
Tracing SARS-CoV-2 from its emergence, we find that it initially adapted rapidly, doubling in fitness every 5 months from Jan 2021 to Jun 2022, but slowing to every 2.2 years from Jul 2022 to Sep 2026.
Seasonal influenza H3N2 sustained a slower, steadier pace doubling in fitness every 8.8 years.
In both, the rate of fitness gain closely tracks the variance in fitness, matching the 1:1 expectation of Fisher's fundamental theorem.
Phylogenetic contrasts between parent and child lineages localize most fitness gain to spike, and within spike to the receptor-binding domain, where a simple count of spike S1 substitutions predicts lineage fitness about as well as deep-learning escape and protein-language-model scores.
Measuring fitness directly thus offers a transparent, frequency-based alternative to mutational proxies for tracking and anticipating viral adaptation.

_The website [blab.github.io/fitness-flux/](https://blab.github.io/fitness-flux/) is the intended reading experience of this paper, providing responsive layout and interactive figures._

## Introduction

RNA viruses evolve rapidly and the selective pressures they face shift over the course of emergence to endemicity.
A newly established virus initially adapts to its new host by refining its capacity for within-host replication and between-host transmission.
Once a virus becomes endemic, adaptation is instead dominated by continual escape from accumulating population immunity, driving ongoing antigenic change, where some viruses are better able than others to sustain adaptive evolution [@kistler2023atlas].
Adaptation of either kind leaves a signature in amino-acid replacing nonsynonymous vs silent synonymous substitutions, with methods ranging from simple comparisons of nonsynonymous to synonymous substitution rates (dN/dS) to McDonald–Kreitman-style approaches [@mcdonald1991adaptive] that weigh mutations fixed along a virus's successful trunk lineage against those lost on unsuccessful side branches [@wolf2006long].
Such approaches have revealed rapid, continued adaptation in the SARS-CoV-2 spike S1 subunit [@kistler2022rapid; @markov2023evolution].

A complementary class of methods estimates fitness directly from the dynamics of variant frequencies rather than from the composition of mutations [@dorp2021estimating; @volz2023fitness].
Multinomial logistic regression (MLR) models the frequencies of co-circulating variants through time and infers a relative growth rate, or fitness, for each [@obermeyer2022analysis; @abousamra2024fitness].
Because it expresses fitness as a difference in growth rate between variants, this measure maps directly onto the population-genetic notion of selective advantage.
These growth-rate differences correspond to differences in the time-varying effective reproduction number between co-circulating variants [@figgins2026frequency].
Aggregating these per-variant fitnesses into the rate of change of mean population fitness yields the population's fitness flux [@mustonen2010fitness], a direct, frequency-based alternative to dN/dS for quantifying the tempo of adaptation.

Here we use this frequency-based view of fitness to trace how SARS-CoV-2 has adapted from the early pandemic in 2020 through 2026, spanning the transition from initial host adaptation to sustained evolution for antigenic novelty.
We place the rate of SARS-CoV-2 fitness change in context by comparing it against seasonal influenza A/H3N2 which exhibits canonically rapid and continuous adaptation [@bedford2014integrating].
Finally, we relate the inferred changes in fitness to molecular predictors, most directly the accumulation of spike mutations, to identify the substitutions that drive fitness gain.

## Results and discussion

### Frequency dynamics

We follow population genetics first principles to compute the frequency through time of a haploid allele under deterministic selection in a fixed-generation Wright–Fisher population.
If an allele is at frequency $x$, then after a single generation with selective advantage $s$ the expected allele frequency will be 
$$x' = \frac{x \, (1+s)}{x \, (1+s) + (1-x)}.$$
Compounded over $t$ generations, the expectation from initial frequency $p$ follows
$$x(t) = \frac{p \, (1+s)^t}{p \, (1+s)^t + (1-p)}.$$
Generalizing this two-allele model to $n$ co-circulating variants, each with initial frequency $p_i$ and selective advantage $s_i$, variant $i$'s frequency is its relative abundance normalized by the sum across all variants,
$$x_i(t) = \frac{p_i \, (1+s_i)^t}{\sum_j p_j \, (1+s_j)^t}.$$
Moving from discrete generations to continuous time, $(1+s_i)^t = \mathrm{exp}(t \, \mathrm{log}(1+s_i))$, so writing the growth rate $f_i = \mathrm{log}(1+s_i)$ gives the probability that a virus sampled at time $t$ is labeled as variant $i$
$$\mathrm{Pr}(X = i) = x_i(t) = \frac{p_i \, \mathrm{exp}(f_i \, t)}{\sum_j p_j \, \mathrm{exp}(f_j \, t) }.$$

This is the multinomial logistic regression (MLR) model, which has been widely used for modeling SARS-CoV-2 variant frequencies [@obermeyer2022analysis; @abousamra2024fitness].
The denominator normalizes the exponential growth/decay of individual variants so that overall frequency sums to 1.
In its standard form, the model has $2n$ parameters, with each variant $i$ having an initial frequency $p_i$ and a fixed growth rate $f_i$.
Because growth rates are necessarily relative, we fix an arbitrary "pivot" variant as a reference with growth rate $f=0$.

In practice, a clade's fitness need not remain constant over multiple months, whether from changing genetic composition of the clade or from shifting population immunity.
We relax this assumption by replacing $f_i \, t$ with $\int_0^t f_i(u) \, du$, giving
$$\mathrm{Pr}(X = i) = x_i(t) = \frac{p_i \, \mathrm{exp}\!\left(\int_0^t f_i(u) \, du\right)}{\sum_j p_j \, \mathrm{exp}\!\left(\int_0^t f_j(u) \, du\right)},$$
where each clade's time-varying growth rate $f_i(t) = \mu_i + \delta_i(t)$ combines a constant baseline rate $\mu_i$ with a smooth zero-mean Gaussian process deviation $\delta_i(t)$ over the clade's active circulation span (see Methods).
Setting $\delta_i(t) = 0$ recovers the constant-fitness MLR model with $f_i(t) = \mu_i$.

MLR growth rates are directly estimated in terms of calendar time with per-day or per-year values of $f$.
To express fitness in per-generation units we multiply each per-day rate by the generation time $\tau$ measured in days, giving $f_i(t) = \tau \, f_i^{\mathrm{day}}(t)$, the change in log frequency accrued over a single generation.
We assume $\tau$ of 5.0 days for pre-Omicron SARS-CoV-2, 3.2 days for post-Omicron SARS-CoV-2 and 3.2 days for influenza H3N2 (see Methods).
Throughout, we refer to this per-generation growth rate $f_i(t)$ as the fitness of variant $i$, or equivalently $\mathrm{exp}(f_i(t))$ is its per-generation multiplicative fitness, the factor by which the variant's abundance grows each generation relative to the pivot.
Because fitness is defined on a log scale, mean fitness, fitness variance, fitness flux and changes in fitness between lineages are all likewise computed on this log scale.

We estimate frequencies and fitnesses of 61 SARS-CoV-2 clades jointly in a single MLR model spanning nearly 7 years from Jan 2020 to Sep 2026 ([@fig:time-vs-frequency-sarscov2]).
We collect daily clade sequence counts for viruses sampled from the USA, the one country with sufficient continuous sequencing coverage over this period.
The close match between the empirical frequencies (dotted trajectories) and MLR frequencies (solid trajectories) indicates the model fits well.

:::figure{#fig:time-vs-frequency-sarscov2 component=time-vs-frequency dataset=sarscov2_clades}
**Relative frequencies of SARS-CoV-2 clades through time.**
Points represent empirical 7-day rolling frequencies of 61 SARS-CoV-2 Nextstrain clades in the USA, while solid lines represent modeled frequencies from a single joint multinomial logistic regression (MLR) fit across 2020–2026.
MLR frequency lines are drawn where there is sufficient sequence data to estimate empirical frequencies.
A toggle switches between time-varying and constant clade-fitness MLR.
:::

For comparison purposes, we take a similar approach to estimating frequencies and fitnesses of seasonal influenza H3N2 across 2016–2026 ([@fig:time-vs-frequency-h3n2]), again using only data from the USA.
The model fits are worse for H3N2 compared to SARS-CoV-2.
This is especially apparent at junctions between influenza seasons where stochastic seeding of a new season may result in a discontinuity of clade frequency compared to MLR expectation.
However, H3N2 fits remain sufficient to estimate the magnitude of fitness effects.

:::figure{#fig:time-vs-frequency-h3n2 component=time-vs-frequency dataset=h3n2_clades}
**Relative frequencies of H3N2 clades through time.**
Points represent empirical 14-day rolling frequencies of 35 H3N2 Nextclade HA subclades in the USA, while solid lines represent modeled frequencies from a single joint multinomial logistic regression (MLR) fit across 2016–2026.
MLR frequency lines are drawn where there is sufficient sequence data to estimate empirical frequencies.
A toggle switches between time-varying and constant clade-fitness MLR.
:::

Because all clades are estimated simultaneously within a single model, their fitnesses lie directly on one connected scale without requiring sliding windows or cross-window scaffolding.
Our primary clade-level analysis uses the time-varying fitness model, with the Gaussian process variance selected via cross-validation on held-out timepoints (see Methods).
Allowing clade fitness to vary smoothly substantially improves frequency fits, reducing active-clade RMSE from 5.6% to 2.9% for SARS-CoV-2 and from 7.7% to 5.9% for H3N2.
Interactive figures provide a toggle to compare against constant-fitness MLR, and summary metrics for both models are compared in [@tbl:varying-vs-constant].

### Fitness flux

With variant frequency $x_i(t)$ and variant fitness $f_i(t)$, mean population fitness is the weighted sum $\bar{f}(t) = \sum_i x_i(t) \, f_i(t)$.
Following Mustonen and Lässig [@mustonen2010fitness], the fitness flux of the population is the rate of fitness change driven by shifts in variant frequencies,
$$\phi(t) = \sum_i \frac{dx_i(t)}{dt} \, \bigl(f_i(t) - \bar{f}(t)\bigr),$$
which depends only on fitness differences relative to the population mean and reduces to $d\bar{f}(t)/dt$ when fitness is constant.
Integrating this rate gives the cumulative fitness flux
$$\Phi(t) = \int_{t_0}^{t} \phi(t') \, dt',$$
the total adaptive change accumulated along the population's trajectory.
This is equal to $\bar{f}(t) - \bar{f}(t_0)$ under constant fitness.
We anchor the founding clade at zero and label each variant $i$ with its own cumulative fitness flux as $\Phi_i(t) = \Phi(t) + (f_i(t) - \bar{f}(t))$, shifting it above or below the cumulative population flux by its fitness relative to the current population mean.
By construction, the frequency-weighted average across clades equals $\Phi(t)$ at every timepoint, and under constant fitness each clade flattens to a fixed horizontal level.

Crucially, cumulative fitness flux $\Phi(t)$ does not measure an absolute increase in effective reproduction number $R_e$ over time.
On a shifting immune landscape, absolute viral fitness stays near $R_e \approx 1$ on average because accumulating population immunity continually erodes the transmission potential of existing strains.
Integrating $\phi(t)$ isolates only the evolutionary component of fitness change, summing the local competitive advantages through which successive variants outcompete their contemporaries to maintain circulation against that moving immune baseline.
The virus population continually climbs a fitness seascape that sinks beneath it.
Fitness flux measures the rate of climb, even when no net altitude is gained, and cumulative fitness flux measures distance climbed, not absolute elevation.

We find that SARS-CoV-2 initially accumulated fitness flux rapidly, doubling every 5 months between Jan 2021 and Jun 2022, before slowing to doubling every 2.2 years from Jul 2022 to Sep 2026 ([@fig:time-vs-fitness-sarscov2]).
After initial spread of D614G [@korber2020tracking] in 2020, we observe a lull, followed by rapid growth in fitness in 2021 and 2022 with initial VOCs, Omicron and initial Omicron sub-lineages [@roemer2023sars], and then a slower, more steady pace since 2024.
There is a mix of large jumps in fitness (familiar examples like Delta and BA.1, but also more recently with JN.1) and smaller, more gradual step change.
Most clades remain roughly flat in fitness across their circulation, with the largest upward slopes occurring in long-lived paraphyletic clades (such as 20C, 21J and 24A) that accumulate undesignated sublineages.

:::figure{#fig:time-vs-fitness-sarscov2 component=time-vs-fitness dataset=sarscov2_clades regressions=2021.0-2022.5,2022.5-2026.75:below}
**Cumulative SARS-CoV-2 fitness flux.**
Empirical frequencies of SARS-CoV-2 clades are represented by vertical thickness and placement on the y-axis represents cumulative fitness flux estimated from multinomial logistic regression (MLR).
Gray lines are least-squares fits to the cumulative fitness flux over each labeled period, annotated with the implied doubling time.
All data is taken from the USA.
A toggle switches between time-varying and constant clade-fitness MLR.
:::

Seasonal influenza H3N2 shows a fundamentally similar pattern of emergence of new clades and their replacement of existing diversity.
However, H3N2 dynamics play out on a slower timescale ([@fig:time-vs-fitness-h3n2]).
Rather than SARS-CoV-2's months-scale doubling, H3N2 adapts much more slowly, doubling roughly every 8.8 years over the course of 2016 to 2026.
Greater coexistence of multiple co-circulating clades is also apparent relative to SARS-CoV-2.

:::figure{#fig:time-vs-fitness-h3n2 component=time-vs-fitness dataset=h3n2_clades regressions=2016.0-2026.75}
**Cumulative H3N2 fitness flux.**
Empirical frequencies of H3N2 clades are represented by vertical thickness and placement on the y-axis represents cumulative fitness flux estimated from multinomial logistic regression (MLR).
Gray lines are least-squares fits to the cumulative fitness flux over each labeled period, annotated with the implied doubling time.
All data is taken from the USA.
A toggle switches between time-varying and constant clade-fitness MLR.
:::

SARS-CoV-2 clade frequencies and fitnesses can be viewed as a phase portrait, plotting each clade's empirical frequency against its fitness relative to the daily population average ([@fig:frequency-vs-fitness-sarscov2]).
A clade emerges at low frequency and high relative fitness, sweeps up in frequency as its relative fitness declines toward the population average, peaks near a relative fitness of zero, and then falls back to low frequency as it is outcompeted.
Clades that start out with a greater advantage over the population average tend to sweep to higher maximum frequency than clades that start with less of an advantage.

:::figure{#fig:frequency-vs-fitness-sarscov2 component=frequency-vs-fitness dataset=sarscov2_clades}
**Frequency vs fitness phase portrait for SARS-CoV-2 clades.**
Each line traces a SARS-CoV-2 clade's trajectory over time through empirical frequency (x-axis, logit scale) and fitness relative to the daily population average (y-axis), estimated from multinomial logistic regression (MLR).
All data is taken from the USA.
A toggle switches between time-varying and constant clade-fitness MLR.
:::

### Fisher's fundamental theorem

Multistrain models that allow for antigenic evolution produce traveling waves in antigenic space [@bedford2012canalization].
More broadly, many mutations of small fitness effect create traveling fitness waves where the rate of advance toward higher fitness is proportional to the variance in fitness [@neher2013genealogies].
This is a consequence of Fisher's fundamental theorem of natural selection
$$\frac{d\bar{f}}{dt} = \mathrm{Var}(f),$$
where "the rate of increase in fitness of any organism at any time is equal to its genetic variance in fitness at that time" [@fisher1930genetical].

For the MLR-modeled trajectories themselves, $\phi(t) = \mathrm{Var}[f(t)]$ holds identically by construction.
Evaluating both quantities using empirical clade frequencies $x_i(t)$ instead tests how closely observed clade turnover follows deterministic selection at the inferred growth rates, with departures from the 1:1 line reflecting stochastic seeding, sampling noise or fitness misspecification.

We can investigate this relationship directly in SARS-CoV-2 ([@fig:sarscov2-variance-flux]), where we find that timepoints with larger variance in fitness $\mathrm{Var}[f(t)] = \sum_i x_i(t) \, (f_i(t) - \bar{f}(t))^2$ correlate well with timepoints with larger fitness flux $\phi(t) \approx \Delta \Phi(t) / \Delta t$.
In fact we find that the relationship closely follows the 1:1 expectation from Fisher's theorem (slope = 1.10, Pearson $r$ = 0.96).
Looking in detail at rate of fitness flux through time, we find a yearly average fitness flux of $20.5 \times 10^{-3}$ per-gen in 2021 followed by a reduction to $1.3\text{–}2.5 \times 10^{-3}$ per-gen across 2024–2026.
This shows that the rate of adaptation of SARS-CoV-2 has been slowing as low-hanging fruit of host adaptation is exhausted, leaving only Red Queen antigenic evolution to drive adaptation.

:::figure{#fig:sarscov2-variance-flux component=variance-vs-flux dataset=sarscov2_clades scalemax=40}
**Fitness variance and fitness flux in SARS-CoV-2.**
Fitness variance is compared to fitness flux, where each dot represents a daily timepoint.
A toggle switches between time-varying and constant clade-fitness MLR.
:::

Compared to SARS-CoV-2, influenza H3N2 shows generally lower rates of fitness flux, averaging $0.6 \times 10^{-3}$ per-gen from 2016 to 2026 ([@fig:h3n2-variance-flux]), again tracking fitness variance closely (slope = 0.95, Pearson $r$ = 0.81).
This is roughly 3 times lower than recent years of SARS-CoV-2 fitness flux.
Łuksza and Lässig previously estimated H3N2 fitness flux from a strain-level fitness model where strain fitness was based on predictors like epitope mutations and reported a mean rate of $1.5$ per-year [@luksza2014predictive].
Because they express fitness per year rather than per generation, we convert units by dividing by $G^2$, where $G = 365.25/\tau \approx 114$ is the number of generations per year (for $\tau = 3.2$ days).
This places their estimate at $\approx 0.1 \times 10^{-3}$ per-gen.

:::figure{#fig:h3n2-variance-flux component=variance-vs-flux dataset=h3n2_clades}
**Fitness variance and fitness flux in H3N2.**
Fitness variance is compared to fitness flux, where each dot represents a daily timepoint.
A toggle switches between time-varying and constant clade-fitness MLR.
:::

For both SARS-CoV-2 and influenza H3N2, the connection between fitness flux and fitness variance is clear.
This suggests from first principles that interventions that decrease variance in fitness across the virus population would be expected to slow adaptation, while interventions that increase variance would be expected to speed adaptation.
For example, vaccination that preferentially blocks emerging, higher-fitness variants would compress fitness differences across circulating strains and slow adaptation, whereas vaccination targeting older variants would widen the relative advantage of escaped variants and speed adaptation.

### Mutational fitness effects

A simple correlation of cumulative mutations against cumulative fitness flux will fail due to phylogenetic non-independence, and instead we rely on phylogenetic contrasts of parent and child lineages [@felsenstein1985phylogenies].
Pango lineages [@rambaut2020dynamic] provide a convenient granular and hierarchical nomenclature well suited to this.

We define Pango parent-to-child branches by finding mutations that accumulate between hierarchical Pango lineages.
Given estimates of per-lineage fitness, we also calculate the change in fitness between each parent and child.
As expected, we observe that Pango lineages are granular with parent-to-child changes in spike mutations, non-spike mutations and fitness being modest, with most branches adding only a handful of substitutions and shifting fitness by a small amount ([@fig:delta-hist]).

:::figure{#fig:delta-hist component=lineage-delta-histograms dataset=sarscov2_lineages predictors=spike,nonspike}
**Distributions of mutation and fitness change across SARS-CoV-2 lineage branches.**
Across all parent-to-child Pango lineage branches, the change in the number of spike substitutions, the change in non-spike substitutions, and the change in fitness.
Each bar is the fraction of branches in that bin; rare large founder jumps fall beyond the plotted range.
:::

We compare the change in fitness along each parent-to-child branch against the substitutions it acquired in different regions of the SARS-CoV-2 genome ([@fig:delta-genome]).
Spike S1 substitutions, and those in the receptor-binding domain (RBD) in particular, carry the strongest positive association with fitness gain, while ORF1ab and accessory gene substitutions show lower regression slopes and correlation coefficients.
Splitting branches into early and late periods shows that the fitness value of a given substitution is largest early and decays over time.

:::figure{#fig:delta-genome component=lineage-deltas dataset=sarscov2_lineages predictors=s1,rbd,orf1ab,accessory}
**Lineage-specific amino acid change versus lineage-specific fitness change across regions of the SARS-CoV-2 genome.**
Each point is one parent-to-child Pango lineage branch showing the change in the number of substitutions in a genome region (x) against the change in fitness (y), colored by daughter lineage emergence date from blue (2020) to red (2026), with a least-squares fit per panel.
The All / Early / Late toggle restricts to early (Jan 2020–Jun 2022) or late (Jul 2022 onward) branches.
:::

The marginal relationships in [@fig:delta-genome] cannot on their own establish which substitutions drive fitness.
A more evolved lineage accumulates more substitutions across the whole genome, so a region can correlate with fitness merely by co-varying with a genuinely causal region.
The moderate marginal association of ORF1ab substitutions is a case in point.
To isolate each region's independent contribution we fit a multiple linear regression of the change in substitution count across four non-overlapping genome regions to per-branch change in fitness ([@fig:delta-multiple]).
Once spike is controlled for, the largest positive signal sits in the RBD ($\beta$ = 0.070 per substitution, $p < 10^{-20}$), alongside a substantial contribution from the remainder of S1 ($\beta$ = 0.047, $p < 10^{-20}$) and a modest positive effect in accessory genes ($\beta$ = 0.016, $p = 2.6 \times 10^{-4}$), while the ORF1ab coefficient collapses to near zero ($\beta$ = $-0.003$, $p$ = 0.26).
The apparent positive marginal association of ORF1ab is therefore a confound of its co-occurrence with spike change rather than evidence that ORF1ab substitutions themselves raise fitness.
The four-region model explains most of the variance in per-branch fitness change ($R^2$ = 0.85), with predicted and observed changes falling along the 1:1 line ([@fig:delta-multiple]A, B).
Fitting the same four-region model locally through time with a Gaussian kernel over daughter lineage emergence date and in non-overlapping annual bins shows that the per-substitution effect of RBD mutations stays high through mid-2022 ($\beta \approx 0.08\text{–}0.09$) before declining through 2023–2026 ($\beta \approx 0.06 \to 0.01$), while non-RBD S1 stays near $0.02\text{–}0.06$ and ORF1ab and accessory contributions remain small throughout ([@fig:delta-multiple]C).

:::figure{#fig:delta-multiple component=lineage-deltas-model dataset=sarscov2_lineages}
**Multiple regression of fitness change on non-overlapping genome regions.**
An ordinary-least-squares fit of the change in fitness on the change in substitution count in four non-overlapping regions of the SARS-CoV-2 genome (spike RBD, spike S1 outside the RBD, ORF1ab, accessory) across all 390 unique parent-to-child Pango lineage branches.
(A) Model-predicted change in fitness (x) against observed change in fitness (y), colored by daughter lineage emergence date from blue (2020) to red (2026) with dashed 1:1 calibration line.
(B) Partial regression estimate for each genome region.
(C) Multiple-regression partial slopes through time.
Curves show locally weighted multiple-regression partial slopes with a Gaussian kernel ($\sigma = 0.35$ yr) over daughter lineage emergence date.
Curves are shaded with $\pm 1$ SE bands.
Overlaid are non-overlapping Jul–Jun annual partial slope estimates (points with 95% confidence intervals).
The All / Early / Late toggle refits (A) and (B) over all branches or the early (Jan 2020–Jun 2022) and late (Jul 2022 onward) subsets.
:::

### Predicting fitness effects

The core idea of comparing change in mutation count to change in fitness expresses a similar logic to McDonald–Kreitman tests [@mcdonald1991adaptive] where the key comparison is relative success of lineages bearing different mutation patterns.
This predictor-vs-growth-rate formulation [@kistler2022rapid] should be robust to many confounders that affect other measures of adaptation.

We compare our simple, non-parameterized predictor of relative spike S1 substitution count against two recent deep-learning proposals for scoring evolutionarily successful substitutions ([@fig:delta-predictors]).
These are EvEscape [@thadani2023learning] and protein-language-model semanticity [@hie2021learning], the latter reimplemented with pretrained and fine-tuned ESM-2 embeddings [@lin2023evolutionary] (see Methods).
ESM is fine-tuned to SARS-CoV-2 spike sequences from 2020 through 2022.
Both perform similarly to a plain count of spike S1 substitutions in disambiguating the fitness of co-circulating SARS-CoV-2 lineages.
Although estimating the benchmark fitness deltas via MLR requires extensive surveillance data, counting spike S1 substitutions itself uses no training data or fitted parameters, making it just as zero-shot as pretrained ESM-2 and pre-pandemic EvEscape.

:::figure{#fig:delta-predictors component=lineage-deltas dataset=sarscov2_lineages predictors=s1,evescape,esm_650M_pretrained,esm_650M_fine_tuned}
**Lineage-specific predictors versus lineage-specific fitness change.**
Each point is one parent-to-child Pango lineage branch: change in predictor value (x) against the change in fitness (y), colored by daughter lineage emergence date from blue (2020) to red (2026), with a least-squares fit per panel.
The All / Early / Late toggle restricts to early (Jan 2020–Jun 2022) or late (Jul 2022 onward) branches.
:::

To test whether these deep-learning scores add predictive signal beyond substitution counts, we also fit nested multiple regressions on the matched set of 221 branches with both EvEscape and ESM-2 scores.
Adding EvEscape, pretrained ESM-2 semanticity or fine-tuned ESM-2 semanticity to the four-region substitution-count model (or to RBD and non-RBD S1 counts alone) yields minimal gain in explained variance ($\Delta R^2 \le 0.004$ over four-region $R^2 = 0.89$, robust $p \ge 0.23$), whereas adding spike S1 count to any single deep-learning score substantially improves fit ($\Delta R^2 = 0.18\text{–}0.67$, robust $p < 10^{-5}$).

## Conclusions

Most measures of viral adaptation are indirect, diagnosing the presence of selection based on mutation patterns.
Here we instead read adaptation directly off the dynamics of variant frequencies, aggregating per-variant growth rates into the population's fitness flux.
This turns the tempo of adaptation into a single quantity that can be followed through time, placed on a common per-generation scale across pathogens and connected to first principles.
On this scale SARS-CoV-2 adapts rapidly, doubling in fitness roughly every 5 months during initial variant emergence in 2021 and early 2022, but decelerating towards a baseline flux since 2024, while seasonal H3N2 sustains a slower, steadier flux.
Importantly, these numbers are invariant to the choice of reference, carry interpretable per-generation units and connect back to epidemiological impact [@figgins2026frequency].

The generality of the approach rests on a single requirement: a way to bin genetic diversity into discrete, comparable variants.
For SARS-CoV-2 and influenza this comes off the shelf, with Nextstrain clades supporting the frequency and flux analysis and finer, hierarchically nested Pango lineages supporting the phylogenetic-contrast analysis of mutational effects.
Pathogens without an established nomenclature could be analyzed via automated methods that partition a tree into lineages [@mcbroome2024framework; @lefrancq2025learning].

Beyond describing historical adaptation, the per-branch contrast of mutation against fitness change yields a simple, interpretable account of which substitutions matter.
For SARS-CoV-2 the signal concentrates in spike (and particularly spike RBD) and a plain count of spike S1 substitutions disambiguates the relative fitness of co-circulating lineages about as well as recently proposed deep-learning escape and protein-language-model scores [@thadani2023learning; @hie2021learning].
This makes the mutation-to-fitness deltas a strong and transparent baseline for forecasting variant success, where a predictor that does not improve on counting spike substitutions has not yet justified its added complexity.

## Methods

### Sequence data

For SARS-CoV-2, we use curated "open" data from Nextstrain [@hadfield2018nextstrain] that draws from NCBI GenBank.
For influenza H3N2, we use data from GISAID [@shu2017gisaid].
In each case, the raw sequences are processed with Nextclade [@aksamentov2021nextclade] to assign Nextstrain clade and Pango lineage [@rambaut2020dynamic] to SARS-CoV-2 sequences and to assign subclade [@neher2026nomenclature] to influenza H3N2 sequences.
We filter out sequences with Nextclade overall QC status of "bad".
We additionally filter to sequences collected from the USA.
For SARS-CoV-2, we also filter per-clade collection-date outliers (such as misdated metadata and late reference-strain contamination) falling more than 60 days outside each clade's active circulation span (centered 14-day rolling count $\ge 10$ and frequency $\ge \min(1\%, 0.2 \times \text{peak})$; 7,758 sequences, 0.22%).
This leaves 3,582,136 total sequences across 61 clades for SARS-CoV-2 sampled between Jan 2020 and Sep 2026 and 50,734 total sequences across 35 clades for H3N2 sampled between Jan 2016 and Sep 2026.

### Multinomial logistic regression

We conducted multinomial logistic regression (MLR) using the evofr package ([github.com/blab/evofr](https://github.com/blab/evofr)), fitting all clades simultaneously in a single window for 61 clades across Jan 2020–Sep 2026 for SARS-CoV-2 and for 35 clades across Jan 2016–Sep 2026 for H3N2.
For both SARS-CoV-2 and H3N2, we include named clades with at least 50 sequences over the study period and drop rare, recombinant and unassigned sequences.

For the primary clade analysis, we use the anchored time-varying MLR model `TimeVaryingMLR` in evofr v0.3.0.
Each clade's daily growth rate is modeled as $f_i^{\mathrm{day}}(t) = \mu_i^{\mathrm{day}} + \delta_i(t)$, with logits anchored at the clade's count-weighted median sampling date to prevent intercept underflow across multi-year spans.
The temporal deviation $\delta_i(t)$ is placed on a piecewise-linear basis with knots every 90 days across that clade's observed circulation window and given a Matérn-3/2 Gaussian process prior with a 180-day length scale and marginal standard deviation $\sigma_\delta = 0.003$ per day.
Each basis is orthogonalized against $\mu_i^{\mathrm{day}}$ under sequence count weights and tapered back to zero over 60 days outside the clade's observed span so extinct clades do not drift.
We chose $\sigma_\delta = 0.003$ per day by cross-validation across 14-, 60- and 120-day held-out blocks, where it improves held-out likelihood across all three timescales in both viruses.
We fit the model with NUTS in NumPyro, alongside parallel constant-fitness fits with $\delta_i(t) = 0$ ([@tbl:varying-vs-constant]).

:::table{#tbl:varying-vs-constant .small}
**Comparison of constant- and time-varying clade-fitness MLR models.**
Summary metrics across the full study span for SARS-CoV-2 and seasonal influenza H3N2.
Active-clade frequency RMSE is evaluated over all clade-date observations with empirical frequency >1%. Doubling times are fit over Jan 2021–Jun 2022 and Jul 2022–Sep 2026 for SARS-CoV-2 and Jan 2016–Sep 2026 for H3N2.

| Metric | SARS-CoV-2 constant | SARS-CoV-2 varying | H3N2 constant | H3N2 varying |
|:---------------------------------|-----:|-----:|-----:|-----:|
| Active-clade RMSE                | 5.6% | 2.9% | 7.7% | 5.9% |
| Cumulative flux $\Delta\Phi$     | 3.63 | 3.98 | 0.63 | 0.80 |
| Mean flux ($\times 10^{-3}$/gen) | 5.86 | 6.42 | 0.47 | 0.64 |
| Doubling time (early/late)       | 5.1 mo / 2.7 yr | 5.1 mo / 2.2 yr | 10.8 yr | 8.8 yr |
| Variance vs flux slope           | 1.01 | 1.10 | 0.96 | 0.95 |
| Variance vs flux $r$             | 0.94 | 0.96 | 0.75 | 0.81 |
:::

We use generation time $\tau$ of 5.0 days for pre-Omicron SARS-CoV-2 following [@ferretti2020quantifying; @ganyani2020estimating; @hart2022generation], 3.2 days for post-Omicron SARS-CoV-2 following [@park2023inferring; @chan2026estimating] and 3.2 days for seasonal influenza H3N2 following [@cowling2009estimation; @vink2014serial; @chan2025estimating].
In the constant-fitness SARS-CoV-2 fits, per-day growth rates are converted piecewise around the 50%-Omicron crossover rate so that pre-Omicron differences scale by 5.0 days and Omicron differences scale by 3.2 days, independent of the pivot clade.
In the time-varying clade fits, daily relative growth rates are scaled by the frequency-weighted mean generation time $\bar{\tau}(t)$ on each day, and cumulative fitness flux $\Phi(t)$ is integrated by the trapezoidal rule anchored to the founding clade (WT for SARS-CoV-2 and B for H3N2).
In both constant- and time-varying analyses, mean fitness, fitness variance $\mathrm{Var}[f(t)]$ and cumulative fitness flux $\Phi(t)$ are evaluated using empirical rolling clade frequencies (7-day for SARS-CoV-2 and 14-day for H3N2) rather than MLR-modeled frequencies, with instantaneous fitness flux $\phi(t)$ estimated by centered finite differences of $\Phi(t)$ over 14-day windows for SARS-CoV-2 and 60-day windows for H3N2.

At first order, the fitness $f_i = \tau \, f_i^{\mathrm{day}}$ is the log ratio of reproduction numbers between variant $i$ and the pivot, $\mathrm{log}(R_i / R_{\mathrm{pivot}})$.
Only the mean generation interval $\tau$ enters at this order.
The shape of the generation-interval distribution enters at second order, informed by the interval's variance and absolute per-day growth rates rather than $f_i^{\mathrm{day}}$.
Because the frequency data identify only this relative rate, the second order correction cannot be estimated from frequency dynamics alone.
The per-generation multiplicative fitness $\mathrm{exp}(f_i) = 1 + s_i$ therefore equals the reproduction-number ratio $R_i / R_{\mathrm{pivot}}$ under a fixed (point) generation interval and is an upper bound under a realistically dispersed interval [@wallinga2006generation], for which the fuller frequency-to-reproduction-number conversion is given in Figgins and Bedford [@figgins2026frequency].

We conduct a parallel single-window constant-fitness MLR analysis of SARS-CoV-2 Pango lineages across Jan 2020–Sep 2026.
Because sequencing volume declines sharply over time while lineages are hierarchically nested, rather than collapsing rare lineages into a shared "other" we roll each lineage up into its parent unless it reaches at least 1% peak 28-day rolling frequency and has at least 100 sequences, repeating until every retained lineage clears both criteria.
To keep chronic-infection saltations from rolling into extinct ancestors, roll-up is blocked across temporal gaps exceeding 365 days.
Remaining unassigned or blocked sequences are dropped, and the same active-circulation collection-date filter is applied post-collapse.
This leaves 406 lineages across 3,582,234 sequences for SARS-CoV-2, fit with a diagonal mass matrix in NUTS.
Rationale for specific collapse cutoffs is available at [github.com/blab/fitness-flux/tree/main/inclusion-thresholds](https://github.com/blab/fitness-flux/tree/main/inclusion-thresholds).
This Pango lineage analysis gives similar fitness flux estimates to the clade-level analysis, with a 5.0-month early doubling time and a 1.6-year late doubling time.

### Lineage mutation counts and branch contrasts

To relate change in fitness to change in genotype, we count amino-acid substitutions per Pango lineage and compare each lineage against its parent.
Per-lineage substitution counts are read from the Nextclade SARS-CoV-2 reference tree at [nextstrain.org/nextclade/nextstrain/sars-cov-2/wuhan-hu-1/orfs](https://nextstrain.org/nextclade/nextstrain/sars-cov-2/wuhan-hu-1/orfs), in which each tip corresponds to a Pango lineage.
For each lineage we count substitutions relative to the Wuhan-Hu-1 reference.
We tally these by region: the spike S1 subunit, the receptor-binding domain (RBD, 319–541) within S1, ORF1ab, and the accessory and structural genes (ORF3a, E, M, ORF6, ORF7a, ORF7b, ORF8, N).

We then form parent-to-child branches between hierarchically nested Pango lineages.
Each retained lineage's parent is its closest retained ancestor, excluding multi-year contrasts exceeding 2 years between parent and daughter emergence.
This produces 390 unique parent-to-child branches with mutation counts and single-window MLR fitness estimates on both endpoints.
For each branch we record the change in substitution count in each genome region, the change in fitness (taken directly as the difference in single-window MLR fitness), and the daughter lineage's emergence date (5th percentile of its post-QC collection dates).
These unique per-branch deltas in mutation count and fitness are the unit of the mutational-fitness analyses.
To track genomic fitness effects through time, we fit the four-region multiple regression both locally at monthly grid points using Gaussian kernel weights ($\sigma = 0.35$ yr) over daughter emergence date with heteroskedasticity-robust (HC1) sandwich standard errors and separately within non-overlapping Jul–Jun annual bins aligned to the July 2022 split (with 95% Student-$t$ confidence intervals).

### Mutational fitness predictors

We compare the per-branch substitution counts above against two externally proposed predictors of mutational fitness, each reduced to a per-lineage value and contrasted across the same parent-to-child branches. EvEscape [@thadani2023learning] combines a variational-autoencoder fitness model with residue accessibility and biochemical dissimilarity to score spike mutations.
We use the precomputed all-strain EvEscape scores released at [evescape.org/data](https://evescape.org/data) and take each Pango lineage's score as the mean EvEscape across the sequences assigned to that lineage.

Semanticity follows the semantic-change measure of Hie et al. [@hie2021learning], reimplemented with ESM-2 [@lin2023evolutionary].
Each Pango lineage's spike amino-acid sequence is embedded with the 650M-parameter ESM-2 model (`esm2_t33_650M_UR50D`), taking the CLS-token representation of the final (33rd) layer as a 1280-dimensional sequence embedding.
We embed lineages with both the released pretrained weights and weights fine-tuned under a masked-language-model objective (15% of residues masked) for one epoch (AdamW, learning rate $5 \times 10^{-5}$) on roughly 16,000 SARS-CoV-2 spike sequences collected from 2020 through 2022.
Fine-tuning and embedding code is available at [github.com/blab/embedded-pathways](https://github.com/blab/embedded-pathways).
The semanticity of a branch is the Euclidean distance between its child and parent lineage embeddings.

### Reproducibility

The workflow to reproduce data, analyses and manuscript is available at [github.com/blab/fitness-flux](https://github.com/blab/fitness-flux).
SARS-CoV-2 sequence data were sourced from publicly available open data in NCBI GenBank and so this side of the workflow is easily runnable.
However, influenza H3N2 sequence data was collected from GISAID and these data are not allowed to be reshared and consequently the influenza side of the workflow is unfortunately not reproducible without separately providing GISAID data.

## Acknowledgments

We thank Jumpei Ito, Michael Lässig, Erick Matsen, Richard Neher, Cécile Viboud and members of the Bedford Lab for helpful feedback.
SARS-CoV-2 analyses are based on open data in GenBank.
We gratefully acknowledge the researchers and data contributors who collected the specimens, generated and deposited the raw sequence data and metadata into NCBI GenBank.
Influenza analyses are based on GISAID data.
We gratefully acknowledge all data contributors, i.e., the Authors and their Originating laboratories
responsible for obtaining the specimens, and their Submitting laboratories for generating the
genetic sequence and metadata and sharing via the GISAID Initiative, on which this research is
based.
TB was funded as a Howard Hughes Medical Institute Investigator.
This research was supported in part by grant NSF PHY-2309135, the Gordon and Betty Moore Foundation grant no. 2919.02, and the Chan Zuckerberg Initiative DAF grant to the Kavli Institute for Theoretical Physics (KITP).

## Competing interests

TB is founder and director of Maracot Inc. and holds equity in the company. Maracot Inc. did not fund and had no role in this work.
