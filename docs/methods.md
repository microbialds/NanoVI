# NanoVI methods

This document specifies how NanoVI estimates species abundances from full-length 16S Nanopore reads, which components derive from Emu and which are native to NanoVI, the empirical rationale behind each default and option, how the GTDB reference database is built, and the methodological scope of the estimator. The output files are described in [output.md](output.md), and every process with the parameter that switches it on is shown in [workflow.md](workflow.md).

**Summary.** NanoVI scores each read against the species it aligns to with Emu's CIGAR-based read score, and estimates species abundances with a Bayesian Dirichlet-categorical model fitted by mean-field variational inference, paired with iterative pruning of low-abundance species. Its point estimates match those of Emu's EM: the two estimators agree to three decimals on simulated communities and within 0.002 in group L1 on mock communities. With its unclustered GTDB r226 reference, NanoVI achieves lower composition error than Emu with Emu's default database across all 13 mock communities tested; on a shared reference database the two estimators agree closely, showing that the reference database drives the accuracy gain. The variational posterior yields read-count sampling intervals and a per-species ambiguity diagnostic (`shared_read_fraction`). Species whose 16S genes are identical cannot be separated by 16S amplicon sequencing; the output names them, and an optional table groups species that a sample cannot separate together with their summed abundance (section 7). Additional opt-in outputs write each read's species probabilities (section 6), a cell-level table adjusted for 16S copy number (section 11) and an HTML/PDF run report (section 12), while an optional build rule cleans the database of 16S sequences shared across genera (section 10); under default settings these optional outputs remain inactive.

## 1. Pipeline architecture

| Step | Tool | Default operation |
|---|---|---|
| FILTER_READS | fastplong 0.7.0 | Keeps reads of 500-2,000 bp (`--min_length`, `--max_length`). The quality filter is off (`--disable_quality_filtering`); `--min_quality Q` turns on fastplong's mean-quality filter (`--mean_qual Q`) |
| INDEX_DB | minimap2 2.31 | Indexes the database's `species_taxid.fasta` with `-x map-ont -k 21`, once; the index is cached under a name that records the FASTA's MD5, the preset, k and the minimap2 version |
| IDENTICAL_16S | `bin/identical_16s.py` | Only when the run has no table to use (a database without `identical_16s.tsv`, or a `--taxonomy_tsv` other than the database's own): the species of each genus that share an identical 16S (section 10), built once and cached beside the index |
| ALIGN_READS | minimap2 2.31, samtools 1.24 | `minimap2 -ax map-ont -N 3 -p 0.9 -K 500M -k 21`: the primary alignment and up to 3 secondary alignments scoring at least 90% of it; BAM output |
| LIKELIHOOD | `bin/read_likelihood.py` | The sample's error profile and each read's score against each candidate species (section 2) |
| RUN_VI | `bin/estimate_abundance.py` | Abundances by variational inference with pruning (sections 3-4); `--estimator em` runs Emu's EM instead (section 5). With `--read_assignments`, each read's probabilities (section 6); with `--ambiguity_groups`, the groups (section 7) |
| WRITE_OUTPUT, GENERATE_PHYLOSEQ_TABLES | `bin/write_abundance_table.py`, `bin/generate_phyloseq_tables.py` | Per-sample tables with lineage, counts, `identical_16s_species` and `shared_read_fraction` (section 6), and the group and cell-level tables when their options are on (sections 7, 11); consolidated phyloseq tables |
| REPORT | `bin/nanovi_report.py` | With `--report`: an HTML site and a PDF from the published tables (section 12) |

[workflow.md](workflow.md) has a diagram of each command, with the parameter that
switches each step or output on, and the container image of each process.

## 2. Alignment read score

The read score is Emu's (Curry et al., *Nature Methods* 2022), unchanged; the code is
adapted from Emu's (`bin/likelihood.py`, credited in the README and
`THIRD_PARTY_LICENSES`).

**Error profile.** Over the sample's primary mapped alignments (excluding secondary and
supplementary alignments, as in Emu), count insertions $n_I$, deletions $n_D$,
soft-clipped bases $n_S$ and mismatches $n_X = \mathrm{NM} - n_I - n_D$ (NM is the edit
distance minimap2 reports). Each operation's share is

$$
p_o = \frac{n_o}{n_I + n_D + n_S + n_X}, \qquad o \in \{I, D, S, X\}.
$$

An operation with no count in the sample is dropped from the profile, and an alignment
that uses it gets no score.

**Score of an alignment.** For alignment $a$ of read $r$, with operation counts
$n_o(a)$ and aligned length $L(a) = n_M(a) + n_I(a) + n_D(a) + n_S(a)$ (M, I, D and S
CIGAR operations, with hard clips H on supplementary alignments counted alongside S),

$$
\ell(a) = \frac{L_{\max}(r)}{L(a)} \sum_{o} n_o(a) \, \ln p_o ,
$$

where $L_{\max}(r)$ is the longest aligned length among all of the read's alignments.
The read's score for species $s$ is its best alignment to any reference sequence of
$s$: $\ell_{rs} = \max_{a \in A(r,s)} \ell(a)$. Species the read does not align to have
no score (zero likelihood).

This is a pseudo-likelihood: matches are unscored, and the scaling by
$L_{\max}/L(a)$ penalises shorter alignments in proportion. An uncalibrated per-base error model with
matches was evaluated and omitted (section 9).

$R$ below is the number of reads with at least one scored alignment. Reads with no
scored alignment are reported as `Unassigned`.

## 3. Generative model and variational inference

**Model.** Let $S$ be the number of species with at least one scored read in the sample
and $\pi = (\pi_1, \dots, \pi_S)$ their relative abundances among the reads. With
$\alpha_0$ = `--alpha_prior` (default 1):

$$
\pi \sim \mathrm{Dirichlet}\!\left(\tfrac{\alpha_0}{S}, \dots, \tfrac{\alpha_0}{S}\right), \qquad
z_r \mid \pi \sim \mathrm{Categorical}(\pi), \qquad
p(x_r \mid z_r = s) \propto e^{\ell_{rs}} ,
$$

where $z_r$ is the species read $r$ came from. The prior adds $\alpha_0 = 1$
pseudo-read in total, whatever $S$.

**Mean-field updates.** NanoVI approximates the posterior by
$q(\pi, z) = q(\pi) \prod_r q(z_r)$, with $q(\pi) = \mathrm{Dirichlet}(\alpha)$ and
$q(z_r = s) = \phi_{rs}$, and alternates the coordinate-ascent (CAVI) updates

$$
\phi_{rs} = \frac{\exp\!\big(\ell_{rs} + \psi(\alpha_s) - \psi(\textstyle\sum_j \alpha_j)\big)}
{\sum_{t} \exp\!\big(\ell_{rt} + \psi(\alpha_t) - \psi(\textstyle\sum_j \alpha_j)\big)}, \qquad
\alpha_s = \frac{\alpha_0}{S} + \sum_r \phi_{rs},
$$

where $\psi$ is the digamma function and the sums over $t$ run over the read's
candidate species. The evidence lower bound

$$
\mathcal{L} = \sum_{r,s} \phi_{rs}\big(\ell_{rs} + \mathbb{E}_q[\ln \pi_s] - \ln \phi_{rs}\big)
+ \ln B(\alpha) - \ln B(\alpha_0/S) + \sum_s \big(\tfrac{\alpha_0}{S} - \alpha_s\big)\mathbb{E}_q[\ln \pi_s],
$$

with $\mathbb{E}_q[\ln \pi_s] = \psi(\alpha_s) - \psi(\sum_j \alpha_j)$ and
$\ln B(\alpha) = \sum_s \ln\Gamma(\alpha_s) - \ln\Gamma(\sum_s \alpha_s)$, is computed
as a monotonicity check on the first iteration, every 100 iterations and on the last (a fall of more
than $10^{-9}|\mathcal{L}|$ between two computed values prints a warning); convergence uses the
parameter criterion below.

**Start and stop.** The first fit starts from $\alpha_s = \alpha_0/S + R/S$ (reads spread
evenly). The loop stops when the largest change in posterior mean abundance between
iterations, $\max_s |\Delta\, \alpha_s / \sum_j \alpha_j|$, is below `--vi_tolerance`
($10^{-7}$), or after `--vi_max_iterations` (1,000) iterations. Stopping on parameter change
avoids premature termination on high-depth samples where relative ELBO increments shrink after a few
iterations.

The likelihood is stored as padded reads × candidates arrays (a read's candidates come
from its primary, up to $N$ secondary and any supplementary alignments, so they are few), so memory grows linearly with the number of reads: 58 MB compared with 24 GB for a dense matrix at 200,000 reads over 2,000 species, with identical
results.

## 4. Pruning and reported abundances

**Pruning.** After each fit, species whose posterior mean $\mathbb{E}_q[\pi_s] =
\alpha_s / \sum_j \alpha_j$ is below

$$
\tau = \begin{cases} \max(1/R,\ m) & R \le 1{,}000 \\ \max(10/R,\ m) & R > 1{,}000 \end{cases}
$$

are removed, with $m$ = `--min_abundance` (0.001), and the rest are refitted with a new
prior $\alpha_0/S'$ over the $S'$ survivors, starting from their expected read counts.
This repeats until no species is below $\tau$. The 1/R and 10/R terms are Emu's rule;
with the default $m$ the threshold is 1/R up to 1,000 reads, 10/R up to 10,000 reads and
0.1% above, so nothing below 0.1% is reported at any depth. After 10 prunings the loop
fits once more and stops, with a warning if species remain below $\tau$; if every
species falls below $\tau$, the most abundant one is kept.

**Reported abundances.** The reported abundance of species $s$ is its posterior mean,
renormalised over the reported species. Reads whose candidate species were all pruned
(every $\phi_{rs}$ on a reported species is zero) are tallied in the `Below detection`
row without redistributing their mass across surviving species. Estimated counts are
abundance × ($R$ − reads below detection), rounded by largest remainder so that they
add up exactly.

**Detection limit.** Pruning thresholds govern empirical detection sensitivity. On simulated
communities, species outside near-neighbour pairs were detected in at least 90% of
cases from 1-2 reads at 1,000 reads (the 1/R threshold), 11-20 reads at 10,000 reads
and 51-100 reads at 50,000 reads (the 0.1% floor). Disabling pruning detects species from 1-2 reads
at every depth while introducing hundreds of false-positive species.

## 5. Relation to expectation-maximisation in Emu

Emu estimates $\pi$ by expectation-maximisation:

$$
\phi_{rs} = \frac{\pi_s e^{\ell_{rs}}}{\sum_t \pi_t e^{\ell_{rt}}}, \qquad
\pi_s = \frac{1}{R}\sum_r \phi_{rs}.
$$

The variational update replaces $\ln \pi_s$ by $\psi(\alpha_s) - \psi(\sum_j \alpha_j)$.
Since $e^{\psi(x)} \approx x - \tfrac12$ for $x$ above a few, this behaves like EM on
expected counts shifted by $\alpha_0/S - \tfrac12$: the two differ only for species with
a handful of expected reads, and pruning removes those (the threshold is at least one
read). Across simulated communities the two estimators agree to three decimals on every
sample, and across mock communities they agree within 0.002 in identical-16S group L1, with
0-1 false-positive group apart; on shared alignments, NanoVI's VB, NanoVI's EM and Emu
3.6.2 report the same false-positive species. The Bayesian
formulation supplies the posterior summaries used in section 6 while matching maximum-likelihood point estimates.

`--estimator em` runs Emu's EM loop (`bin/em_estimator.py`, adapted from Emu): start
from $\pi_s = 1/S$; inner loops of at most 20 iterations until
$\sum_s |\Delta \pi_s| < 5 \times 10^{-4}$, repeated until the log-likelihood rises by
less than `--vi_elbo_threshold` ($10^{-4}$); then one pruning below 1/R (10/R above
1,000 reads) and a refit, and, if `--min_abundance` is higher, a second cut at it and a
refit. It serves as the maximum-likelihood baseline for direct estimator comparison.

## 6. Posterior summaries, sampling intervals and per-read probabilities

**`shared_read_fraction`** (always written). From the final fit, over the
reported species $\mathcal{R}$, let $\tilde\phi_{rs} = \phi_{rs} / \sum_{t \in \mathcal{R}}
\phi_{rt}$. A read is shared for species $s$ when another reported species takes at
least 1% of it ($0 < \tilde\phi_{rs} \le 0.99$). Then

$$
f_s = \frac{\sum_r \phi_{rs}\, \mathbf{1}[0 < \tilde\phi_{rs} \le 0.99]}{\sum_r \phi_{rs}} ,
$$

the share of the species' expected reads that it splits with another reported species
(`shared_read_fraction` = $f_s$).
With `--estimator em` the responsibilities are EM's final $\phi_{rs}$ over the reported
species, so the column means the same. It is computed per row of the
table: when a row sums several tax IDs (`--binomial_names`, or a repeated name), $\tilde\phi$
in the indicator is the read's share on the whole row, so reads split only among those
tax IDs are not shared (RUN_VI reads the rows from `taxonomy.tsv`).
It flags estimates affected by close-relative ambiguity (AUC 0.75, 0.84 and
0.79 at 1,000, 10,000 and 50,000 reads); above 0.1, interval coverage was at most 0.6 at
1,000 reads and 0.13 at 10,000. Computing the mean-field summaries costs 0.09 s per sample at
10,000 reads.

**Sampling intervals** (`--credible_intervals`, VB only, off by default). The
mean-field marginal of a reported species (or of a row $g$ that sums several tax IDs) is

$$
\pi_g \sim \mathrm{Beta}\big(\alpha_g,\ A - \alpha_g\big), \qquad A = \sum_{s \in \mathcal{R}} \alpha_s ,
$$

and `ci_lower`, `ci_upper` are its 2.5% and 97.5% quantiles. These describe the
sampling uncertainty of the read counts only. They shrink as $1/\sqrt{R}$, while the
error from assigning reads between close relatives remains constant across read depth, so their coverage of the
true abundance falls with depth:

| | 1,000 reads | 10,000 reads | 50,000 reads | 10,000, pair members |
|---|---|---|---|---|
| mean-field (shipped) | 0.93 | 0.81 | 0.38 | 0.42 |
| read bootstrap (100 resamples) | 0.90 | 0.79 | 0.39 | 0.41 |
| collapsed Gibbs (exact posterior) | 0.93 | 0.81 | 0.39 | 0.42 |

(95% intervals across species outside near-neighbour pairs except the last column.)
The three methods agree closely, showing that the mean-field approximation matches the exact Dirichlet-multinomial sampling posterior while omitting close-relative assignment ambiguity. They are therefore
reported opt-in as read-count sampling intervals.

**Per-read probabilities** (`--read_assignments`, off by default). The same final
responsibilities, written per read: for every read that passed the length filter, each
row $g$ of the table with $\sum_{s \in g} \phi_{rs} \ge 0.01$ and that sum, then
`Below detection` $= 1 - \sum_{s \in \mathcal{R}} \phi_{rs}$ (exactly 1 for the reads
whose species were all pruned) and `Unassigned` (probability 1) for the reads with no
scored alignment. The 0.01 threshold matches the cutoff `shared_read_fraction` uses when testing whether
other rows together take 0.01 of a read. Summed over the file, a row's
probabilities give its expected reads, less what falls below 0.01. Other outputs remain unchanged;
LIKELIHOOD then also keeps the read names in its scores file. On 200,000
synthetic reads over 2,000 species RUN_VI took 6.8-7.0 s and 199 MB with the file,
compared with 4.1-4.3 s and 153 MB without it.

## 7. Ambiguity groups

Where species have identical or nearly identical 16S genes, their reads score about the
same against each, the fit splits them by abundance, and one member of a pair can take
most of the reads or all of them (section 13). `--ambiguity_groups` (off by default)
reports such rows together, with the sum the reads support, in a separate
per-sample table; the species table does not change.

**Rule.** For two rows $a$ and $b$ of the table, from the final fit (VB's $\phi$ or EM's
responsibilities, summed over each row's tax IDs, so `--binomial_names` merges rows
first),

$$
f_a(b) = \frac{1}{E_a} \sum_r \phi_{ra}\, \mathbf{1}\big[\tilde\phi_{rb} \ge 0.01\big],
\qquad E_a = \sum_r \phi_{ra},
$$

the share of $a$'s expected reads on reads that $b$ takes at least 0.01 of
($\tilde\phi$ as in section 6, among the reported rows). $a$ and $b$ are linked when
they are in the same family of `taxonomy.tsv` (compared with the ranks above it) and
$\max(f_a(b), f_b(a)) \ge \tau = 0.25$; the maximum catches a small row whose estimate
rests on reads it shares with a large one. A group is a connected component of the
links, so every row is in exactly one group (alone when it links to nothing) and every
group lies inside one family. A row with no family links to nothing. A group reports
the summed abundance and counts, its lowest common rank, $\max f$ among its members, its
own `shared_read_fraction` (reads split with rows outside the group) and, with
`--credible_intervals`, an interval from the members' summed $\alpha$. It also lists
the species that share an identical 16S with a member in the database and are not
reported (`identical_16s_relatives`): the fit cannot group them, since pruning removed
them, but the group may contain them.

**Validation** (`-N 3`, merged unclustered GTDB database). Across 92 simulated communities the group table's L1, against the truth summed over the
same groups, was 0.075 compared with the species table's 0.132 (lower on 83, higher on none),
and 0.0096 when the listed relatives' truth counts towards their group; the
*E. coli* / *E. fergusonii*, *Bacillus* and *Streptococcus* groups were within 25% of
their truth in all 152 cases where they formed (73, 45 and 34 samples). As a trade-off, 1.5 of the 12.1 species
per sample that the species table had within 25% of the truth went into a group, and
separable pairs were grouped where one member was much rarer (*Klebsiella* in 22 of 40
log-distributed samples). On 13 sequenced mocks, L1 fell from 0.352 to 0.326, concentrated
on the three R9.4.1 mocks. Without the family rule, 7 of the 18 mock groups crossed
a genus, each through a false-positive species that carries one of the cross-genus
sequences of section 10, and every one of them also crossed a family (in this database
every cross-genus group did; a group of two genera of one family, such as *Escherichia*
and *Shigella* in an NCBI-style taxonomy, still forms); the rule removes them, changes mean L1 by at most 0.0006 and
leaves those species as rows of their own (3.54 false-positive rows per mock,
compared with 2.85 without the rule and 5.15 in the species table). τ = 0.2 scored marginally
lower while merging more resolved species (1.8 per sample) and forming more cross-genus groups;
τ = 0.3 gave up most of the mock gain (0.337). The group intervals covered 0.69 of
the group truths at 10,000 reads, compared with 0.26 for their members' intervals.

Groups are formed from each sample's reads, so two samples can group the same species
differently; the consolidated tables, `collapse-taxonomy` and `combine-outputs` use the
species tables only.

## 8. Algorithmic comparison with Emu

| Component | Emu 3.6.2 | NanoVI | Rationale |
|---|---|---|---|
| Read filtering | none | length 500-2,000 bp; quality filter off | Mean-quality filters change little on real data while distorting composition where reads are removed unevenly |
| Alignment | minimap2 `-ax map-ont -N 50 -p .9 -K 500M`, k 15, index built every run | `-N 3 -p 0.9 -K 500M`, k 21, index cached | On simulated communities -N 3 yielded the lowest species L1 on the unclustered GTDB database, with more false-positive species than -N 50 (1.6 vs 0.25 per sample, false-positive abundance 0.005 vs 0.001); on mocks -N 50 removed 1-3 false-positive species per sample, lowered L1 on R9.4 Zymo mocks and raised L1 on the Emu gut mock; -N 3 reduces alignment cost, and k 15 requires 1.9-3.2 times the alignment CPU of k 21 |
| Error profile | primary mapped alignments | primary mapped alignments | Including secondary alignments changed nothing at 1k/10k reads and slightly increased error at 50k |
| Read score | CIGAR pseudo-likelihood | CIGAR pseudo-likelihood | Retained directly from Emu |
| Estimator | EM (point estimate) | mean-field VB with a Dirichlet prior; EM available | Matching point estimates, plus the posterior summaries in section 6 |
| Convergence | log-likelihood change | largest change in posterior mean < 1e-7 | Runs to the fixed point at every sample size |
| Pruning | 1/R, 10/R above 1,000 reads | 1/R, 10/R above 1,000 reads, with a 0.1% floor (`--min_abundance`) | Lower floors at 50k reads raise recall by 0.05-0.07 while adding 2-8 false-positive species |
| Reads that lose all species | omitted | `Below detection` row | Accounts explicitly for every filtered read |
| Extra outputs | none | `shared_read_fraction`, `identical_16s_species`, phyloseq tables; optional sampling intervals, per-read probabilities, ambiguity groups, cell-level table and run report | Ambiguity diagnostics, cohort matrices and reproducible reporting |
| Database | rrnDB + NCBI 16S RefSeq, NCBI taxonomy | GTDB r226 `ssu_all`, all distinct sequences per species, GTDB taxonomy (section 10) | Full species representation drives accuracy gains over Emu's default database |

**Accuracy against Emu and other tools** (13 mock samples at 10,000 reads;
identical-16S group L1 / false-positive groups per sample): NanoVI on its GTDB
database 0.333 / 3.6; Emu on its database 0.415 / 1.2; Emu on NanoVI's database
(5 samples) 0.321 / 2.6; NanoVI on Emu's database 0.413 / 2.9; EPI2ME wf-16s in minimap2
mode 0.494 / 16.0; NanoCLUST (12 Zymo mocks) 0.543 / 2.9; Kraken2 + Bracken 0.811 / 25.0.
NanoVI as shipped had lower group L1 than Emu as shipped on all 13 samples (mean
difference 0.083). On the same database the two give similar L1, and Emu reports 1-2
fewer false-positive groups; given the same alignments they report the same false
positives, reflecting Emu's alignment settings (-N 50, k 15).

**Runtime.** Alignment accounts for 96-99.9% of the CPU time for both tools. As shipped,
Emu used 1.4-3.2 times the CPU of NanoVI on two mock samples (870 vs 2,750 and 5,097
vs 7,077 CPU s for NanoVI vs Emu), even with NanoVI's 4.7-fold larger database; at Emu's alignment settings on the same
database their runtimes match. The speedup comes from -N 3 and k 21.

## 9. Default parameter rationale

The table below summarises each default setting and optional module together with its empirical validation across simulated and sequenced mock communities.

| Setting | Default | Validation summary |
|---|---|---|
| Quality filter | off (length only) | Q10 and Q15 changed mock species L1 by less than 0.008 and the false-positive count by at most one species; on simulations, high cutoffs removed reads unevenly across species (R10.4.1 even, genus L1 0.005 → 0.035 at Q33) |
| Tool versions | fastplong 0.7.0, minimap2 2.31 | Compared with fastplong 0.2.2 and minimap2 2.24: identical detected species on every mock sample, species L1 within 0.0004, assigned reads within 3 per 10,000 |
| Secondary alignments | `-N 3` | Simulations: species L1 0.130 / 0.143 / 0.182 at -N 3 / 10 / 50 on the unclustered database (genus L1 0.008 / 0.012 / 0.046), while false-positive species fall (1.6 / 0.5 / 0.25 per sample) because at -N 50 GTDB's cross-genus identical copies occupy alignment slots and shift reads across species. Mocks: -N 50 removes 1-3 false-positive species per sample, lowers species L1 on R9.4 Zymo mocks (−0.05, −0.08), changes it by less than 0.003 on R10.4.1 mocks, raises it on the Emu gut mock (+0.04) and drops one gut species in five samples. -N 3 also minimises alignment CPU |
| Error profile | primary alignments | Including all alignments changed no metric at 1k or 10k reads and increased species L1 by +0.0008 at 50k |
| Read score | Emu's | An uncalibrated per-base score raised recall on simulations (10k even: 0.990 vs 0.950) while adding false positives on mocks (L1 −0.004 to +0.012, 0-2 additional false-positive species) |
| Identity and aligned-length filters | none | Identity ≥ 97% removes 93% of R9.4.1 reads and every read of the two R9.4 published mocks; an aligned-length minimum of 1,000-1,400 bp yielded no accuracy improvement |
| Unknown-taxon component | none | An uncalibrated background component removed reads of out-of-database species at only 0.9-1.8 times the rate of in-database reads and misassigned 14-35% of reads as unknown on mocks whose species were all present in the database |
| Estimator | VB (`em` available) | VB and EM agree to three decimals on simulations and within 0.002 in group L1, 0-1 false-positive group apart, on mock samples |
| Prior, convergence | α₀ = 1, tolerance 1e-7, ≤ 1,000 iterations | The estimator runs to its fixed point; α₀ = 1 pseudo-read in total affects only species with very few reads (section 5) |
| Pruning and floor | Emu's 1/R, 10/R rule; `--min_abundance` 0.001 | Disabling pruning reported 94-409 species on mocks; floors of 1e-4 or 0 at 50k reads raised recall by 0.05-0.07 while adding 2-8 false-positive species |
| Intervals | off (`--credible_intervals`) | 95% sampling interval coverage 93% / 81% / 38% at 1k / 10k / 50k reads (section 6) |
| `shared_read_fraction` | always | AUC 0.75-0.84 for flagging species estimates degraded by read sharing |
| Reference database | unclustered GTDB r226 | Clustered variants degraded accuracy via cross-genus identical sequences: species L1 0.52 (99.5% clusters) and 1.24 (ssu_reps) compared with 0.13 unclustered |
| GTDB names | suffixes merged (`--no-merge-gtdb-suffixes` to keep) | Prevents GTDB clade suffixes (*L. monocytogenes* / *L. monocytogenes_B* in 70 of 93 samples) from splitting 16S profiles and inflating raw species false positives (+0.4 to +3.7 FPs on simulations); `merged_species.tsv` records all merged GTDB species |
| Species names | whole (`--binomial_names` to cut) | Truncating to two words merged distinct species with multi-word names (`Candidatus` names, NCBI subspecies) |
| Identical-16S column | always | Species with identical 16S are unidentifiable from 16S alone: *S. argenteus* estimated at 0 against a realised 50% of its pair, *E. fergusonii* reads assigned to *E. coli*; species L1 0.131 compared with group L1 0.010 on simulations |
| Cross-genus sequences | kept (`--cross-genus-rule keep`) | Pre-cleaning rules gave 0.1-0.4 fewer false-positive species per sample while increasing species L1 on 12-13 of 13 mock samples (+0.004 to +0.006), because mock strains carry some shared sequences; simulations excluding those genomes changed by at most 0.002 |
| Per-read file | off (`--read_assignments`) | Per-read responsibility audit file; leaves all abundance tables unchanged (section 6) |
| Ambiguity groups | off (`--ambiguity_groups`); τ = 0.25, links within a family | Group L1 0.075 vs species L1 0.132 on simulations and 0.326 vs 0.352 on mocks, merging 1.5 resolved species per simulated sample into a group (section 7) |
| Cell-level table | off (`--cell_abundance`); GTDB complete-genome median, then genus, then family median | Species L1 against cell composition 0.130 vs 0.343 for the read-level table on 40 simulations and 0.367 vs 0.438 on 12 Zymo mocks (section 11) |
| Run report | off (`--report`) | Summarises published tables into an offline HTML site and PDF without altering upstream outputs (section 12) |

End-to-end `nextflow run` verification across 13 mock samples and 80 simulated samples at 1,000 and 10,000 reads with `--merge-gtdb-suffixes` reproduced the detected species set on 93 of 93 samples, species L1 within 0.00045 (mocks) and 0.00043 (simulations), and assigned reads within 3 per 10,000.

## 10. Reference database construction

`bin/build_gtdb_db.py` builds the database from GTDB's `ssu_all_<release>.fna.gz`
(`--cmd build-database` builds one from any FASTA, sequence-to-taxon table and NCBI or
custom taxonomy):

- **Sequences.** Every 16S sequence of at least 900 bp (`--min-length`) is kept, with
  exact duplicates removed within each species only (MD5 of the uppercase sequence).
  The database keeps every distinct copy of each species, so intragenomic variants and
  strains are all represented.
- **Species.** One tax ID per species name, numbered in alphabetical order, so a
  rebuild gives the same IDs. Lineages come from GTDB's headers.
- **GTDB clade suffixes are stripped by default** (`--merge-gtdb-suffixes`): `Listeria
  monocytogenes_B` and `Pseudomonas_E` merge into `Listeria monocytogenes` and
  `Pseudomonas`, with all multi-species merges listed in `merged_species.tsv`. Pass
  `--no-merge-gtdb-suffixes` (`--merge_gtdb_suffixes false`) to keep GTDB's suffixed
  species and genera as separate tax IDs.
- **GTDB r226.** With the default (`--merge-gtdb-suffixes`): 232,447 sequences over 59,037 species with
  a sequence (81,173 species in `taxonomy.tsv`); 1,529 merged names from 4,787 GTDB
  species, 26 across genera. With `--no-merge-gtdb-suffixes`: 233,611 sequences over 62,295 species with
  a sequence (84,596 in `taxonomy.tsv`).
- **Sequence count skew** (merged build): median 1 sequence per species,
  95th percentile 8, 99th 36, maximum 14,661 (*Escherichia coli*); 39,384 species have
  one sequence and the top 1% of species hold 45.7% of the sequences. On the unclustered
  per-species FASTA, abundant species fill the `-N` alignment slots with conspecific copies.

**Identical-16S groups** (`identical_16s.tsv`). Species of one genus that share at
least one identical sequence are linked, and linked species form a group (genera are
compared without GTDB's suffixes). A sequence that a species of another genus also
carries still links the species of each genus that carry it. On r226: 4,335 species in
1,264 groups in the merged build, 5,215 species in 1,513 groups with suffixes kept
(where suffixed siblings are separate species). Reads from such species score the same
against each other, so the model cannot split them (section 13). The pipeline copies
each species' partners into the `identical_16s_species` column.

**Cross-genus identical sequences** (`cross_genus_identical.tsv`). 1,360 r226
sequences occur in species of more than one genus (1,288 across families), carried by
2,080 species of the merged build. Many originate from contaminant contigs in draft GTDB
assemblies: GTDB's sole 16S record for *Nonomuraea* sp040654455 is a contig 100% identical over
1,550 bp to an *S. aureus* 16S. On the unclustered database at -N 3 they carried zero
false-positive abundance, whereas in clustered variants lacking true-species
redundancy they absorbed up to 82% of the estimate. `--cross-genus-rule`
(`--cross_genus_rule` for `--cmd build-database`) can clean them: `remove` every copy;
`best-genus`, keep each sequence only in the genus with the most species carrying it; or
`most-copies`, only in the genus whose entries stand for the most input sequences (about
one per GTDB genome); a tie the rule cannot break removes every copy. On the merged
build the three remove 4,147, 3,286 and 2,203 entries and leave 355, 207 and 133
species with no sequence. The default remains `keep`: each rule
reported 0.1-0.4 fewer false-positive species per sample, while species L1 on the 13
mocks rose from 0.352 to 0.356-0.358, increasing error on 12-13 of 13 samples, 92-100% of it on mock
species that lost entries (*E. coli* lost 73-133), showing that genuine strains carry some shared
sequences; simulated communities excluding such genomes changed by at
most 0.002. With a rule, `identical_16s.tsv` describes the cleaned
database.

**16S copy numbers** (`copy_numbers.tsv`, only with `--gtdb-metadata`). GTDB's
`ssu_count` (16S genes found by HMMER with Barrnap's models, the genome's records in
`ssu_all`) is usable only for complete genomes: draft assemblies collapse their rRNA
operons, and 72% of those in species with complete genomes count 0 or 1. A species'
copy number is the median `ssu_count` over its `Complete Genome` assemblies (14.2% of the
unmerged build's 84,596 species; rrnDB 5.10 matched by accession covers 11.5% and gives
the same value for 99.1% of the 43,167 genomes in both). A species without one takes the
median of the species values of its genus, else of its family (ranks keyed with those
above them): 37% and 26% of species, with a leave-one-out error of 0.45 and 0.81 copies
(91% and 82% within one copy); 24% have no value. The values match Zymo's reported
copy numbers for 19 of the 20 species of its D6300 and D6331 mocks. `--cmd build-database`
takes a species table (`--copy_numbers`) or rrnDB's pan-taxa statistics (`--rrndb_pantaxa`)
and fills them the same way.

## 11. Copy-number-adjusted cell abundance

The species table gives each species' share of 16S reads, which tracks its share of 16S
gene copies. With `--cell_abundance` (off by default) each sample also
gets a table with, for each row $g$ of the species table with copy number $k_g$,

$$
c_g = \frac{\pi_g / k_g}{\sum_{h} \pi_h / k_h} ,
$$

over the rows that have a copy number. A row of several tax IDs (`--binomial_names`), and
with `--ambiguity_groups` a group, takes the cell-weighted mean
$k_g = \sum_{s \in g} \pi_s / \sum_{s \in g} (\pi_s / k_s)$, so its cell share is the
sum of its members'. The `Below detection` and `Unassigned` reads and rows with no copy
number have no cell share; the file's first two lines say how much read-level abundance
that leaves out. The species and consolidated tables do not change.

**Validation.** On 40 simulated communities whose reads were drawn in
proportion to cells × copies of one complete genome per species, species L1 against the
cell composition was 0.130 for the cell table compared with 0.343 for the read-level table
(lower on 40 of 40); with each simulated genome's own copy number it was 0.116, so the
gap between a strain and its species median adds 0.014. Genus L1 fell to 0.027 compared with 0.265. On
the 12 Zymo mocks with a cell-level composition (their manuals' Table 1) it was 0.367
compared with 0.438 (lower on 11 of 12); this comparison verifies copy-number concordance because Zymo derives
its cell shares from 16S shares and copy numbers. Replacing the community
species' own values with their genus medians raised L1 by 0.106 on the simulations and
0.033 on the mocks (*P. aeruginosa* 4 filled as 6, *E. faecalis* 4 as 6). In a clinical stool
cohort of 117 samples, 59% of the assigned abundance had a species-level value, 25% a
genus and 15% a family median.

## 12. Run report

`--report` (off by default) adds a last step that reads only what the run
publishes (the species tables, the consolidated tables, fastplong's reports,
`software_versions.yml`, and the group, cell-level and per-read tables when their options
ran) and writes an offline HTML site, a PDF and figures (SVG, PDF, 600 dpi PNG, each with a
CSV of its values): each sample's read fate, the composition at species and genus, the
species flagged by `shared_read_fraction` ≥ 0.5 or a non-empty `identical_16s_species`
(a visual display threshold), the groups and the cell-level table, a summary of the
per-read file, and the methods with every tool's version and reference. It runs in its
own image, so the Python steps' image and outputs are unchanged, and two renders of the
same results give identical files. The design follows the run report of BugBuster
(gene2dis/BugBuster): one report model in Python, Typst for the PDF, Jinja for the site,
matplotlib for the figures and Vega-Lite for the interactive ones.

## 13. Methodological limitations

- **Read-level primary abundances.** Abundances in the species table are shares of 16S reads, so species
  with more 16S copies per genome contribute proportionally more reads per cell.
  `--cell_abundance` divides by copy number (section 11), where most GTDB species rely on a
  genus or family median (off by 0.45 and 0.81 copies on average in GTDB r226), individual strains
  differ from their species' median (*E. coli*'s complete genomes mostly carry 7 copies,
  ranging from 1 to 19), 24% of GTDB species lack an annotation and are omitted, and the
  adjustment cannot repair species that the read-level estimate misses or splits inaccurately.
- **Unrepresented taxa map to their closest database relatives.** No alignment-identity cutoff or
  unknown-taxon component is enabled by default: in clade-exclusion tests, 58-66% of an excluded
  species' reads mapped to species absent from the sample, or predominantly to a present congener (49-57%),
  and alignment-identity filters, aligned-length filters and uncalibrated unknown components did not
  cleanly separate out-of-database reads from in-database reads. Pre-cleaning cross-genus
  sequences further increases misassignment to absent species.
- **Species with identical 16S cannot be separated.** Reads that match two species
  equally are split by abundance, so the more abundant species takes them (*S. argenteus*
  at 0 against 50% in its pair; *E. coli* 0.77 of the *E. coli* / *E. fergusonii* pair
  against 0.50 at -N 3, R10.4.1). The `identical_16s_species` column names such
  species, and `--ambiguity_groups` reports the rows the sample cannot separate with their
  sum (section 7). A group cannot include a species pruned away (*S. argenteus* beside
  *S. aureus*), only list it among `identical_16s_relatives`, and it can merge a species
  that the species table resolved accurately (1.5 of 12.1 per simulated sample).
- **Near-identical species depend on read accuracy.** Pairs differing by a few nucleotides
  split close to true proportions on R10.4.1 reads, whereas on R9.4.1 reads 11-19% of
  their reads mapped to the sibling species, and Zymo's *Bacillus* spread over seven species
  of the *B. subtilis* complex on R9.4 mocks. These species do not appear in
  `identical_16s.tsv`; `shared_read_fraction` flags them, and `--ambiguity_groups` merges them
  where they share ≥ 25% of expected reads within a family.
- **Cross-genus identical sequences remain in the default build.** Many reflect contaminant
  contigs in draft assemblies, yet removing them degraded mock accuracy (section 10), so they remain by
  default; the family constraint in `--ambiguity_groups` prevents them from linking unrelated families.
- **Pruning thresholds determine the detection floor**: 11-20 reads at 10,000 reads and 51-100 reads at
  50,000 reads under `--min_abundance 0.001` (section 4). Lowering `--min_abundance` recovers rarer species while admitting more
  false positives.
- **Mean-field Beta intervals quantify count sampling variance only.** Their empirical coverage drops to 38% at 50,000 reads
  when close-relative assignment bias dominates sampling noise (section 6).
- **GTDB suffixed clades** are merged by default (`--merge-gtdb-suffixes`, logged in
  `merged_species.tsv`); pass `--no-merge-gtdb-suffixes` (`--merge_gtdb_suffixes false`)
  to retain GTDB clade suffixes as distinct tax IDs (section 9).
- **Amplification and extraction biases.** Amplicon sequencing reflects PCR primer efficiency and DNA extraction yield alongside true template abundance, which read-level mixture models do not estimate.

## 14. Supported capabilities and scope

| Capability | Scope and conditions |
|---|---|
| Reproducible Nextflow workflow with pinned containers, tests and CI | Verified across Docker, Singularity, Apptainer and Conda profiles |
| GTDB-based reference database builder | Preserves all distinct conspecific 16S alleles and documents suffix merges and cross-genus sequence sharing |
| phyloseq-ready consolidated outputs | Emits species × sample abundance, count, taxonomy and sample metadata matrices |
| Bayesian Dirichlet-categorical formulation | Matches Emu's maximum-likelihood point estimates while supplying posterior responsibility summaries |
| Accuracy relative to Emu | Lower composition error when comparing NanoVI on unclustered GTDB against Emu's default database; equivalent accuracy when both tools use the same database |
| Uncertainty diagnostics | Read-count sampling intervals paired with `shared_read_fraction` ambiguity flagging |
| Species-level resolution of close relatives | Unidentifiable for exact 16S duplicates; high resolution for near-identical species on R10.4.1 reads |
| Family-bounded ambiguity grouping | Reduces group L1 from 0.132 to 0.075 on simulations and from 0.352 to 0.326 on mocks while merging ~1.5 resolved species per simulated sample (section 7) |
| Copy-number-adjusted cell abundances | Reduces cell-composition L1 from 0.343 to 0.130 on simulations using GTDB complete-genome copy numbers and taxonomic medians (section 11) |
| Pre-cleaning cross-genus identical sequences | Optional build rules (`remove`, `best-genus`, `most-copies`); `keep` remains default to preserve mock strain alleles (section 10) |
