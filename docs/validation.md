# Validation of the diplotype caller against PharmCAT and the GeT-RM consensus

Closed on 2026-12-31 (13:19 -0300, code at commit `f35f519`). Section 0 gives the current headline and the three tables with date and commit; sections 1 and 2 describe the state of table 1; section 8 lists what is still open.

The genotypes here are from public 1000 Genomes samples that have a published GeT-RM consensus (CDC). No data on real patients is involved.

## 0. Headline: agree, disagree, no call

Current state: **2026-12-31 13:19 -0300**, code at commit `f35f519` (on top of `2cbb165`, the frequency rule). Each row adds up to 86 cells (DPYD and the circular cells are left out).
A no call is not counted as a disagreement. That is an amendment to the criterion made after the first results, recorded in `pgx/concordance.py` (function `column`, with a test).

| Comparison | Agree | Disagree | No call | Called | Agreement among called cells |
|---|---|---|---|---|---|
| This caller × GeT-RM consensus | **63** | **13** | **10** | 76/86 (88.4%) | 63/76 (82.9%) |
| This caller × PharmCAT | 72 | 4 | 10 | 76/86 | 72/76 (94.7%) |
| PharmCAT × GeT-RM consensus | 75 | 11 | 0 | 86/86 | 75/86 (87.2%) |

The "Called" column sits next to the agreement so that a caller cannot look good merely by calling little.
The 10 cells without a call belong to two genes: **CYP3A5 (6)** and **UGT1A1 (4)**. No abstention fell on a cell the consensus would have contradicted:
at the highest threshold tried (60%, no abstention at all) those 10 cells would agree with the consensus (see "Sensitivity to the threshold" below). This shows that abstaining did not cost an error **in this set of 10 people**; it does not show that abstaining is unnecessary.

The 13 disagreements are the same as before and are attributed in section 2 (4 of them are the caller's: UGT1A1 in NA12878 and HG00276, NAT2 in NA12878 and HG00276).
For NAT2 in HG00276 the diplotype is now written `*16/*6 OR *30/*4`, the more severe reading first.

By gene, this caller × consensus (agree / disagree / no call), then PharmCAT × consensus:
CYP2B6 8/1/0 · 8/1/0 — CYP2C19 10/0/0 · 10/0/0 — CYP2C9 10/0/0 · 10/0/0 — **CYP3A5 3/0/6** · 9/0/0 — CYP4F2 4/3/0 · 4/3/0 — NAT2 3/2/0 · 4/1/0 —
NUDT15 1/0/0 · 1/0/0 — SLCO1B1 5/5/0 · 4/6/0 — TPMT 9/0/0 · 9/0/0 — **UGT1A1 0/2/4** · 6/0/0 — VKORC1 10/0/0 · 10/0/0.

### The three tables, in order, with date and commit

All were computed from the same table of cells and the same verdict criterion; only the caller's code changes. What changes between them is described below.

| # | Computed on | Commit | Caller's rule | This caller × consensus: agree / disagree / no call | This caller × PharmCAT |
|---|---|---|---|---|---|
| 1 | 2026-12-31 11:56 -0300 | `40e9c1b` | a partly read gene comes out as `*1/*1`, Normal | 73 / 13 / 0 (84.9% of the total) | 81 / 5 / 0 |
| 2 | 2026-12-31 12:34 -0300 | `462eefd` | every gene with an unread allele abstains; ties resolved to the more severe reading | 43 / 10 / 33 (50.0% of the total; 81.1% of the called) | 49 / 4 / 33 |
| 3 | 2026-12-31 13:19 -0300 | `f35f519` | abstains only if the unread alleles add up to 1% or more in the population group where the sum is highest | **63 / 13 / 10** (73.3% of the total; 82.9% of the called) | 72 / 4 / 10 |

**Why table 2 fell so far:** the rule treated as equally serious a TPMT `*42`, which CPIC has no frequency for, and UGT1A1 `*28`, carried by 15 to 41% of alleles.
Table 2 is not a code error; it is the result of a rule that did not measure risk. It stays in this document because it was the first result.
In table 1 the 13 disagreements were already there (the same as in table 3): abstaining only removed cells and never created a disagreement.

### The frequency rule (commit `2cbb165`)

For each gene, the caller adds up, by CPIC population group, the frequencies of the altered-function alleles it could not read, and takes the group where the sum is highest.
**Proposed threshold: 1%.** At 1% of alleles about 2% of people in the group carry an unread allele (2f), so one "normal" result in fifty would be wrong in that group.
The highest group is used because the caller does not know the person's ancestry; this errs towards abstaining.
The threshold is a judgement, not a CPIC rule. Two things support it: the outcome is the same for any value between 0.9% and 12% (table below), and the two genes that had to abstain and call respectively (UGT1A1, TPMT) fall on the expected side.

| Gene | Unread alleles (highest group) | Sum | Outcome |
|---|---|---|---|
| UGT1A1 | `*28` 41%, `*36` 8.4%, `*37` 5.7% (African American/Afro-Caribbean) | 51% | **abstains** |
| CYP3A5 | `*7` 12% (African American/Afro-Caribbean) | 12% | abstains unless the result is altered; reference `*1/*1` is actionable and keeps its diplotype |
| NUDT15 | `*6` 1.3% (East Asian), `*9` 0.18%, three with no frequency | 1.3% | abstains (no effect in the 10 samples) |
| CYP2C9 | `*6` 0.88% (Sub-Saharan African), `*25` 0.2% | 0.88% | calls, names the risk |
| DPYD | `c.295_298delTCAT` 0.018% (European), `c.1898delC` with no frequency | 0.02% | calls, names the risk |
| TPMT | `*42`, **no frequency in CPIC's table** | 0% | **calls**, names the risk |

**Sensitivity to the threshold** (this caller × consensus, cells without a call out of the 86; the same code run with only the threshold changed):

| Threshold | No call | Agree | Who abstains |
|---|---|---|---|
| 0.05% | 20 | 53 | CYP2B6 (3, `*12`), CYP2C9 (7), UGT1A1 (4), CYP3A5 (6) |
| 0.09% | 17 | 56 | CYP2C9 (7), UGT1A1 (4), CYP3A5 (6) |
| **1%** to 5% | **10** | **63** | UGT1A1 (4), CYP3A5 (6) |
| 13% | 4 | 69 | UGT1A1 (4) |
| 60% | 0 | 73 | no one |

The real decision rests on two points: CYP2C9 sits **0.12 points** under the threshold (a threshold below 0.88% would make it abstain in 7 cells), and TPMT calls only because CPIC **publishes no** frequency for `*42`.
That is not evidence that `*42` is rare; it is a missing figure. It is listed in the open questions.

**A gene with no frequencies at all in the table abstains.** So does a gene read at very few positions (TPMT at one): the 32 unseen alleles together pass 1%.
The frequencies are in `data/cpic_frequencies.json` (public CPIC API, `population_frequency_view`, field `freq_weighted_avg`, fetched on 2026-12-31 by `scripts/fetch_cpic_frequencies.py`), CC0 like the rest of CPIC.

### Recommendation lookup

A partly read gene counts as CPIC's "No Result" when recommendations are looked up, not as Normal (commit `2cbb165`, with a test: an altered TPMT with a partly read NUDT15 uses the row for an unassessed NUDT15).

## 1. Result BEFORE the corrections (11:56, commit `40e9c1b`), under the rule pre-specified before any result

Ten samples, 11 genes in the headline (DPYD out because of circularity, plus the cells marked below), **86 comparisons**.

| Comparison | Agree | % |
|---|---|---|
| This caller × GeT-RM consensus | **73 / 86** | 84.9 |
| PharmCAT 3.4.0 × GeT-RM consensus | **75 / 86** | 87.2 |
| This caller × PharmCAT | **81 / 86** | 94.2 |

By gene (caller×consensus, PharmCAT×consensus, caller×PharmCAT): CYP2B6 8/9, 8/9, 9/9; CYP2C19 10/10 in all three; CYP2C9 10/10 in all three;
CYP3A5 9/9 in all three; CYP4F2 4/7, 4/7, 7/7; NAT2 3/5, 4/5, 3/5; NUDT15 1/1 in all three; SLCO1B1 5/10, 4/10, 9/10;
TPMT 9/9 in all three; UGT1A1 4/6, 6/6, 4/6; VKORC1 10/10 in all three.

**Post hoc sensitivity, outside the pre-specified rule and not the headline:** if `SLCO1B1*37` counted as `*1` against the consensus
(both have normal function, see section 4), it would be 75/86 (caller) and 77/86 (PharmCAT). Only NA18564 and NA19109 change.
The repository's rule was not changed because of this.

Left out of the headline (19 cells, table in section 7): DPYD 10 (circularity), CYP3A5 NA18564 (study 7 used the 1000 Genomes WGS),
TPMT NA12753 (same, PMID 35931342), 6 with a consensus in parentheses and 1 with no resolved consensus.
For DPYD, caller×consensus agrees in 3/10 and PharmCAT×consensus in 3/10 (plus 4 PharmCAT "no call"). This caller shows
`Reference` where there are only normal-function variants (the DPYD routine in `pgx/caller.py` counts only variants with activity < 1),
and PharmCAT lists those variants and returns `x/unknown` in 4 samples. **I did not investigate the cause of the `unknown`.** The two
are not comparable by construction in this gene, and it is out of the headline for another reason.

## 2. Whose limitation it is, cell by cell (14 headline cells with some disagreement)

Categories: **input data**, **consensus**, **this caller**, **PharmCAT**, **unexplained**.
"Panel" is the 1000 Genomes phased panel (a different pipeline from DRAGEN), queried at the same positions. It confirmed
this caller's genotypes at every position where it has a record (CYP4F2, SLCO1B1, NAT2 and CYP2B6 rs3745274).

### 2.1 This caller and PharmCAT agree with each other and disagree with the consensus (9 cells)

| Cell | Caller = PharmCAT | Consensus | Whose | Evidence |
|---|---|---|---|---|
| NA18855 CYP4F2 | *1/*5 | *1/*1 | consensus | rs3093200 (*5) 0/1 in DRAGEN and 1\|0 in the panel. The table has only names *1 to *3 for CYP4F2; *4 to *17 were defined in 2024 ([PubMed](https://pubmed.ncbi.nlm.nih.gov/39135485/), [DOI](https://doi.org/10.1002/cpt.3405)). The consensus file itself says newer alleles may be absent from the tested panel. |
| HG00276 CYP4F2 | *1/*5 | *1/*1 | consensus | same |
| NA06991 SLCO1B1 | *15/*45 | *15/*15 | consensus | rs71581941 0\|1 in the panel. `*45` postdates the table ([DOI](https://doi.org/10.1002/cpt.2705)). |
| NA18564 SLCO1B1 | *1/*37 | *1/*1 | consensus (probable) | rs2306283 0/1 (DRAGEN) and 0\|1 (panel). Legacy `*1B` became `*37` and the table writes only `*1` here, although it writes `*1B/*1B` for NA18855 and NA19122. Why it does not appear in this sample is not documented. |
| NA19109 SLCO1B1 | *15/*37 | *1/*15 | consensus (probable) | rs2306283 1/1 (DRAGEN) and 1\|1 (panel): the consensus would need 0/1. Same situation. |
| NA18564 CYP4F2 | *3/*4 | *3/*3 | unexplained (consensus probable) | rs2108622 1/1 and rs3093105 0/1 (panel 1\|1 and 1\|0). `*4` is from 2024, but `*2` (rs3093105) exists in the table and was reported in NA19122, and not here. |
| NA19238 SLCO1B1 | *20/*37 | *1/*1 | unexplained (consensus probable) | rs2306283 1/1 and rs34671512 0/1, both confirmed by the panel. The table has alleles of this site in other samples. |
| NA12753 SLCO1B1 | *1/*14 | *1/*1 | unexplained (consensus probable) | rs2306283 0/1 and rs11045819 0/1, confirmed by the panel. `*14` appears in 11 cells of the table. |
| NA12753 CYP2B6 | *4/*6 | *1/*6 | **unexplained** | DRAGEN: rs2279343 1/1, 18 of 18 reads alt, GQ 51, PASS. The consensus needs 0/1. The phased panel does not have the site. The raw 1000 Genomes callset has the site **filtered** (VQSR, strand bias FS=50.6) and carries no per-sample genotypes. So there is no independent confirmation. Hypotheses I cannot separate: consensus error, mapping artefact (paralogue CYP2B7P) or a difference between DNA aliquots. |

### 2.2 Only this caller disagrees (4 cells, all four are its limitation)

| Cell | Caller | PharmCAT | Consensus | Cause |
|---|---|---|---|---|
| NA12878 UGT1A1 | *1/*80 OR *1/*80+*28 OR *1/*80+*37 (Indeterminate) | *1/*80+*28 | *60/*28 | The caller **skips the TA repeat** (rs3064744). The data has it: 0/1, normalised by PharmCAT's preprocessor. PharmCAT×consensus is "equivalent". |
| HG00276 UGT1A1 | same | *1/*80+*28 | *60/*28 | same |
| NA12878 NAT2 | *1/*16 | *4/*5 | *4/*5 | Unphased data: both readings explain the genotypes. The caller's rule "fewest non-reference alleles" chose *1/*16 and **discarded** *4/*5 entirely (it is not even in `alternatives`). PharmCAT warns that it chose by frequency. Same phenotype (Intermediate), no clinical effect here. |
| HG00276 NAT2 | *30/*4 (Intermediate), as first run | *6/*16 (**Poor**) | *5/*6 (legacy) | A tie between pairs of the same cost, resolved to the less severe phenotype. The alternative *16/*6 appeared only in `alternatives` and in a "needs review" note. **The phenotype changes.** After the rename (*5A/*5D→*16) the consensus is compatible with PharmCAT. Since commit `462eefd` the caller writes `*16/*6 OR *30/*4`, the more severe first. |

### 2.3 Only PharmCAT disagrees with the consensus (2 cells, besides the 9 above)

- **HG00276 NAT2**: PharmCAT *6/*16 against consensus *5/*6. This is the consensus's granularity, not an error: bare `*5` includes the old *5A/*5D, now `*16`. Genotype rs1208 1/1 (panel 1\|1) requires the haplotype with 341C to carry 803A, that is, `*16`. Under the pre-specified rule it counts as "different". I did not change the rule.
- **HG00276 SLCO1B1**: PharmCAT `*1/*15 OR *1/*45` (partial), the caller `*1/*15` (equal to the consensus). Cause: **input data**. rs71581941 is ./. in this sample (low quality), so PharmCAT cannot exclude `*45`. The caller assumed the allele absent and lists it as "unread: *45". The panel gives 0\|0 at rs71581941, so the assumption was right here. That is luck, not method.

### 2.4 Count by cause (the 13 caller×consensus disagreements)

consensus, nomenclature or panel older than the data: 5 · consensus probable, no documented explanation: 3 · unexplained: 1 (CYP2B6) ·
**this caller: 4** (UGT1A1 ×2, NAT2 ×2). **PharmCAT: 0 errors in the headline.** Input data: 1 cell (PharmCAT's partial one).

## 3. Corrections to earlier statements

1. **UGT1A1*28 in NA06991**: the consensus is *60/*60, so **the sample does not carry *28**. The repeat is ./. (low GQ) in NA06991, so
   it is a data limitation, but neither this caller nor PharmCAT erred: both give *1/*1, which is equivalent to the consensus. PharmCAT lists
   *28, *36 and *37 as "uncalled". The samples that do carry *28 are NA12878, HG00276, NA18855 and NA19122, and in them the data has the repeat.
2. **NAT2 *4/*4 is not homozygous reference** in current nomenclature (the reference is now *1). The count of "homozygous reference" samples
   given earlier was inflated (NA18952 counts 6 of 10, not 7).
3. I said the caller did not see UGT1A1*28 "in this sample". It **never** sees it: it skips every position whose CPIC allele is not a single base.

## 4. Nomenclature: consensus × `cpic.json` (exported 2026-10-24), gene by gene

Code: `pgx/nomenclature.py` (commit `40e9c1b`). **Marked as a different era:** CYP2C19, CYP4F2, DPYD, NAT2, NUDT15, SLCO1B1, UGT1A1, VKORC1.
Not marked (CYP2B6, CYP2C9, CYP3A5, TPMT): I compared only the names. I did not reconstruct the history of each definition.

- **NAT2**: the consensus uses the legacy names (the spreadsheet says so itself). Transfer to PharmVar on 2024-03-11 (PharmVar Gene Info NAT2 v1.3, 2025-10-14). Map
  in Table 1 of the GeneFocus ([PubMed](https://pubmed.ncbi.nlm.nih.gov/41432551/), [DOI](https://doi.org/10.1002/cpt.70168)): *12A/B/C/I→*1;
  *4, *11A, *13A, *20→*4; *5A→*16.002, *5D→*16.001, *5E→*30; *6C→*34; *7C→*40; *14D→*15; *12E/F/G→*41/*42/*43; *14E/G/I→*46.
  The legacy *4 (X14672.1) is no longer the reference. Note that *5A and *5D do not map to a single `*16`; they map to the suballeles *16.002 and *16.001.
  I **did not read** PharmVar's "NAT2 Look-up" spreadsheet (a dynamic page). The table's bare names (`*12`, `*13`) were mapped to `*1` and `*4` as an **assumption**
  (bare *13 may include suballeles that were not transferred). The consensus uses bare names, so *5, *6, *7, *12 and *14 may hide renamed alleles
  (`NAT2_ALSO` in the code). That is what showed up in HG00276.
- **SLCO1B1**: *1B→*37, *1C→*38, *17→*15, *18→*14, *21 and *35→*20, *22→*19 (Table 1 and text of the GeneFocus, [PubMed](https://pubmed.ncbi.nlm.nih.gov/35797228/), [DOI](https://doi.org/10.1002/cpt.2705)). The same paper says *1 and *37 have normal function.
- **CYP4F2**: *4 to *17 defined in 2024 ([DOI](https://doi.org/10.1002/cpt.3405)). **I read only the abstract.**
- **CYP2C19**: *1.001 became *38 (the CPIC reference); most clinical tests do not see c.991A>G and call *1 ([PubMed](https://pubmed.ncbi.nlm.nih.gov/32602114/), [DOI](https://doi.org/10.1002/cpt.1973)).
- **NUDT15**: `*2→*3` is **my deduction** from the PharmCAT 3.4.0 definitions and `cpic.json`, not something read in a publication. It affects only NA18564, which agrees.
- **UGT1A1**: the table says *60 and CPIC has no *60; I mapped *60→*1 and *80→*1 (fixed earlier). *60 and *80 are not the same variant (rs4124874 × rs887829). This is an approximation.
- **VKORC1**: the table gives the bases of c.-1639G>A, CPIC names the allele of rs9923231.

## 5. What the caller does not read (now in the repository README, with a test)

The caller compares single bases. A position whose CPIC allele is an insertion, deletion or repeat is skipped, and **the alleles defined only there are never called**:
UGT1A1 `*28`, `*36`, `*37` · CYP2C9 `*6`, `*25` · CYP3A5 `*7` · DPYD `c.295_298delTCAT (*7)`, `c.1898delC (*3)` · NUDT15 `*6`, `*9`, `*13`, `*14`, `*18` ·
RYR1 4 deletions · TPMT `*42`. The test `tests/test_readme_limits.py` compares this list with `cpic.json`, so it does not go stale unnoticed.
**Today (commits `8936735` and `2cbb165`):** a gene with one of these alleles and no altered variant at the positions read stops being written as `*1/*1` and Normal Metabolizer only if the unread alleles add up to 1% or more in a CPIC population group
(section 0, "The frequency rule"). Below that it is called, and the report names each unread allele with its frequency, or says that CPIC publishes none.
An altered result (`*1/*6`, say) keeps its diplotype, with the unread alleles listed beside it, and may hide a second allele on the other copy.
A partly read gene counts as "No Result" when recommendations are looked up.

## 6. How it was done, and what was not read

- **Rule pre-specified beforehand**: commits `4ac3396` (concordance) and `40e9c1b` (name map). Before pre-specifying it I **had already seen** the consensus cells and the TPMT genotypes in the VCFs. I had **not** seen any call from this caller or from PharmCAT.
  **After the results I changed two things:** a partly read gene became a "no call" (`8936735`), and abstaining stopped counting as a disagreement, with three columns (`f35f519`). Tables 1 to 3 show the effect.
- Input: per-sample DRAGEN 3.7.6 gVCF → VCF (`pgx/gvcf.py`: FILTER PASS, GQ ≥ 20, DP ≥ 10; low quality becomes ./., never 0/0). **51 ./. positions** across the 10 samples (CYP2B6 21, CYP4F2 13, RYR1 8, SLCO1B1 7, UGT1A1 1, NUDT15 1, TPMT 0).
- PharmCAT 3.4.0 (JAR) with the official preprocessor (bcftools 1.25, GRCh38 reference from Zenodo 7288118), without `--missing-to-ref` or equivalents. 378 "missing" positions belong to G6PD, CYP2D6, CYP3A4, F5, F2 and one POI, all out of scope.
  The preprocessor **compressed the input VCFs in place**; the original copies were kept outside the repository.
- **The phase of NA12753 is a deduction, not a reading**: that the phase of the TPMT *1/*3A consensus comes from a trio in the 1000 Genomes data was deduced, not read.
- **The 2022 paper (PMID 35931342, TPMT/NUDT15) was not read**: access blocked (journal 403, repository 401, PMC blocks automated reading).
- **For the 2016 consensus paper (PMID 26621101) I read only the abstract**: PMC did not deliver the full text. So I do not know which variants each assay covered in SLCO1B1, CYP4F2 and CYP2B6. The statements about the "consensus" above come from what the spreadsheet says of itself ("Table Info.") and from the dates of the nomenclatures.
- The PharmVar web pages could not be read automatically (dynamic pages). I used the Gene Info v1.3 PDF and the text of the GeneFocus.

## 7. Full table (105 cells), table 3 (2026-12-31 13:19, commit `f35f519`)

The table-1 and table-2 versions of this table were kept outside the repository. Verdict: `equal`, `equal (primary)` and `equivalent` agree; `no call` is an abstention.

| Sample | Gene | This caller | PharmCAT 3.4.0 | GeT-RM consensus | Verdict (caller×PC / caller×cons / PC×cons) | Left out of the headline |
|---|---|---|---|---|---|---|
| NA18564 | CYP2B6 | *1/*1 | *1/*1 | *1/*1 | equal / equal / equal |  |
| NA18564 | CYP2C19 | *2/*3 | *2/*3 | *2/*3 | equal / equal / equal |  |
| NA18564 | CYP2C9 | *1/*1 | *1/*1 | *1/*1 | equal / equal / equal |  |
| NA18564 | CYP3A5 | *1/*1 | *1/*1 | *1/*1 | equal / equal / equal | used 1000 Genomes 30x WGS (PMID 37354993) |
| NA18564 | CYP4F2 | *3/*4 | *3/*4 | *3/*3 | equal / different / different |  |
| NA18564 | NAT2 | *4/*7 | *4/*7 | *4/*7 | equal / equal / equal |  |
| NA18564 | NUDT15 | *1/*3 | *1/*3 | *1/*3 | equal / equal / equal |  |
| NA18564 | SLCO1B1 | *1/*37 | *1/*37 | *1/*1 | equal / different / different |  |
| NA18564 | TPMT | *1/*1 | *1/*1 | *1/*1 | equal / equal / equal |  |
| NA18564 | UGT1A1 | not confirmed | *1/*1 | *1/*60 | no call / no call / equivalent |  |
| NA18564 | VKORC1 | rs9923231 variant (T)/rs9923231 variant (T) | rs9923231 variant (T)/rs9923231 variant (T) | AA | equal / equal / equal |  |
| NA18564 | DPYD | Reference/Reference | c.85T>C (*9A)/unknown OR c.1627A>G (*5)/unknown | *1/*9 | no call / different / no call | 1000 Genomes WGS counted as one of the sources (PMID 3903282 |
| NA12753 | CYP2B6 | *4/*6 | *4/*6 | *1/*6 | equal / different / different |  |
| NA12753 | CYP2C19 | *1/*2 OR *2/*35 | *1/*2 | *1/*2 | equal (primary) / equal (primary) / equal |  |
| NA12753 | CYP2C9 | *1/*9 | *1/*9 | *1/*9 | equal / equal / equal |  |
| NA12753 | CYP3A5 | not confirmed | *3/*3 | *3/*3 | no call / no call / equal |  |
| NA12753 | SLCO1B1 | *1/*14 | *1/*14 | *1/*1 | equal / different / different |  |
| NA12753 | TPMT | *1/*3A OR *3B/*3C | *1/*3A | *1/*3A | equal (primary) / equal (primary) / equal | 1000 Genomes WGS was used (PMID 35931342) |
| NA12753 | VKORC1 | rs9923231 reference (C)/rs9923231 reference (C) | rs9923231 reference (C)/rs9923231 reference (C) | GG | equal / equal / equal |  |
| NA12753 | DPYD | Reference/Reference | c.1896T>C/[c.85T>C (*9A) + c.1896T>C] | *1/*9 | different / different / different | 1000 Genomes WGS counted as one of the sources (PMID 3903282 |
| NA18855 | CYP2B6 | *6/*6 | *6/*6 | *6/*6 | equal / equal / equal |  |
| NA18855 | CYP2C19 | *1/*2 OR *2/*35 | *1/*2 | *1/*2 | equal (primary) / equal (primary) / equal |  |
| NA18855 | CYP2C9 | *1/*9 | *1/*9 | *1/*9 | equal / equal / equal |  |
| NA18855 | CYP3A5 | not confirmed | *3/*6 | *3/*6 | no call / no call / equal |  |
| NA18855 | CYP4F2 | *1/*5 | *1/*5 | *1/*1 | equal / different / different |  |
| NA18855 | NAT2 | *4/*6 | *4/*6 | *6/(*13) | equal / equivalent / equivalent | consensus unconfirmed |
| NA18855 | SLCO1B1 | *37/*37 | *37/*37 | *1B/*1B | equal / equivalent / equivalent |  |
| NA18855 | TPMT | *1/*3C | *1/*3C | *1/*3C | equal / equal / equal |  |
| NA18855 | UGT1A1 | *80/*80 OR *80+*28/*80+*28 OR *80+*28/*80+*37 OR *80+*37/*80+*37 | *80+*28/*80+*28 | (*28 + *60)/(*28 + *60) | partial / different / equivalent | consensus unconfirmed |
| NA18855 | VKORC1 | rs9923231 reference (C)/rs9923231 reference (C) | rs9923231 reference (C)/rs9923231 reference (C) | GG | equal / equal / equal |  |
| NA18855 | DPYD | Reference/Reference | c.85T>C (*9A)/[c.85T>C (*9A) + c.1218G>A] | *9/*9 | different / different / different | 1000 Genomes WGS counted as one of the sources (PMID 3903282 |
| NA06991 | CYP2B6 | *1/*6 | *1/*6 | *1/*6 | equal / equal / equal |  |
| NA06991 | CYP2C19 | *1/*1 | *1/*1 | *1/*1 | equal / equal / equal |  |
| NA06991 | CYP2C9 | *1/*1 | *1/*1 | *1/*1 | equal / equal / equal |  |
| NA06991 | CYP3A5 | not confirmed | *3/*3 | *3/*3 | no call / no call / equal |  |
| NA06991 | CYP4F2 | *1/*1 | *1/*1 | *1/*1 | equal / equal / equal |  |
| NA06991 | NAT2 | *1/*30 OR *16/*34 OR *5/*6 | *5/*6 | *4/*5 or *5/*6 | partial / partial / partial | consensus unresolved |
| NA06991 | SLCO1B1 | *15/*45 | *15/*45 | *15/*15 | equal / different / different |  |
| NA06991 | TPMT | *1/*1 | *1/*1 | *1/*1 | equal / equal / equal |  |
| NA06991 | UGT1A1 | not confirmed | *1/*1 | *60/*60 | no call / no call / equivalent |  |
| NA06991 | VKORC1 | rs9923231 variant (T)/rs9923231 variant (T) | rs9923231 variant (T)/rs9923231 variant (T) | AA | equal / equal / equal |  |
| NA06991 | DPYD | Reference/c.2846A>T | c.1601G>A (*4)/unknown OR c.2846A>T/unknown | c.1601G>A / c.2846A>T | no call / different / no call | 1000 Genomes WGS counted as one of the sources (PMID 3903282 |
| NA12878 | CYP2B6 | *1/*1 | *1/*1 | *1/*1 | equal / equal / equal |  |
| NA12878 | CYP2C19 | *1/*2 OR *2/*35 | *1/*2 | *1/*2 | equal (primary) / equal (primary) / equal |  |
| NA12878 | CYP2C9 | *1/*2 | *1/*2 | *1/*2 | equal / equal / equal |  |
| NA12878 | CYP3A5 | not confirmed | *3/*3 | *3/*3 | no call / no call / equal |  |
| NA12878 | CYP4F2 | *1/*1 | *1/*1 | *1/*1 | equal / equal / equal |  |
| NA12878 | NAT2 | *1/*16 | *4/*5 | *4/*5 | different / different / equal |  |
| NA12878 | SLCO1B1 | *1/*15 | *1/*15 | *1/*15 | equal / equal / equal |  |
| NA12878 | TPMT | *1/*1 | *1/*1 | *1/*1 | equal / equal / equal |  |
| NA12878 | UGT1A1 | *1/*80 OR *1/*80+*28 OR *1/*80+*37 | *1/*80+*28 | *60/*28 | partial / different / equivalent |  |
| NA12878 | VKORC1 | rs9923231 reference (C)/rs9923231 variant (T) | rs9923231 reference (C)/rs9923231 variant (T) | GA | equal / equal / equal |  |
| NA12878 | DPYD | Reference/Reference | c.1601G>A (*4)/unknown OR c.1627A>G (*5)/unknown | *1/(*4) | no call / different / no call | 1000 Genomes WGS counted as one of the sources (PMID 3903282 |
| NA19122 | CYP2B6 | *6/*6 | *6/*6 | *6/*6 | equal / equal / equal |  |
| NA19122 | CYP2C19 | *2/*35 | *2/*35 | *2/*35 | equal / equal / equal |  |
| NA19122 | CYP2C9 | *1/*11 | *1/*11 | *1/*11 | equal / equal / equal |  |
| NA19122 | CYP3A5 | *1/*1 | *1/*1 | *1/*1 | equal / equal / equal |  |
| NA19122 | CYP4F2 | *17/*2 | *2/*17 | *1/(*2) | equal / different / different | consensus unconfirmed |
| NA19122 | NAT2 | *1/*44 | *1/*44 | (*12/*12) | equal / different / different | consensus unconfirmed |
| NA19122 | SLCO1B1 | *37/*37 | *37/*37 | *1B/*1B | equal / equivalent / equivalent |  |
| NA19122 | TPMT | *1/*1 | *1/*1 | *1/*1 | equal / equal / equal |  |
| NA19122 | UGT1A1 | *1/*80 OR *1/*80+*28 OR *1/*80+*37 | *1/*80+*28 | *28/(*60) | partial / different / equivalent | consensus unconfirmed |
| NA19122 | VKORC1 | rs9923231 reference (C)/rs9923231 reference (C) | rs9923231 reference (C)/rs9923231 reference (C) | GG | equal / equal / equal |  |
| NA19122 | DPYD | Reference/Reference | Reference/Reference | *1/*1 | equal / equal / equal | 1000 Genomes WGS counted as one of the sources (PMID 3903282 |
| NA19109 | CYP2B6 | *1/*6 | *1/*6 | *1/*6 | equal / equal / equal |  |
| NA19109 | CYP2C19 | *17/*17 | *17/*17 | *17/*17 | equal / equal / equal |  |
| NA19109 | CYP2C9 | *1/*1 | *1/*1 | *1/*1 | equal / equal / equal |  |
| NA19109 | CYP3A5 | *1/*3 | *1/*3 | *1/*3 | equal / equal / equal |  |
| NA19109 | CYP4F2 | *1/*1 | *1/*1 | *1/*1 | equal / equal / equal |  |
| NA19109 | NAT2 | *4/*6 | *4/*6 | *4/*6 | equal / equal / equal |  |
| NA19109 | SLCO1B1 | *15/*37 | *15/*37 | *1/*15 | equal / different / different |  |
| NA19109 | TPMT | *1/*1 | *1/*1 | *1/*1 | equal / equal / equal |  |
| NA19109 | UGT1A1 | not confirmed | *1/*1 | *1/*60 | no call / no call / equivalent |  |
| NA19109 | VKORC1 | rs9923231 reference (C)/rs9923231 reference (C) | rs9923231 reference (C)/rs9923231 reference (C) | GG | equal / equal / equal |  |
| NA19109 | DPYD | Reference/Reference | c.85T>C (*9A)/unknown OR c.1218G>A/unknown | *1/*9 | no call / different / no call | 1000 Genomes WGS counted as one of the sources (PMID 3903282 |
| HG00276 | CYP2B6 | *2/*4 | *2/*4 | *2/(*4) | equal / equal / equal | consensus unconfirmed |
| HG00276 | CYP2C19 | *1/*1 | *1/*1 | *1/*1 | equal / equal / equal |  |
| HG00276 | CYP2C9 | *1/*2 | *1/*2 | *1/*2 | equal / equal / equal |  |
| HG00276 | CYP3A5 | not confirmed | *3/*3 | *3/*3 | no call / no call / equal |  |
| HG00276 | CYP4F2 | *1/*5 | *1/*5 | *1/*1 | equal / different / different |  |
| HG00276 | NAT2 | *16/*6 OR *30/*4 | *6/*16 | *5/*6 | equal (primary) / different / different |  |
| HG00276 | SLCO1B1 | *1/*15 | *1/*15 OR *1/*45 | *1/*15 | partial / equal / partial |  |
| HG00276 | TPMT | *1/*16 | *1/*16 | *1/*16 | equal / equal / equal |  |
| HG00276 | UGT1A1 | *1/*80 OR *1/*80+*28 OR *1/*80+*37 | *1/*80+*28 | *60/*28 | partial / different / equivalent |  |
| HG00276 | VKORC1 | rs9923231 reference (C)/rs9923231 variant (T) | rs9923231 reference (C)/rs9923231 variant (T) | GA | equal / equal / equal |  |
| HG00276 | DPYD | Reference/Reference | Reference/Reference | *1/*1 | equal / equal / equal | 1000 Genomes WGS counted as one of the sources (PMID 3903282 |
| NA18952 | CYP2B6 | *1/*1 | *1/*1 | *1/*1 | equal / equal / equal |  |
| NA18952 | CYP2C19 | *38/*1 | *1/*38 | *1/*1 | equal / equivalent / equivalent |  |
| NA18952 | CYP2C9 | *1/*1 | *1/*1 | *1/*1 | equal / equal / equal |  |
| NA18952 | CYP3A5 | not confirmed | *3/*3 | *3/*3 | no call / no call / equal |  |
| NA18952 | CYP4F2 | *1/*1 | *1/*1 | *1/*1 | equal / equal / equal |  |
| NA18952 | NAT2 | *4/*4 | *4/*4 | *4/*4 | equal / equal / equal |  |
| NA18952 | SLCO1B1 | *1/*1 | *1/*1 | *1/*1 | equal / equal / equal |  |
| NA18952 | TPMT | *1/*1 | *1/*1 | *1/*1 | equal / equal / equal |  |
| NA18952 | UGT1A1 | not confirmed | *1/*1 | *1/*60 | no call / no call / equivalent |  |
| NA18952 | VKORC1 | rs9923231 reference (C)/rs9923231 variant (T) | rs9923231 reference (C)/rs9923231 variant (T) | GA | equal / equal / equal |  |
| NA18952 | DPYD | Reference/Reference | c.1627A>G (*5)/c.1627A>G (*5) | *1/*1 | different / equal / different | 1000 Genomes WGS counted as one of the sources (PMID 3903282 |
| NA19238 | CYP2B6 | *1/*6 | *1/*6 | *1/*6 | equal / equal / equal |  |
| NA19238 | CYP2C19 | *1/*1 | *1/*1 | *1/*1 | equal / equal / equal |  |
| NA19238 | CYP2C9 | *1/*1 | *1/*1 | *1/*1 | equal / equal / equal |  |
| NA19238 | CYP3A5 | *1/*1 | *1/*1 | *1/*1 | equal / equal / equal |  |
| NA19238 | SLCO1B1 | *20/*37 | *20/*37 | *1/*1 | equal / different / different |  |
| NA19238 | TPMT | *1/*1 | *1/*1 | *1/*1 | equal / equal / equal |  |
| NA19238 | VKORC1 | rs9923231 reference (C)/rs9923231 reference (C) | rs9923231 reference (C)/rs9923231 reference (C) | GG | equal / equal / equal |  |
| NA19238 | DPYD | Reference/Reference | c.85T>C (*9A)/c.85T>C (*9A) | *9/*9 | different / different / equal | 1000 Genomes WGS counted as one of the sources (PMID 3903282 |

## 8. Open questions

This is a list of questions, not of planned work.

1. **Frequency of TPMT `*42`.** CPIC publishes none. TPMT calls because the sum is 0, which is the absence of a figure, not of the allele. An outside source (gnomAD, for example) could say whether the sum would stay under 1%. Not consulted.
2. **The 1% threshold is a judgement.** The result is stable between 0.9% and 12% in these 10 samples, but CYP2C9 is 0.12 points from the edge, and choosing 1% (over 0.5% or 2%) has no basis in a standard.
3. **The highest population group.** The maximum was used because ancestry is unknown. For a person of known ancestry, their group would give a less conservative threshold, and I do not know whether the validation should include that.
4. **An unread allele that would not change the phenotype.** CYP3A5 `*7` is no function, like `*3`: in a `*3/*3` it does not change the phenotype, yet the rule counts it and produces 6 abstentions. The rule could ignore an unread allele when no combination with it alters the result. Not implemented.
5. **UGT1A1 `*28` is not called.** The 4 UGT1A1 cells without a call would agree with the consensus if called; the 2 with a true `*28` (NA12878, HG00276) keep disagreeing, because the caller returns three options (`*1/*80`, `*1/*80+*28`, `*1/*80+*37`) instead of `*28`.
6. **The phase of NA12753 and `*2→*3` in NUDT15** are deductions, and the bare NAT2 names `*12` and `*13`, mapped to `*1` and `*4`, are an assumption.
7. **The 2022 paper (PMID 35931342)** was not read (access blocked); of the 2016 consensus paper only the abstract was read; PharmVar's "NAT2 Look-up" spreadsheet was not opened.
8. **NA12753 CYP2B6 `rs2279343`** (1/1, 18/18 reads, GQ 51, site filtered by VQSR in the published callset) remains unexplained.
9. **DPYD** (outside the headline): PharmCAT's 4 "x/unknown" calls were not investigated. This caller's DPYD is now called, with the residual risk named; the comparison with the consensus (3/10) was not redone.
10. **Nomenclature:** CYP2B6, CYP2C9, CYP3A5 and TPMT were compared by name only, not by the history of their definitions; the GeT-RM name map is open to review.
11. **The report pages** were not reviewed by a clinician, and now treat a partly read gene as No Result in recommendation lookup.
