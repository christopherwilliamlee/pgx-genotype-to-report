# Pharmacogenetics: from genotype to report

[![tests](https://github.com/christopherwilliamlee/pgx-genotype-to-report/actions/workflows/tests.yml/badge.svg)](https://github.com/christopherwilliamlee/pgx-genotype-to-report/actions/workflows/tests.yml)

Takes a participant's genotypes, calls the diplotype and phenotype of each pharmacogene from the
[CPIC](https://cpicpgx.org) tables, finds the drug recommendations that apply, matches every variant
to the clinical annotations published by [ClinPGx](https://www.clinpgx.org) (formerly PharmGKB), and
writes two PDF reports: one in plain language for the participant and one for their clinician.

> **Demonstration.** The six participants in `data/demo_genotypes.xlsx` are invented, and so are the
> example reports in `examples/`. This is research code, not a clinical device, and nothing here
> comes from a real person.

| | |
|---|---|
| **Example output** | [`examples/DEMO-02_patient.pdf`](examples/DEMO-02_patient.pdf), [`examples/DEMO-02_clinician.pdf`](examples/DEMO-02_clinician.pdf) |
| **The hard part** | [`pgx/caller.py`](pgx/caller.py): diplotypes from unphased genotypes, and [`pgx/annotations.py`](pgx/annotations.py): matching a genotype to its annotation |
| **Tests** | [`tests/test_pgx.py`](tests/test_pgx.py) |
| **Validation** | [`docs/validation.md`](docs/validation.md): 10 public 1000 Genomes samples against PharmCAT and the GeT-RM consensus |

## Run it

```bash
pip install -r requirements.txt
python -m playwright install chromium      # only needed for the PDFs
python make_reports.py                     # reads the workbook, writes output/
```

```
DEMO-02: 757 genotypes, cards: CYP2C19, SLCO1B1, ClinPGx findings: 57
...
12 PDF reports in /home/you/pgx-genotype-to-report/output
```

`python make_reports.py --help` lists every option with examples: one participant
(`make_reports.py DEMO-02`), one version (`--version patient`), another directory (`--output
reports`), and `--html-only` to skip Chromium. To try your own case, edit the `genotypes` sheet of
the workbook and run it again.

## Programs used, and what each one is for

| Program | What it does here | Needed for |
|---|---|---|
| [Python 3](https://www.python.org) | Runs everything; tested with 3.13 | Always |
| [openpyxl](https://openpyxl.readthedocs.io) | Reads the two Excel workbooks, and writes them in `scripts/` | The demo |
| [Jinja2](https://jinja.palletsprojects.com) | Fills `templates/report.html.j2` with the results, producing the HTML report | Always |
| [Playwright](https://playwright.dev/python/) with Chromium | Opens the HTML in a browser with no window and prints it to PDF | PDFs only; `--html-only` skips it |
| [PostgreSQL](https://www.postgresql.org) with [psycopg](https://www.psycopg.org) | Holds the same tables as the workbooks, and lets Python read them | `--database` only |
| [pytest](https://docs.pytest.org) | Runs the tests in `tests/` | Checking changes |
| [ruff](https://docs.astral.sh/ruff/) | Lints the code, configured in `ruff.toml` | Checking changes |

The Python packages are in `requirements.txt`. PostgreSQL is a separate program, and the demo does
not need it.

## What is in each Excel workbook

### `data/demo_genotypes.xlsx`: the participants

Six invented participants. This is the workbook to edit to try another case.

| Sheet | Rows | One row is | Columns |
|---|---|---|---|
| `about` | 4 | A note | Free text on where the data comes from |
| `participants` | 6 | One participant | `code`, `name`, `assay` |
| `genotypes` | 4,488 | One DNA position read in one participant | `code`, `rsid`, `allele1`, `allele2` |

| Column | Meaning |
|---|---|
| `code` | Participant code, `DEMO-01` to `DEMO-06`; links the two sheets and names the report files |
| `name` | Fictional name printed on the report |
| `assay` | `exome` or `genome`; used to say which positions the test could not read |
| `rsid` | Identifier of the variant, such as `rs4244285` |
| `allele1`, `allele2` | The base on each of the two copies, such as `G` and `A`; order does not matter, and an empty cell means not read |

### `data/clinpgx_annotations.xlsx`: what each genotype means

A subset of the ClinPGx clinical annotations: 16 variants in 10 gene entries, evidence levels 1A to 2A.

| Sheet | Rows | One row is | Columns |
|---|---|---|---|
| `about` | 9 | A note | Source, licence and changes made |
| `annotations` | 65 | One annotation: a variant and the drugs it affects | `annotation_id`, `gene`, `rsid`, `level`, `drugs`, `category`, `population`, `url`, `updated` |
| `genotype_texts` | 195 | The text for one genotype of one annotation, three per annotation | `annotation_id`, `genotype`, `text` |

| Column | Meaning |
|---|---|
| `annotation_id` | ClinPGx identifier; links the two sheets |
| `gene`, `rsid` | The gene and the variant |
| `level` | ClinPGx level of evidence: 1A is the strongest, then 1B and 2A |
| `drugs` | Drug or drugs, separated by `;` |
| `category` | What the variant affects: `Toxicity`, `Efficacy`, `Dosage`, `Metabolism/PK` or `Other` |
| `population` | `Pediatric` when the annotation is about children, otherwise empty |
| `url`, `updated` | Page of the annotation, cited in the report, and the date ClinPGx last updated it |
| `genotype` | The two bases, such as `CT` |
| `text` | The sentence ClinPGx publishes for that genotype, printed unchanged in the report |

### The other files in `data/`

| File | What it holds |
|---|---|
| `cpic.json` | CPIC tables: which bases define each allele, the function of each allele, the phenotype of each pair, and the recommendation for each drug |
| `patient_texts.csv` | The plain-language text of the participant's cards: `key` (gene and phenotype), `title`, `explanation`, `what_to_do` |
| `clinpgx_source.json` | The annotations from which `scripts/make_clinpgx_workbook.py` writes the workbook |

## What comes out

Each participant gets two reports in `output/`, each as HTML and PDF: `DEMO-02_patient` in plain
language and `DEMO-02_clinician` with the technical detail.

| Section | Participant | Clinician |
|---|---|---|
| Cards: genes whose result changes a prescription, and the drugs affected | With an explanation and what to do | With the CPIC recommendation for each drug |
| Summary: genes with no change, only partly read, with an unclear result, and not assessed | Yes | Yes |
| Gene by gene: each variant, its genotype, and the ClinPGx text for it | Yes | Yes |
| Variants: genotype, and whether it is in one copy or two | Genes behind a result or with an unclear one | All variants found |
| All genes: diplotype, phenotype, positions read out of the total | No | Yes |
| Quality control: genotypes read, and annotations that could not be matched | No | Yes |
| References, numbered in the text | Yes | Yes |

### Results of the demo

Running `python make_reports.py` on the workbooks as they are gives:

| Participant | Assay | Genotypes read | Results that change a prescription | Main drugs affected | ClinPGx findings |
|---|---|---|---|---|---|
| DEMO-01 | exome | 757 | None | None | 57 |
| DEMO-02 | exome | 757 | *CYP2C19* `*2/*2`, poor metabolizer; *SLCO1B1* `*5/*5`, poor function | Clopidogrel, some antidepressants and proton pump inhibitors; statins | 57 |
| DEMO-03 | exome | 757 | *DPYD* `Reference/c.1905+1G>A (*2A)`, intermediate metabolizer | Fluorouracil, capecitabine | 57 |
| DEMO-04 | genome | 758 | *CYP2C9* `*3/*3`, poor metabolizer; *TPMT* `*1/*3A`, intermediate metabolizer | Some anti-inflammatories, phenytoin; thiopurines | 57 |
| DEMO-05 | exome | 701 | *CYP2C19* `*38/*2`, intermediate metabolizer | Clopidogrel, some antidepressants and proton pump inhibitors | 55 |
| DEMO-06 | genome | 758 | *RYR1* `Reference/c.1840C>T`, malignant hyperthermia susceptibility; *CYP3A5* `*1/*3`, intermediate metabolizer; *NAT2* `*5/*5`, poor metabolizer | Inhaled anesthetics and succinylcholine; tacrolimus; hydralazine | 57 |

- **Why 57 findings and not 65.** Annotations that differ only in the drug name are merged into one.
- **Why DEMO-05 has fewer.** It was built with no genotypes for *TPMT*, *NUDT15* and *UGT1A1*, to show
  that a gene that was not read is reported as not assessed, never as normal.
- **DEMO-04's TPMT is reported with two readings.** It is heterozygous at both positions that define
  *\*3A*, so the report writes `*1/*3A OR *3B/*3C`: an intermediate metabolizer with the variants on
  one chromosome, which is what CPIC assumes and what the recommendation follows, or a poor
  metabolizer with one on each. Genotyping the parents is what settles it.
- **Never assessed here:** *CYP2D6*, *G6PD*, *HLA-A*, *HLA-B* and *MT-RNR1*, in any participant.

## Where the data comes from

Two kinds of data go in: the participants' genotypes, and the reference tables (CPIC allele
definitions and recommendations, ClinPGx clinical annotations). The demo reads both from files so
that it runs straight from a download, and the same code reads PostgreSQL, which is how it runs on
real data:

```bash
python db/load_demo.py postgresql://user@localhost/pgx_demo   # creates the tables, loads the demo
python make_reports.py --database postgresql://user@localhost/pgx_demo
```

The two workbooks mirror the database tables one for one: `participants` and `genotypes` against
`pgx.participants` and `pgx.genotypes`, `annotations` and `genotype_texts` against
`clinpgx.annotations` and `clinpgx.genotype_texts`. Tests assert that both sources return the same
participants and the same annotations, and that the reports come out byte for byte identical
whichever source they were built from; a job in `.github/workflows/tests.yml` runs them against a
real PostgreSQL on every push. That identity is not free: references are numbered as they first
appear in the report, so the annotations are sorted on the way in, with the key the SQL query uses.
A test shuffles them to check that nothing downstream depends on the order they arrived in. Names
live in a separate schema (`pgx_restricted`), so an account that may read
genotypes but not names still produces reports, carrying only the participant code.

## Clinical annotations

A diplotype-level guideline covers a handful of genes. ClinPGx annotates single variants, with one
text for each of the three genotypes, which is what fills the gene-by-gene section of the report.
Matching a genotype to an annotation is not a string comparison, so
[`pgx/annotations.py`](pgx/annotations.py) handles:

- **The opposite strand.** `rs9923231 GA` and `rs9923231 CT` are the same genotype; at A/T and C/G
  variants the flip cannot be told from the other homozygote, so it is not attempted.
- **Indels.** A deletion read as `CTT/C` is `CTT/del` in ClinPGx notation.
- **One chromosome.** A hemizygous call on the X chromosome matches a single-allele row.
- **The same sentence, a dozen times.** ClinPGx writes one annotation per drug, so an item that
  differs only in the drug name is merged and lists every drug, with one reference each.

A variant that was read but could not be matched is listed in the clinician report's quality control
section rather than dropped.

## How the caller works

CPIC defines each allele by its bases at a set of positions. Genotypes from an exome or a genome
are unphased, so the caller tests every pair of alleles and keeps those that explain both observed
bases at every comparable position. Among them it prefers the pair with the fewest non-reference
alleles, so TPMT heterozygous at two positions is reported as `*1/*3A` rather than `*3B/*3C`. That
answers which diplotype is most likely, not which ones are possible. When another pair explains the
same genotypes with a *different* phenotype, the two are written as one result, in the convention
CPIC reporting uses: `*1/*3A OR *3B/*3C`. The order is not cosmetic. CPIC assigns a pair of variants
found together to the same chromosome[^cpic2025], so `*1/*3A` stays the called diplotype and the
phenotype the recommendation is looked up with; the reading in *trans* is rare — the compound
`*3B/*3C` is estimated at about 1 in 515,861 in Europeans[^cpic2018] — so the report presents it as
a remote possibility rather than an equal one, and says that genotyping the parents is what settles
it. What it does not do is drop it. When
several diplotypes explain the genotypes equally well, which is a different situation (nothing makes
one of them rarer), the most severe is written first and the others follow after `OR`. Severity is the
lowest activity score where a gene has a score, as CPIC advises when phase is unknown, and the lowest
sum of allele function ranks (no function, decreased, normal, increased) where it has none, as in NAT2.
It was once only the first of these; the other took whichever pair came first, and a heterozygous
341T>C and 590G>A with a homozygous 803G>A came out as `*30/*4` (Intermediate) where `*16/*6` (Poor)
fits as well. Underestimating severity is the wrong side to err on. DPYD follows its own CPIC rule
and has its own branch.

Both points above come from the CPIC guideline supplements, which are published separately from the
guideline text and are **not** part of the `data/cpic.json` export bundled here; they are cited as
external sources and were not derived from this repository's data.

[^cpic2018]: Relling MV, Schwab M, Whirl-Carrillo M, et al. Clinical Pharmacogenetics Implementation
    Consortium Guideline for Thiopurine Dosing Based on TPMT and NUDT15 Genotypes: 2018 Update.
    *Clinical Pharmacology & Therapeutics*. 2019;105(5):1095-1105.
    [doi:10.1002/cpt.1304](https://doi.org/10.1002/cpt.1304) — supplemental tables.

[^cpic2025]: Maillard M, Schwab M, Whirl-Carrillo M, et al. Clinical Pharmacogenetics Implementation
    Consortium (CPIC) Guideline for Thiopurine Dosing Based on TPMT and NUDT15 Genotypes: 2025
    Update. *Clinical Pharmacology & Therapeutics*. 2026;119(4):916-927.
    [doi:10.1002/cpt.70209](https://doi.org/10.1002/cpt.70209) — supplemental material. A correction
    was published: *Clinical Pharmacology & Therapeutics*. 2026;119(6):1671-1672.
    [doi:10.1002/cpt.70298](https://doi.org/10.1002/cpt.70298).

Five things that are easy to get wrong, and what the code does about them:

- **A diplotype is not the whole answer.** The reports also list each position that was read and
  carries a variant, with the genotype and whether it is in one copy or two, so that a reader can
  see a single heterozygous variant rather than only the allele name.
- **A gene is not normal just because nothing was found.** Positions that were not genotyped are
  counted, reported as `positions read`, and the alleles that could have been missed are listed. An
  exome does not cover `CYP2C19 rs12248560`, so every exome report says the `*17` allele was not read.
  A gene with nothing found but altered-function alleles left unseen is reported as **only partly
  read**, separately from the genes that were read in full, in both versions of the report: a result
  built on a handful of positions is evidence of very little, and reading it as "normal" is the
  mistake the separation is there to prevent. In the per-gene table the diplotype and phenotype of such a
  gene read `not confirmed` and `partly read`, never `*1/*1` or `Normal Metabolizer`. A gene where not one position identifying an
  altered-function allele was read is reported as not assessed, with no diplotype at all.
- **A gene that was not assessed still changes prescribing.** CPIC has rows for exactly this, such as
  thiopurines with TPMT but no NUDT15. The report uses them and names the missing gene.
- **Strand.** Genotypes read on the opposite strand are flipped, except at A/T and C/G variants,
  where flipping cannot be detected and the caller refuses to guess.

The test suite covers these cases, all with synthetic genotypes. The one that matters most asserts
that a gene with an actionable phenotype is never listed among the genes with no change found; the
annotation tests assert that each of the three genotypes gets the text written for it.

## What the caller does not read

The caller compares single bases. A position where a CPIC allele is an insertion, a deletion or a
repeat is skipped, so **alleles defined only there are never called**, whatever the input holds.

| Gene | Never called | Note |
| --- | --- | --- |
| UGT1A1 | `*28`, `*36`, `*37` | `*28` is the actionable allele of the gene. It is a TA repeat (rs3064744) |
| CYP2C9 | `*6`, `*25` | |
| CYP3A5 | `*7` | |
| DPYD | `c.295_298delTCAT (*7)`, `c.1898delC (*3)` | |
| NUDT15 | `*6`, `*9`, `*13`, `*14`, `*18` | `*3` is called from its single-base position only |
| RYR1 | `c.51_53del`, `c.7042_7044delGAG`, `c.13994_13995delTCinsCT`, `c.14510delA` | |
| TPMT | `*42` | |

`*80+*28` and `*80+*37` of UGT1A1 are only partly read: the caller sees rs887829, not the repeat, and
lists them as alternatives of `*80`.

**Whether a gene is written as normal depends on how common the alleles it cannot read are.** For each
gene the caller adds up the CPIC frequencies of its unread altered-function alleles, population group by
group (`data/cpic_frequencies.json`, from `scripts/fetch_cpic_frequencies.py`), and takes the group where
the sum is highest, because it does not know the participant's ancestry. At **1% or more** (`ABSTAIN_FREQUENCY`
in `pgx/caller.py`; about 2% of people in that group would carry one) the gene is not called: it goes into
the "only partly read" group, and the diplotype and phenotype columns say `not confirmed` and `partly read`.
Below 1% the gene is called as usual and the report adds a line that names each unread allele and its
frequency, or says that CPIC publishes none.

The threshold is a judgement, not a CPIC rule. Where it falls today, with the highest group in brackets:

- UGT1A1: `*28` 41%, `*36` 8.4%, `*37` 5.7%, summing to 51% (African American/Afro-Caribbean). Not called.
- CYP3A5: `*7`, 12% (African American/Afro-Caribbean). The reference result is actionable and keeps its diplotype.
- NUDT15: `*6` 1.3% (East Asian), `*9` 0.18%, three with no frequency. 1.3% in all. Not called.
- CYP2C9: `*6` 0.88% (Sub-Saharan African), `*25` 0.2%. 0.88% in all. Called, risk named.
- DPYD: `c.295_298delTCAT` 0.018% (European), `c.1898delC` with no frequency. Called, risk named.
- TPMT: `*42`, with no frequency in CPIC's table. Called, risk named.

An allele with no frequency in CPIC's table adds nothing to the sum, and the report says so; that is not
evidence that it is rare. CYP2C9 sits 0.12 points under the threshold. A gene with no frequencies at all
in the table is not called, and neither is a gene read at so few positions that many alleles are unseen
(TPMT at one position). An altered result keeps its diplotype (`*1/*6`, say), with the unread alleles
listed beside it; those results can still hide a second allele on the other copy. In the drug
recommendations a partly read gene counts as CPIC's "No Result", never as a normal phenotype. The rule
covers the alleles with a known altered function, which is all of them except RYR1 `c.51_53del` and
`c.13994_13995delTCinsCT` (function uncertain in CPIC) and `c.14510delA` (normal).

CYP2D6, G6PD, HLA-A, HLA-B and MT-RNR1 are not called at all.

## Validation against PharmCAT and the GeT-RM consensus

On 10 public 1000 Genomes samples (86 gene-by-sample comparisons), this caller and the GeT-RM consensus **agree in 63, disagree in 13 and made no call in 10**; among the 76 cells it called, it agrees in 82.9% (PharmCAT against the same consensus: 75 of 86, 87.2%). A no call is a deliberate abstention, decided by the frequency of the alleles the caller cannot read, and is not counted as a disagreement. Of the 13 disagreements, 4 are this caller's limitation (UGT1A1 `*28` and NAT2 phase). The full comparison, with the three versions of the table, the attribution of every disagreement and the open questions, is in [`docs/validation.md`](docs/validation.md).

## Layout

```
LICENSE                  MIT, for the code
LICENSE-DATA.md          licences of the CPIC and ClinPGx data
make_reports.py          command line
pgx/caller.py            diplotype and phenotype from genotypes
pgx/recommendations.py   CPIC recommendations that change prescribing
pgx/sources.py           Excel, PostgreSQL or VCF, same objects out
pgx/gvcf.py              gVCF reference blocks to genotypes, with quality thresholds
pgx/getrm.py             how the GeT-RM consensus table is read
pgx/nomenclature.py      published allele names against current ones
pgx/concordance.py       what counts as the same call
pgx/report.py            report content, HTML and PDF
pgx/annotations.py       ClinPGx annotations, and matching them to a genotype
data/cpic.json           CPIC tables, exported 2026-10-24
data/cpic_frequencies.json  CPIC allele frequencies by population group, fetched 2026-12-31
data/clinpgx_annotations.xlsx  ClinPGx annotations and their texts, one sheet per table
data/demo_genotypes.xlsx  the six fictional participants and their genotypes
data/patient_texts.csv   plain-language card texts, editable without touching the code
scripts/make_demo_data.py       writes the fictional genotype workbook
scripts/fetch_cpic_frequencies.py  writes data/cpic_frequencies.json from the CPIC API
scripts/make_clinpgx_workbook.py  writes the annotation workbook from data/clinpgx_source.json
docs/validation.md       validation against PharmCAT and the GeT-RM consensus
db/                      schema and loader
```

## Credits and licences

The code is one thing and the data another, and they are under different licences.
[`LICENSE-DATA.md`](LICENSE-DATA.md) has the detail, including the changes made to the ClinPGx data
and the CPIC disclaimer.

- **Code**: written by Christopher William Lee, under the MIT licence ([`LICENSE`](LICENSE)).
- **ClinPGx** ([clinpgx.org](https://www.clinpgx.org)), formerly PharmGKB: the clinical annotation
  texts in `data/clinpgx_annotations.xlsx`, quoted unchanged, each with the URL of the annotation it
  comes from. ClinPGx data is under
  [CC BY-SA 4.0](http://creativecommons.org/licenses/by-sa/4.0/), so these files, and any report
  that quotes them, must be redistributed under that licence too, with attribution. ClinPGx is for
  research purposes and does not endorse this work.
- **CPIC** ([clinpgx.org/cpic](https://www.clinpgx.org/cpic)): allele definitions, phenotypes and
  recommendations, exported on 2026-10-24 and bundled here as `data/cpic.json`, published under
  [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/). CPIC® is a registered service mark
  of the US Department of Health & Human Services.

Guidelines and annotations are updated regularly, so check both sources for the current version
before relying on anything here. This is research code, not a clinical device.
