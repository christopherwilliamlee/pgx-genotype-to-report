# Licences of the bundled data

The code is under the MIT licence (see `LICENSE`). The reference data it reads, and the example
reports generated from it, come from two sources with licences of their own. Those licences travel
with the files, whatever is done with the code.

## ClinPGx (formerly PharmGKB) — CC BY-SA 4.0

**Files:** `data/clinpgx_annotations.xlsx`, `data/clinpgx_source.json`, and the gene-by-gene section
of every report in `examples/`, which quotes those texts.

ClinPGx grants use of its data under the
[Creative Commons Attribution-ShareAlike 4.0 International Licence](http://creativecommons.org/licenses/by-sa/4.0/)
([full text](https://creativecommons.org/licenses/by-sa/4.0/legalcode)). ClinPGx is an NIH/NHGRI
sponsored research project (U24HG015244).

- **Attribution.** Source: ClinPGx (<https://www.clinpgx.org>), see
  [how to cite ClinPGx](https://www.clinpgx.org/page/citingClinpgx). Each annotation in the workbook
  carries the URL of the ClinPGx page it comes from. ClinPGx does not endorse this work.
- **Share-alike.** Anyone who redistributes these files, or anything derived from them, must do so
  under CC BY-SA 4.0 as well, and may not add legal or technical restrictions on top.
- **Changes made here**, as the licence requires them to be indicated:
  - a subset was taken: clinical annotations of evidence levels 1A to 2A for the sixteen variants
    the demo participants carry (each row keeps its own `updated` date; the most recent annotation
    update in this copy of ClinPGx is 2026-02-03);
  - the fields were renamed and reshaped into two tables (`annotations`, `genotype_texts`);
  - runs of whitespace inside the annotation texts were collapsed to single spaces.
  - **The annotation texts themselves were not edited**: they are quoted as ClinPGx publishes them.
- **Terms of use.** ClinPGx data is for research purposes and may not be offered for sale, in whole
  or in part, as a commercial item. Its accuracy is not guaranteed.

## CPIC — CC0 1.0

**Files:** `data/cpic.json` (allele definitions, phenotypes and drug recommendations), exported from
the CPIC database on 2026-10-24, and `data/cpic_frequencies.json` (allele frequencies by population
group, from the CPIC API view `population_frequency_view`, fetched on 2026-12-31).

CPIC content is published free of restriction under the
[CC0 1.0 Universal Public Domain Dedication](https://creativecommons.org/publicdomain/zero/1.0/).
CPIC requests attribution, which is given here: CPIC®, <https://clinpgx.org/>, accessed 2026-10-24.

CPIC guidelines and content are subject to updates and modifications; refer to
<https://www.clinpgx.org/cpic> for the current content, and read the relevant guideline pages before
using CPIC data for any gene/drug pair, because nuances in the guidelines are not obvious from the
database tables alone. CPIC® is a registered service mark of the US Department of Health & Human
Services; the CPIC logo and acronym are not reproduced here beyond this attribution.

**Disclaimer, as CPIC states it:** CPIC guidelines reflect expert consensus based on the clinical
evidence and peer-reviewed literature available when they were written, and are intended only to
assist clinicians in decision making and to identify questions for further research. They are
limited in scope, do not account for individual variations among patients, and cannot be considered
inclusive of all proper methods of care. It remains the responsibility of the healthcare provider to
determine the best course of treatment for a patient. CPIC assumes no responsibility for any injury
or damage arising out of or related to any use of its guidelines, website or database, or for any
errors or omissions.

## The reports

This is research code and a demonstration, not a clinical device. The example reports are generated
from fictional participants. Because they quote ClinPGx annotation texts, a report produced by this
code and then redistributed carries the CC BY-SA 4.0 obligations above.
