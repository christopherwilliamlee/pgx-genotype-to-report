"""Diplotype and phenotype calls from unphased genotypes, using the CPIC tables.

How it works
1. CPIC defines each allele by its bases at a set of positions. The reference allele lists every
   position; the other alleles list only the positions that define them.
2. A position is compared only if it was genotyped and all CPIC bases there are single nucleotides
   (or IUPAC codes). Indels and repeats are skipped and reported.
3. Every pair of alleles is tested, and the pairs that explain both observed bases at every
   comparable position are kept.
4. Among those, the pair with the fewest non-reference alleles wins (TPMT *1/*3A rather than
   *3B/*3C), then the one with the fewest unobserved positions. If a tie remains in an
   activity-score gene, the lowest score is reported.
5. Alleles whose defining positions were not genotyped cannot be seen. The gene is still called, and
   the alleles that could have been missed are listed.
"""
from __future__ import annotations

import itertools
import json
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
MISSING = {None, "", "0", ".", "N", "-"}

IUPAC = {
    "A": {"A"}, "C": {"C"}, "G": {"G"}, "T": {"T"},
    "R": {"A", "G"}, "Y": {"C", "T"}, "S": {"G", "C"}, "W": {"A", "T"}, "K": {"G", "T"}, "M": {"A", "C"},
    "B": {"C", "G", "T"}, "D": {"A", "G", "T"}, "H": {"A", "C", "T"}, "V": {"A", "C", "G"},
    "N": {"A", "C", "G", "T"},
}

# Genes that a list of SNP genotypes cannot assess safely
EXCLUDED_GENES = {
    "CYP2D6": "needs copy number and pseudogene resolution",
    "HLA-A": "needs HLA typing",
    "HLA-B": "needs HLA typing",
    "G6PD": "X-linked; not implemented",
    "MT-RNR1": "mitochondrial; not implemented",
}

# NAT2 does not follow the priority vocabulary of the other genes: CPIC marks every phenotype as high
# risk and has no "Normal". Only poor metabolizers change the hydralazine dose.
EXTRA_ACTIONABLE = {("NAT2", "Poor Metabolizer")}

# Important alleles that an exome usually misses: warn when the position has no genotype
CRITICAL_POSITIONS = {
    "CYP2C19": [("rs12248560", "the *17 allele was not read, so faster than normal metabolism cannot be ruled out")],
}

# Allele functions that do not indicate a known change
UNCHANGED_FUNCTION = ("normal", "uncertain", "unknown", "iv/normal")
# What a report writes in place of a diplotype and a phenotype when altered-function alleles of the
# gene could not be seen. That is every gene with an allele defined only by an indel or a repeat
# (README, "What the caller does not read"), and any gene whose key positions are missing in a sample.
NOT_CONFIRMED = "not confirmed"
PARTLY_READ = "partly read"
# A gene whose altered alleles could not be read is written as partly read only when those alleles are
# common enough to matter: when the sum of their allele frequencies, in the CPIC population group where
# it is highest, reaches this value. 1% of alleles means about 2% of people in that group carry one, so
# one result in fifty called normal would be wrong. Below it the gene is called as usual and the report
# names each unread allele with its frequency (GeneCall.residual_risk). The caller does not know the
# participant's ancestry, so the highest group is used; that errs towards abstaining. The value is a
# judgement, not a CPIC rule: with it UGT1A1 (*28 alone is 15 to 41%) and CYP3A5 (*7, up to 12%) abstain
# and TPMT (*42, no frequency in CPIC's table) does not. Which genes fall on each side, and how that
# changes with the value, is in the validation report.
ABSTAIN_FREQUENCY = 0.01
FREQUENCIES_PATH = Path(__file__).resolve().parent.parent / "data" / "cpic_frequencies.json"
# Function of an allele as a number, so that two alleles can be ranked the way activity scores are:
# the lower the sum, the more severe the phenotype. Anything else (uncertain, unknown) has no rank.
FUNCTION_RANK = {"no function": 0, "decreased function": 1, "normal function": 2, "increased function": 3}


def load_frequencies(path: Path = FREQUENCIES_PATH) -> dict[str, dict[str, dict[str, float]]]:
    """CPIC allele frequencies by gene, allele and population group (scripts/fetch_cpic_frequencies.py)."""
    return json.loads(path.read_text(encoding="utf-8"))["frequencies"]


def load_cpic(path: Path) -> dict:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def is_actionable(gene: str, phenotype: str, priority: str | None) -> bool:
    """Can this phenotype change prescribing? Uses CPIC's priority field, plus the NAT2 exception."""
    return (priority or "").startswith("Abnormal") or (gene, phenotype) in EXTRA_ACTIONABLE


@dataclass(frozen=True)
class Observation:
    """One genotyped position: the bases read, and how they compare with the CPIC reference base."""

    rsid: str
    genotype: str      # the two bases read, on CPIC's strand, e.g. "C/T"
    zygosity: str      # Ref/Ref, Ref/Alt or Alt/Alt
    defining: bool = False  # does this position define the reported diplotype?

    def __str__(self) -> str:
        return f"{self.rsid} {self.genotype} ({self.zygosity})"


@dataclass
class Allele:
    name: str
    is_reference: bool
    bases: dict[str, str]  # rsID -> base, IUPAC code or indel notation


@dataclass
class GeneCall:
    gene: str
    method: str
    status: str  # called | not_called | excluded
    diplotype: str = ""
    phenotype: str = ""
    activity_score: str = ""
    lookup_value: str = ""  # what the recommendation table is searched with
    actionable: bool = False
    positions_total: int = 0
    positions_read: int = 0
    observations: list[Observation] = field(default_factory=list)  # every position read in the gene

    @property
    def variants(self) -> list[Observation]:
        """Positions where at least one base differs from the CPIC reference."""
        return [o for o in self.observations if o.zygosity != "Ref/Ref"]

    @property
    def defining_variants(self) -> list[Observation]:
        """The variants behind the reported diplotype."""
        return [o for o in self.observations if o.defining]
    alternatives: list[str] = field(default_factory=list)
    phase_alternatives: list[tuple[str, str]] = field(default_factory=list)  # (diplotype, phenotype)
    # Diplotypes that explain the genotypes as well as the reported one and have another phenotype
    equal_readings: list[tuple[str, str]] = field(default_factory=list)  # (diplotype, phenotype)
    notes: list[str] = field(default_factory=list)
    limitations: list[str] = field(default_factory=list)  # what the participant needs to know was not read
    unread_alleles: list[str] = field(default_factory=list)  # altered-function alleles with no position read
    # Whether those alleles are common enough that the gene cannot be called (ABSTAIN_FREQUENCY)
    too_uncertain: bool = False
    unread_frequency: float = 0.0  # summed frequency of the unread alleles in the group where it is highest
    unread_group: str = ""
    # What a gene that was called anyway may still hide: (allele, highest frequency, population group),
    # with None where CPIC has no frequency for the allele
    residual_risk: list[tuple[str, float | None, str]] = field(default_factory=list)

    @property
    def indeterminate(self) -> bool:
        return self.status == "called" and self.phenotype in ("", "Indeterminate")

    @property
    def diplotype_shown(self) -> str:
        """The diplotype as the report writes it: `*1/*3A OR *3B/*3C` when phase is unknown.

        CPIC assigns variants found together to one chromosome, so the first reading is the one
        used for the recommendation. The alternative is far rarer, not impossible, and it is written
        alongside rather than as a separate result.

        A partly read gene has no diplotype to write. `diplotype` still holds what the positions
        that were read are compatible with (`*1/*1`), because the grouping logic needs it, but a
        report that printed it next to the gene would say the opposite of what the gene's own
        category says: that a normal result cannot be confirmed.
        """
        if self.partial:
            return NOT_CONFIRMED
        others = [dip for dip, _ in self.equal_readings + self.phase_alternatives]
        return " OR ".join([self.diplotype, *others]) if others else self.diplotype

    @property
    def phenotype_shown(self) -> str:
        """The phenotype as the report writes it; never "Normal Metabolizer" for a partly read gene."""
        return PARTLY_READ if self.partial else self.phenotype

    @property
    def partial(self) -> bool:
        """Nothing was found that changes prescribing, but altered alleles could not be seen.

        Such a result says only "no altered allele among the positions read". Reporting it as
        "no change found", next to genes that were read in full, invites the opposite reading.
        """
        return (self.status == "called" and not self.actionable
                and not self.indeterminate and self.too_uncertain)


class GeneModel:
    """CPIC allele definitions of one gene."""

    def __init__(self, alleles: list[Allele]):
        self.alleles = {a.name: a for a in alleles}
        self.reference = next((a for a in alleles if a.is_reference), None)
        self.usage: Counter[str] = Counter()
        if self.reference:
            for a in alleles:
                self.usage.update(self.required(a))
        # Informative = required by at most half of the alleles. CYP2C19 rs3758581, for example, is in
        # nearly every allele and identifies none of them.
        self.informative_limit = max(1, len(alleles) // 2)

    def required(self, allele: Allele) -> list[str]:
        """Positions where the allele must differ from the reference."""
        ref = self.reference.bases
        return [rs for rs, base in allele.bases.items()
                if not IUPAC.get(base, set()) & IUPAC.get(ref.get(rs, ""), set())]

    def informative(self, rsids: list[str]) -> list[str]:
        return [rs for rs in rsids if self.usage[rs] <= self.informative_limit]

    def bases_at(self, allele: Allele, rs: str) -> set[str]:
        return IUPAC.get(allele.bases.get(rs, self.reference.bases.get(rs)), set())

    def explains(self, a: Allele, b: Allele, observed: dict[str, tuple[str, str]]) -> bool:
        for rs, (g1, g2) in observed.items():
            in_a, in_b = self.bases_at(a, rs), self.bases_at(b, rs)
            if not ((g1 in in_a and g2 in in_b) or (g2 in in_a and g1 in in_b)):
                return False
        return True

    def is_candidate(self, allele: Allele, observed: dict[str, tuple[str, str]]) -> bool:
        """Is there evidence for this allele, and none against it?"""
        if allele.is_reference:
            return False
        required = self.required(allele)
        if any(rs in observed and not IUPAC.get(allele.bases[rs], set()) & set(observed[rs]) for rs in required):
            return False
        if any(rs in observed for rs in self.informative(required)):
            return True
        # Background alleles such as CYP2C19 *1 need every one of their positions
        return bool(required) and all(rs in observed for rs in required)


class Caller:
    def __init__(self, cpic: dict, frequencies: dict | None = None):
        self.frequencies = load_frequencies() if frequencies is None else frequencies
        self.method = {g["gene"]: g["method"] for g in cpic["genes"]}
        alleles: dict[str, dict[str, Allele]] = {}
        for gene, name, is_reference, rsid, base in cpic["definitions"]:
            if rsid:
                a = alleles.setdefault(gene, {}).setdefault(name, Allele(name, is_reference, {}))
                a.bases[rsid] = base
        self.models = {gene: GeneModel(list(a.values())) for gene, a in alleles.items()}
        self.function = {(gene, name): (function, activity) for gene, name, function, activity in cpic["functions"]}
        self.phenotypes = cpic["phenotypes"]
        self._keys: dict[str, set[str]] = {}

    def _altered_alleles(self, gene: str, model: GeneModel):
        """Alleles of known altered function, each with the positions that identify it."""
        for a in model.alleles.values():
            function = (self.function.get((gene, a.name), ("", None))[0] or "").lower()
            if a.is_reference or not function or function.startswith(UNCHANGED_FUNCTION):
                continue
            required = model.required(a)
            yield a, (model.informative(required) or required)

    def key_positions(self, gene: str) -> set[str]:
        """Every position that identifies an altered-function allele of the gene.

        Read none of them and the gene was not really tested, whatever the other positions say.
        """
        if gene not in self._keys:
            model = self.models.get(gene)
            self._keys[gene] = set() if model is None or model.reference is None else {
                rs for _, positions in self._altered_alleles(gene, model) for rs in positions}
        return self._keys[gene]

    def call_all(self, genotypes: dict[str, tuple[str, str]], assay: str = "exome") -> list[GeneCall]:
        return [self.call(g, genotypes, assay) for g in sorted(set(self.method) | set(EXCLUDED_GENES))]

    def call(self, gene: str, genotypes: dict[str, tuple[str, str]], assay: str = "exome") -> GeneCall:
        method = self.method.get(gene, "")
        if gene in EXCLUDED_GENES:
            return GeneCall(gene, method, "excluded", notes=[EXCLUDED_GENES[gene]])
        model = self.models.get(gene)
        if model is None or model.reference is None:
            return GeneCall(gene, method, "not_called", notes=["no reference allele in CPIC"])

        call = GeneCall(gene, method, "called", positions_total=len(model.reference.bases))
        observed = self._observe(model, genotypes, call)
        call.positions_read = len(observed)
        if not observed:
            call.status = "not_called"
            return call

        key = self.key_positions(gene)
        if key and not key & set(observed):
            call.status = "not_called"
            call.notes.append(f"{len(observed)} position(s) read, none of which identifies an "
                              "altered-function allele")
            return call

        self._list_blind_spots(model, observed, call, assay)
        found = self._dpyd(model, observed, call) if gene == "DPYD" else self._best_pair(model, observed, call)
        if found and call.positions_read < call.positions_total:
            call.notes.append(f"{call.positions_total - call.positions_read} of {call.positions_total} CPIC positions "
                              "have no genotype; alleles defined only by them were assumed absent")
        return call

    # ---------------------------------------------------------------- steps

    def _observe(self, model: GeneModel, genotypes: dict, call: GeneCall) -> dict[str, tuple[str, str]]:
        """Genotypes that can be compared with the CPIC definitions, on CPIC's strand."""
        observed, skipped = {}, []
        for rs in model.reference.bases:
            if rs not in genotypes:
                continue
            pair = genotypes[rs]
            values = {a.bases[rs] for a in model.alleles.values() if rs in a.bases}
            if any(v not in IUPAC for v in values) or any(len(base) != 1 for base in pair):
                skipped.append(rs)
                continue
            allowed = set().union(*(IUPAC[v] for v in values))
            if not set(pair) <= allowed:
                flipped = tuple(COMPLEMENT.get(base, base) for base in pair)
                # A/T and C/G variants read the same on both strands, so they are never flipped
                if set(flipped) <= allowed and allowed not in ({"A", "T"}, {"C", "G"}):
                    pair = flipped
                    call.notes.append(f"{rs}: read on the opposite strand")
                else:
                    call.notes.append(f"{rs}: genotype {'/'.join(pair)} does not match the CPIC bases")
                    continue
            observed[rs] = pair
            call.observations.append(_observation(rs, pair, IUPAC[model.reference.bases[rs]]))
        if skipped:
            call.notes.append(f"indels or repeats not compared: {', '.join(skipped)}")
        return observed

    def _list_blind_spots(self, model: GeneModel, observed: dict, call: GeneCall, assay: str) -> None:
        if assay == "exome":
            call.limitations = [text for rs, text in CRITICAL_POSITIONS.get(call.gene, []) if rs not in observed]
        for a, key_positions in self._altered_alleles(call.gene, model):
            if key_positions and not any(rs in observed for rs in key_positions):
                call.unread_alleles.append(a.name)
        self._weigh_unread(call)

    def _weigh_unread(self, call: GeneCall) -> None:
        """Decide, by allele frequency, whether the alleles that could not be read stop the call."""
        if not call.unread_alleles:
            return
        table = self.frequencies.get(call.gene)
        if table is None:  # nothing to weigh them with: abstain
            call.too_uncertain = True
            return
        by_group: dict[str, float] = {}
        for name in call.unread_alleles:
            for group, value in table.get(name, {}).items():
                by_group[group] = by_group.get(group, 0.0) + value
        call.unread_group, call.unread_frequency = max(by_group.items(), key=lambda kv: kv[1], default=("", 0.0))
        call.too_uncertain = call.unread_frequency >= ABSTAIN_FREQUENCY
        for name in call.unread_alleles:
            groups = table.get(name)
            top = max(groups.items(), key=lambda kv: kv[1]) if groups else None
            call.residual_risk.append((name, top[1] if top else None, top[0] if top else ""))

    def _best_pair(self, model: GeneModel, observed: dict, call: GeneCall) -> bool:
        candidates = [model.reference] + [a for a in model.alleles.values() if model.is_candidate(a, observed)]
        pairs = [p for p in itertools.combinations_with_replacement(candidates, 2) if model.explains(*p, observed)]
        if not pairs:
            call.status = "not_called"
            call.notes.append("no pair of CPIC alleles explains the observed genotypes")
            return False

        def cost(pair):
            # 1st: fewer non-reference alleles; 2nd: fewer unobserved positions; 3rd: simpler alleles
            others = [a for a in pair if not a.is_reference]
            unobserved = sum(rs not in observed for a in others for rs in model.required(a))
            return len(others), unobserved, sum(len(model.required(a)) for a in others)

        best = min(map(cost, pairs))
        explained = [(a, b, *self._interpret(call.gene, a, b)) for a, b in pairs]
        results = [r for r in explained if cost((r[0], r[1])) == best]
        # Several diplotypes can explain the same genotypes at the same cost, and without phase
        # nothing says which one the person has. The report writes the most severe one first, by
        # one rule for every gene: the lowest activity score where there is a score, the lowest
        # summed function rank where there is not (NAT2, for example). The two used to differ, and
        # the one without a score took whichever pair came first, which for NAT2 was Intermediate
        # where the other equally likely reading is Poor. Underestimating severity is the wrong
        # side to err on, so the other readings are written after it instead of left out.
        if call.method == "ACTIVITY_SCORE":
            results.sort(key=lambda r: float(r[2]) if r[2] != "n/a" else 99)
        else:
            results.sort(key=lambda r: (r[3] == "Indeterminate", self._severity(call.gene, r[0], r[1])))
        a, b, score, phenotype, priority = results[0]

        for allele in {a.name: a, b.name: b}.values():
            self._note_inferred(model, allele, observed, call)
        defining = self._defining_positions(model, call.gene, (a, b), observed)
        call.observations = _mark_defining(call.observations, defining)
        call.diplotype = _diplotype(a.name, b.name, model.reference.name)
        self._set_phenotype(call, phenotype, priority, score)

        if len(results) > 1:
            call.alternatives = [_diplotype(r[0].name, r[1].name, model.reference.name) for r in results[1:]]
            known = {r[3] for r in results if r[3] != "Indeterminate" and r[2] != "n/a"} or {r[3] for r in results}
            if len(known) > 1:
                for r in results[1:]:
                    entry = (_diplotype(r[0].name, r[1].name, model.reference.name), r[3])
                    if r[3] not in (phenotype, "Indeterminate") and entry not in call.equal_readings:
                        call.equal_readings.append(entry)
                call.notes.append(
                    "phase unknown: reported as " + call.diplotype_shown + ", which explains the genotypes as "
                    "well as " + ", ".join(f"{dip} ({pheno})" for dip, pheno in call.equal_readings)
                    + "; the reading with the most severe phenotype is written first ("
                    + ("lowest activity score" if call.method == "ACTIVITY_SCORE" else "most reduced function")
                    + ")")

        # Preferring the pair with the fewest non-reference alleles answers "which diplotype is most
        # likely", not "which diplotypes are possible". Two heterozygous variants read without phase
        # are *1/*3A if they sit on one chromosome and *3B/*3C if on both, and CPIC gives those two
        # different phenotypes. CPIC assumes the first, which is why it stays the called diplotype
        # and drives the recommendation; the second is orders of magnitude rarer, not impossible, so
        # it is written alongside it (`*1/*3A OR *3B/*3C`) instead of being dropped or given equal
        # weight. Only phase settles it, and in practice that means genotyping the parents.
        for other in explained:
            if cost((other[0], other[1])) == best or other[3] in (phenotype, "Indeterminate"):
                continue
            entry = (_diplotype(other[0].name, other[1].name, model.reference.name), other[3])
            if entry not in call.phase_alternatives:
                call.phase_alternatives.append(entry)
        if call.phase_alternatives:
            call.phase_alternatives.sort()
            call.notes.append(
                f"reported as {call.diplotype_shown}: CPIC assumes the variants are on the same "
                "chromosome, and the other reading, " + ", ".join(
                    f"{dip} ({pheno})" for dip, pheno in call.phase_alternatives)
                + ", is much rarer; genotyping the parents is what settles it")
        return True

    def _dpyd(self, model: GeneModel, observed: dict, call: GeneCall) -> bool:
        """DPYD: CPIC scores the two lowest-activity variants found, assumed to be on different alleles."""
        reference = model.reference.name
        found: dict[str, tuple[int, float]] = {}  # allele -> (copies, activity)
        for a in model.alleles.values():
            seen = [rs for rs in model.required(a) if rs in observed]
            if a.is_reference or not seen:
                continue
            copies = min(sum(base in IUPAC[a.bases[rs]] for base in observed[rs]) for rs in seen)
            if copies == 0:
                continue
            try:
                activity = float(self.function.get((call.gene, a.name), ("", None))[1])
            except (TypeError, ValueError):
                call.notes.append(f"{a.name}: activity unknown in CPIC")
                continue
            found[a.name] = (copies, activity)
            if activity < 1:
                self._note_inferred(model, a, observed, call)

        # An allele with two CPIC definitions (HapB3 and c.1129-5923C>G) counts once
        redundant = {n for n in found for m in found if n != m and n in m}
        reduced = sorted((activity, name) for name, (copies, activity) in found.items()
                         if name not in redundant and activity < 1 for _ in range(copies))
        chosen = (reduced + [(1.0, reference)] * 2)[:2]
        if len(reduced) > 2:
            call.notes.append("more than two reduced-function variants; lowest possible score used")
        elif len(reduced) == 2 and reduced[0][1] != reduced[1][1]:
            call.notes.append("two different variants, phase unknown: assumed on different alleles (worst case)")

        names = [name for _, name in chosen]
        positions = [rs for n in names if n != reference for rs in model.required(model.alleles[n]) if rs in observed]
        call.observations = _mark_defining(call.observations, positions)
        call.diplotype = _diplotype(*names, reference)
        score = f"{chosen[0][0] + chosen[1][0]:.1f}"
        self._set_phenotype(call, *self._phenotype(call.gene, "", "", score), score)
        return True

    # ---------------------------------------------------------------- lookups

    def _severity(self, gene: str, a: Allele, b: Allele) -> int:
        """Summed function rank of a diplotype: lower is more severe, 99 when a function has no rank."""
        ranks = [FUNCTION_RANK.get((self.function.get((gene, allele.name), ("", None))[0] or "").lower())
                 for allele in (a, b)]
        return 99 if None in ranks else sum(ranks)

    def _interpret(self, gene: str, a: Allele, b: Allele) -> tuple[str, str, str]:
        """(activity score, phenotype, priority) of a diplotype."""
        function_a, activity_a = self.function.get((gene, a.name), ("", None))
        function_b, activity_b = self.function.get((gene, b.name), ("", None))
        score = ""
        if self.method.get(gene) == "ACTIVITY_SCORE":
            try:
                score = f"{float(activity_a) + float(activity_b):.1f}"
            except (TypeError, ValueError):
                score = "n/a"
        return score, *self._phenotype(gene, function_a, function_b, score)

    def _phenotype(self, gene: str, function_a: str, function_b: str, score: str) -> tuple[str, str]:
        by_score = self.method.get(gene) == "ACTIVITY_SCORE"
        functions = sorted([function_a or "", function_b or ""])
        for g, phenotype, priority, fa, fb, total in self.phenotypes:
            if g == gene and (total == score if by_score else sorted([fa or "", fb or ""]) == functions):
                return phenotype, priority
        return "Indeterminate", "none"

    def _defining_positions(self, model: GeneModel, gene: str, pair, observed: dict) -> list[str]:
        """Positions behind the result: those of alleles that are neither reference nor normal."""
        positions: list[str] = []
        for a in pair:
            function = self.function.get((gene, a.name), ("", None))[0] or ""
            if a.is_reference or function.lower().startswith("normal"):
                continue
            seen = [rs for rs in model.required(a) if rs in observed]
            positions += model.informative(seen) or seen
        return positions

    @staticmethod
    def _note_inferred(model: GeneModel, allele: Allele, observed: dict, call: GeneCall) -> None:
        missing = [rs for rs in model.required(allele) if rs not in observed]
        if missing and not allele.is_reference:
            call.notes.append(f"{allele.name} inferred without a genotype at {', '.join(missing)}")

    @staticmethod
    def _set_phenotype(call: GeneCall, phenotype: str, priority: str, score: str) -> None:
        call.phenotype, call.activity_score = phenotype, score
        call.lookup_value = score if call.method == "ACTIVITY_SCORE" else phenotype
        call.actionable = is_actionable(call.gene, phenotype, priority)


def _observation(rs: str, pair: tuple[str, str], reference: set[str]) -> Observation:
    alt = [base not in reference for base in pair]
    zygosity = ("Ref/Ref", "Ref/Alt", "Alt/Alt")[sum(alt)]
    return Observation(rs, "/".join(sorted(pair)), zygosity)


def _mark_defining(observations: list[Observation], positions: list[str]) -> list[Observation]:
    defining = set(positions)
    return [Observation(o.rsid, o.genotype, o.zygosity, o.rsid in defining) for o in observations]


def _diplotype(a: str, b: str, reference: str) -> str:
    return "/".join(sorted([a, b], key=lambda name: (name != reference, name)))
