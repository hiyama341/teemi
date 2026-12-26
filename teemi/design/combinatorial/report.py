#!/usr/bin/env python
# MIT License
# Copyright (c) 2024, Technical University of Denmark (DTU)
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.

"""The one entry point, the result, and the three tables.

:func:`plan` runs the whole pipeline -- spec, sources, footprints, junction
splits, primers, PCRs, NEB temperatures, assembly verification -- and returns a
:class:`DesignResult`.  It writes no files: that is
:mod:`teemi.design.combinatorial.export`, which the caller invokes with
``result.designs``.

It is deterministic.  The same spec gives the same result, so ``hash(spec)``
keys a cache, and :meth:`DesignResult.to_dict` serialises under a bare
``json.dumps`` -- no pydna objects, no ``Seq``, no sets, no tuple keys.
``include_designs`` does not change it: every variant is verified either way,
and the flag only decides whether the assembled records are kept for export.

Every failure that is about the *input* -- an unparseable spec, an unreadable
part -- is caught here, at this one boundary, and becomes a critical diagnostic
rather than an exception out of :func:`plan`.  Every failure that is about the
*design* is a constraint breach, and the design still comes back carrying it.

The table columns keep the two Tm quantities apart by name, because conflating
them has caused real bugs.  A row carries machine-readable keys and the tables
render them through :data:`COLUMN_LABELS`, which is where the unit lives: a
primer row has ``footprint_Tm (C)`` and ``oligo_Tm (C)``, a PCR row has those
split ``_fwd``/``_rev``, and the annealing temperature is
``Ta_from_footprints (C)`` -- named for the pair it is allowed to come from,
which is never the tailed oligos.  Both Tm of a row come from one engine, named
once as ``tm_engine``; Ta keeps its own, because its model is a different one.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, replace
from math import ceil
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Tuple, Union

import pandas as pd
from pydantic import ValidationError
from Bio.SeqFeature import CompoundLocation, SimpleLocation
from Bio.SeqUtils import gc_fraction
from pydna.dseqrecord import Dseqrecord

from teemi.design.combinatorial.design import (
    BLOCKING_BOUNDS,
    FOLDED_SHARE_WORTH_SAYING,
    STRUCTURE_BOUNDS,
    Diagnostic,
    apply_slot_flags,
    plan_layout,
    FootprintError,
    Footprints,
    JunctionDesign,
    JunctionError,
    Layout,
    OligoPair,
    OligoStructures,
    PairStructures,
    PcrCheck,
    Variant,
    Violation,
    check_pcrs,
    design_footprints,
    junctions_for_spec,
    oligo_structures,
    oligo_violations,
    variant_oligos,
    variants,
)
from teemi.design.combinatorial.simulate import Verification, verify_variant
from teemi.design.combinatorial.sources import SourceError, SourceResolver
from teemi.design.combinatorial.spec import ID_SEPARATOR, DesignSpec, load_spec
from teemi.design.combinatorial.tm import (
    CONDITIONS,
    Conditions,
    FootprintTm,
    PcrOligos,
    PcrTemperatures,
    Tm,
    neb_pair_temperatures,
)

__all__ = [
    "InfeasibleDesignError",
    "PrimerRecord",
    "PcrRecord",
    "SyntheticFragment",
    "VariantPlan",
    "DesignResult",
    "plan",
    "variant_overview_dataframe",
    "primer_dataframe",
    "synthetic_fragment_dataframe",
    "synthetic_fragments_fasta",
    "pcr_dataframe",
    "pcr_worklist_dataframe",
    "whole_ties_down",
]

#: The readable projection of a primer row; everything else is behind ``full``.
PRIMER_COLUMNS = (
    "primer",
    "primer_id",
    "part_id",
    "direction",
    "n_uses",
    "length_nt",
    "gc_fraction",
    "sequence",
    "footprint",
    "footprint_len",
    "footprint_tm_c",
    "hairpin_folded_at_ta",
    "hairpin_3prime_paired",
    "hairpin_dg",
    "homodimer_dg",
    "primer3_clamped",
    "flagged_by",
    "price",
)

#: The readable projection of a PCR row.
PCR_COLUMNS = (
    "part_id",
    "forward_primer",
    "reverse_primer",
    "amplicon_bp",
    "ta_from_footprints",
    "footprint_tm_forward",
    "footprint_tm_reverse",
    "hairpin_folded_at_ta",
    "hairpin_3prime_paired",
    "heterodimer_dg",
    "three_prime_dimer_dg",
    "homodimer_dg_worst",
    "primer3_clamped",
    "flagged_by",
    # Last, because they are not a verdict: they are what the verdict above was
    # measured on, for checking a Tm against the engine that produced it.
    "footprint_len_forward",
    "footprint_len_reverse",
    "primer_len_forward",
    "primer_len_reverse",
)

#: Headings for the tables: the key a row carries -> what a reader should see.
#:
#: The unit belongs in the heading.  A dG read as cal/mol, or a structure Tm
#: read as a margin against Ta, is the kind of mistake these names are here to
#: stop, and a heading saying ``heterodimer_fwd_rev`` cannot be mistaken for a
#: single primer's homodimer.  Both Tm columns of a row come from one engine,
#: so one ``tm_engine`` heading covers them and the second is dropped.
COLUMN_LABELS = {
    "footprint_tm_c": "footprint_Tm (C)",
    "oligo_tm_c": "oligo_Tm (C)",
    "footprint_tm_engine": "tm_engine",
    "footprint_tm_forward": "footprint_Tm_fwd (C)",
    "footprint_tm_reverse": "footprint_Tm_rev (C)",
    "oligo_tm_forward": "oligo_Tm_fwd (C)",
    "oligo_tm_reverse": "oligo_Tm_rev (C)",
    "ta_from_footprints": "Ta_from_footprints (C)",
    # The same quantity as `ta_from_footprints`, named for what the worklist
    # does with it.  It is here and not in a local rename because the empty
    # plan and the full one were emitting two different headers for one file.
    "anneal_c": "anneal (C)",
    "hairpin_dg": "hairpin_deltaG (kcal/mol)",
    "hairpin_tm": "hairpin_Tm (C)",
    "homodimer_dg": "homodimer_deltaG (kcal/mol)",
    "homodimer_tm": "homodimer_Tm (C)",
    "heterodimer_dg": "heterodimer_fwd_rev_deltaG (kcal/mol)",
    "heterodimer_tm": "heterodimer_fwd_rev_Tm (C)",
    "three_prime_dimer_dg": "three_prime_dimer_deltaG (kcal/mol)",
    "homodimer_dg_worst": "worst_primer_homodimer_deltaG (kcal/mol)",
    "primer3_clamped": "not_analysable_over_60nt",
    # The range, because a bare 0.52 invites being read as 52 and the bounds
    # it is judged against are fractions.
    "gc_fraction": "GC_fraction (0-1)",
    # A bare column of ACGT does not say which end is which, and a footprint
    # read the wrong way round still looks like a primer.  Both of these are
    # the oligo's own orientation: the footprint is a literal suffix of the
    # sequence, which :func:`primer_dataframe`'s tests assert rather than
    # assume.
    "sequence": "sequence(5'-3')",
    "footprint": "footprint_sequence(5'-3')",
    "hairpin_folded_at_ta": "hairpin_folded_at_Ta (%)",
    "footprint_len_forward": "footprint_len_fwd (nt)",
    "footprint_len_reverse": "footprint_len_rev (nt)",
    "primer_len_forward": "primer_len_fwd (nt)",
    "primer_len_reverse": "primer_len_rev (nt)",
    "hairpin_3prime_paired": "hairpin_blocks_3prime",
}


class InfeasibleDesignError(ValueError):
    """Raised by :meth:`DesignResult.raise_for_status`."""

    def __init__(self, diagnostics: Sequence[Diagnostic]) -> None:
        super().__init__(
            f"{len(diagnostics)} blocking diagnostic(s): "
            + "; ".join(d.message for d in diagnostics)
        )
        self.diagnostics = tuple(diagnostics)


def _shared_id(uses: Sequence[str]) -> str:
    """The name of an oligo, given every junction that asked for it.

    A primer id is ``<left>__<right>_<direction>``, and an oligo two junctions
    share differs from each of them in one token -- two parts with the same end
    give the same tail on the same footprint.  Joining the distinct tokens
    position by position names every context the molecule serves and privileges
    none of them, so a reaction on ``AAA17732`` is not told to use a tube
    labelled ``AKF02530``.  Ids whose shape does not line up keep the first
    name rather than being spliced into a wrong one.
    """
    if len(uses) == 1:
        return uses[0]
    tokens = [use.split(ID_SEPARATOR) for use in uses]
    if len({len(parts) for parts in tokens}) != 1:
        return uses[0]
    columns = list(zip(*tokens))
    varying = [index for index, column in enumerate(columns) if len(set(column)) > 1]
    # Exactly one column may be merged, and never the last one.  Two differing
    # columns would name the cross product -- junctions the design need not
    # contain -- and the last column carries the ``_fw``/``_rv`` suffix, so
    # merging it buries the direction mid-name (``A__X_rv+Y_rv``).  Either way
    # the id falls back to one real name and ``used_as`` carries the rest.
    if len(varying) != 1 or varying[0] == len(columns) - 1:
        return uses[0]
    return ID_SEPARATOR.join(
        "+".join(sorted(set(column))) if index == varying[0] else column[0]
        for index, column in enumerate(columns)
    )


def _one_engine(engines: Iterable[str]) -> str:
    """The engine behind a column, named once instead of in every row.

    A per-row engine column said the same thing 142 times, because a degraded
    run gives up NEB for everything rather than half way.  If that ever stops
    being true this says so rather than quietly picking one.
    """
    seen = sorted(set(engines))
    return "/".join(seen) if seen else ""


def _severity(violation: Violation) -> str:
    """``error`` only where the design cannot be built; otherwise a flag.

    One rule, read off :data:`BLOCKING_BOUNDS`.  A thermodynamic prediction is
    a flag however hopeless it looks, and an unorderable primer is an error
    however good its thermodynamics are.  Whether anything could have avoided
    the breach is still recorded, in the message -- it says whether re-running
    with a search would help -- but it no longer decides whether the design is
    refused.
    """
    return "error" if violation.constraint in BLOCKING_BOUNDS else "warning"


def _flag_severity(violations: Sequence[Violation]) -> str:
    """The worst severity among a row's breaches, or ``""`` for none."""
    if not violations:
        return ""
    return _worst(_severity(violation) for violation in violations)


def _worst(severities: Iterable[str]) -> str:
    """``error`` beats ``warning`` beats nothing."""
    seen = set(severities)
    return "error" if "error" in seen else ("warning" if "warning" in seen else "")


def _dg_flagged(violations: Sequence[Violation]) -> bool:
    return any(v.constraint.endswith("_dg_min") for v in violations)


def _violated(violations: Sequence[Violation]) -> str:
    return ",".join(sorted({v.constraint for v in violations}))


@dataclass(frozen=True, slots=True)
class PrimerRecord:
    """One oligo to order, with the numbers that decide whether to order it.

    An oligo is identified by its **sequence**, not by its name: two junctions
    that happen to need the same molecule share one record, one tube and one
    line on the invoice.  :attr:`uses` lists every name that asked for it, so a
    reusable primer is visible as such instead of being ordered twice.

    :attr:`footprint_tm` and :attr:`oligo_tm` are the authoritative batched
    numbers for the annealing region and for the whole tailed molecule.  They
    are different quantities from the same engine and are never combined.
    """

    id: str
    part_id: str
    direction: str
    sequence: str
    footprint: str
    footprint_tm: Tm
    oligo_tm: Tm
    structures: OligoStructures
    violations: Tuple[Violation, ...]
    price: float
    #: Position in the order sheet, from 1.  ``label`` renders it zero-padded
    #: to three digits behind a ``p`` -- ``p007`` -- because that is what gets
    #: said at a bench and ``PRO_ANID_TEF1__gene_KP2612_000062_rv`` is not.
    #:
    #: THE ``p`` IS WHAT KEEPS IT TEXT.  Padded and a string so it sorts and
    #: lines up in a column, but a bare ``007`` is a number as far as a
    #: spreadsheet is concerned, and pasting a column of them drops the padding
    #: and leaves ``7`` on a vendor form.  A letter in front cannot be read as
    #: a quantity by anything, which matters most at exactly the step where it
    #: is copied out of here.
    #:
    #: ORDERED FIRST, HELD AFTER.  The numbers run down the construct as the
    #: walk met each molecule, except that every ``on_hand`` molecule sorts to
    #: the end -- so the order sheet, which is the oligos being bought, is
    #: ``p001`` to ``pN`` with no gaps in it.  The alternative was numbering
    #: strictly by the walk and letting the sheet skip, which reads as a
    #: missing tube rather than as a shorter order.  Every table uses these
    #: same labels, so nothing points at a number that is not there.
    #:
    #: A LABEL, NOT AN IDENTITY.  It is the molecule's position in *this* plan:
    #: deterministic, so the same spec always numbers the same way, but
    #: positional, so inserting a gene renumbers everything after it.  The
    #: sequence is the identity, and it is in the row beside the number for
    #: exactly that reason -- check it before ordering against a number you
    #: wrote down from an earlier run.
    number: int = 0
    uses: Tuple[str, ...] = ()
    #: Every part this molecule amplifies, unjoined.  :attr:`part_id` is the
    #: readable join of these; anything that has to name a real part uses this.
    part_ids: Tuple[str, ...] = ()
    #: Breached bounds no candidate in the sweep that produced this molecule
    #: avoided.  For an untailed terminal primer there was no sweep and no
    #: tail, so every structure bound it breaches is in here.
    unavoidable: Tuple[str, ...] = ()
    #: The coolest annealing temperature this molecule is used at, which is the
    #: one its hairpin is most folded at.  A shared oligo can sit in reactions
    #: with different Ta, so the worst of them is the one to report.
    anneal_ta: Optional[float] = None
    #: Whether a junction split produced this molecule.  A tailed primer's
    #: breach is reported as a diagnostic against its junction, where the split
    #: that caused it lives; the row still shows it either way.
    tailed: bool = False
    #: Already held, so off the order sheet and out of the price.  True only
    #: when EVERY part in :attr:`part_ids` sits at an ``on_hand`` slot: one
    #: molecule can amplify several parts, and an oligo shared with a part
    #: being ordered still has to be bought.  The reaction tables keep it,
    #: which is what makes the worklist followable without it, and it is
    #: numbered after everything being bought so the sheet stays consecutive.
    on_hand: bool = False

    @property
    def label(self) -> str:
        """``p001``: short enough to say out loud, and not a number."""
        return f"p{self.number:03d}"

    def to_dict(self) -> dict:
        return {
            "primer": self.label,
            "primer_id": self.id,
            "part_id": self.part_id,
            "direction": self.direction,
            "n_uses": len(self.uses),
            "used_as": ",".join(self.uses),
            "sequence": self.sequence,
            "length_nt": len(self.sequence),
            # The WHOLE tailed molecule, which is what `gc_fraction_min` and
            # `gc_fraction_max` are read on -- see `check_primer`.  Derived
            # here rather than stored, like the two lengths either side of it,
            # and from the same function the check uses, so the column and the
            # flag cannot disagree about one sequence.
            "gc_fraction": gc_fraction(self.sequence),
            "footprint": self.footprint,
            "footprint_len": len(self.footprint),
            "footprint_tm_c": self.footprint_tm.celsius,
            "footprint_tm_engine": self.footprint_tm.engine,
            "oligo_tm_c": self.oligo_tm.celsius,
            "oligo_tm_engine": self.oligo_tm.engine,
            **self.structures.to_dict(),
            # What a Tm cannot say: how much of the primer is tied up when it
            # has to anneal.  Blank rather than 0 where no Ta is known, so an
            # absent number is never read as "none folded".
            "hairpin_folded_at_ta": (
                None
                if self.anneal_ta is None
                else self.structures.folded_at(self.anneal_ta)
            ),
            "dg_flagged": _dg_flagged(self.violations),
            "flagged_by": _violated(self.violations),
            "flag_severity": _flag_severity(self.violations),
            "violations": [v.to_dict() for v in self.violations],
            "price": self.price,
            # Carried so a caller that prices or counts the oligos itself can
            # leave out the ones nobody is buying.  The order sheet drops the
            # key with the row.
            "on_hand": self.on_hand,
        }


@dataclass(frozen=True, slots=True)
class PcrRecord:
    """One reaction to run: its two primers, its temperatures, its structures.

    :attr:`structures` holds the *pair* measurements -- the two primers against
    each other.  A single primer's own hairpin and homodimer belong to the
    primer, not to the reaction, so they arrive here as
    :attr:`primer_violations` and as :attr:`homodimer_dg_worst`: without them a
    reaction carrying a flagged oligo would read as unflagged.
    """

    part_id: str
    forward_id: str
    reverse_id: str
    amplicon_bp: int
    temperatures: PcrTemperatures
    structures: PairStructures
    violations: Tuple[Violation, ...]
    #: The two primers' order-sheet numbers, so a reaction can be read without
    #: a sixty-character name in each cell.
    forward_label: str = ""
    reverse_label: str = ""
    primer_violations: Tuple[Violation, ...] = ()
    homodimer_dg_worst: Optional[float] = None
    #: The worse of the two primers' own verdicts, each scored against its own
    #: unavoidable set.  Pooling the two sets and scoring the pooled breaches
    #: against the union let a bound that is unavoidable for one primer
    #: downgrade the other primer's avoidable breach of the same bound.
    primer_severity: str = ""
    #: The worse of the two primers' hairpins at this reaction's own Ta, and
    #: whether either of them has its 3' end inside a stem.
    hairpin_folded_at_ta: Optional[float] = None
    hairpin_3prime_paired: bool = False
    #: What each number here was measured on: the footprint that Ta came from,
    #: and the whole molecule that goes in the tube.  Without them a Tm in this
    #: row cannot be checked against the engine that produced it, because
    #: nothing says how many bases it was given.
    footprint_len_forward: int = 0
    footprint_len_reverse: int = 0
    primer_len_forward: int = 0
    primer_len_reverse: int = 0

    def to_dict(self) -> dict:
        return {
            "part_id": self.part_id,
            "forward_primer": self.forward_label,
            "reverse_primer": self.reverse_label,
            "forward_primer_id": self.forward_id,
            "reverse_primer_id": self.reverse_id,
            "amplicon_bp": self.amplicon_bp,
            **self.temperatures.to_dict(),
            **self.structures.to_dict(),
            "homodimer_dg_worst": self.homodimer_dg_worst,
            "hairpin_folded_at_ta": self.hairpin_folded_at_ta,
            "hairpin_3prime_paired": self.hairpin_3prime_paired,
            "footprint_len_forward": self.footprint_len_forward,
            "footprint_len_reverse": self.footprint_len_reverse,
            "primer_len_forward": self.primer_len_forward,
            "primer_len_reverse": self.primer_len_reverse,
            "dg_flagged": _dg_flagged(self.violations + self.primer_violations),
            "flagged_by": _violated(self.violations + self.primer_violations),
            # The pair bounds are errors: the sweep optimises each junction on
            # its own and never searched this forward-against-reverse pairing,
            # so "nothing avoids it" has not been established for them.
            "flag_severity": "error" if self.violations else self.primer_severity,
            # Both sets, because ``flagged_by`` names bounds from both and a
            # consumer reading it then needs the observed value and the limit.
            # ``subject`` says which it was: a primer, or the pair.
            "violations": [
                v.to_dict() for v in self.violations + self.primer_violations
            ],
        }


@dataclass(frozen=True, slots=True)
class SyntheticFragment:
    """One part bought as synthetic double-stranded DNA rather than amplified.

    A **purchase of a different kind from an oligo**, and the reason this is its
    own record rather than a row in the primer table.  An oligo is priced per
    base, ordered by the hundred, and arrives single-stranded in a tube; a
    synthetic fragment is quoted by the vendor against its length and sequence
    and arrives ready to put in the assembly.  Putting the two in one table
    would make the oligo count and the oligo price wrong, and would offer a
    fragment to a bulk-oligo form that will not take it.

    No price, deliberately.  ``objective.price_per_base`` is an oligo price;
    vendors quote fragments by length tier, against the sequence, so a number
    derived from the oligo price here would read as a quote and be wrong.  The
    length and the sequence are what a quote is asked for with, and they are
    both here.
    """

    part_id: str
    #: The position the fragment sits at, by name if the spec gave one.
    position: str
    sequence: str
    #: Which slot mode request produced it: ``asked`` when the spec said
    #: ``ordered``, or the diagnostic code of the ``in_tail`` request that
    #: could not be honoured.
    because: str
    #: How many of the library's constructs contain it.
    in_constructs: int = 0

    @property
    def length_bp(self) -> int:
        return len(self.sequence)

    def to_dict(self) -> dict:
        return {
            "part_id": self.part_id,
            "position": self.position,
            "length_bp": self.length_bp,
            "in_constructs": self.in_constructs,
            "because": self.because,
            "sequence": self.sequence,
        }


@dataclass(frozen=True, slots=True)
class VariantPlan:
    """One member of the library: what it is made of and whether it assembles.

    :attr:`construct` is the assembled, annotated record, kept only when
    :func:`plan` was asked for ``include_designs`` and the verification found
    exactly one product.  It is the object :mod:`.export` writes.
    """

    id: str
    choices: Tuple[Tuple[str, str], ...]
    fragment_ids: Tuple[str, ...]
    length_bp: int
    verification: Verification
    construct: Optional[Dseqrecord] = None
    #: Position in the library, from 1.  A variant id names every part it is
    #: made of, which is precise and unquotable: "construct c014" is what gets
    #: written on a tube and said out loud, the same reason the primers are
    #: numbered.  Assigned in the order the variants come out of the spec, so
    #: it is stable for a given spec.
    #:
    #: ``c`` for the same reason the oligos take ``p``: a bare ``014`` in a
    #: spreadsheet column is the number 14, and the padding that makes the
    #: column line up is gone the moment it is pasted anywhere.  The two
    #: letters also say which series a number belongs to, which ``p001`` beside
    #: ``c001`` in a protocol could not before.
    number: int = 0
    #: The parts of this construct bought as synthetic fragments: assembled,
    #: but with no PCR and no primers, so they are deliberately NOT in
    #: :attr:`fragment_ids`, which is the PCR list.
    ordered_ids: Tuple[str, ...] = ()

    @property
    def label(self) -> str:
        """``c001``: zero-padded so it sorts, lettered so it stays text."""
        return f"c{self.number:03d}"

    def to_dict(self) -> dict:
        return {
            "construct": self.label,
            "id": self.id,
            "choices": [list(choice) for choice in self.choices],
            "fragment_ids": list(self.fragment_ids),
            "ordered_ids": list(self.ordered_ids),
            "length_bp": self.length_bp,
            "verification": self.verification.to_dict(),
        }


@dataclass(frozen=True, slots=True)
class DesignResult:
    """Everything :func:`plan` worked out, in one JSON-serialisable object."""

    spec: Optional[DesignSpec]
    diagnostics: Tuple[Diagnostic, ...] = ()
    footprints: Tuple[Footprints, ...] = ()
    junctions: Tuple[JunctionDesign, ...] = ()
    primers: Tuple[PrimerRecord, ...] = ()
    pcrs: Tuple[PcrRecord, ...] = ()
    variants: Tuple[VariantPlan, ...] = ()
    #: The parts to buy as synthetic double-stranded DNA, one record each.
    #: A second shopping list beside :attr:`primers`, not part of it.
    ordered: Tuple[SyntheticFragment, ...] = ()

    @property
    def errors(self) -> Tuple[Diagnostic, ...]:
        return tuple(d for d in self.diagnostics if d.severity in ("error", "critical"))

    @property
    def feasible(self) -> bool:
        """No blocking diagnostic: every bound met and every variant verified."""
        return not self.errors

    @property
    def designs(self) -> Tuple[VariantPlan, ...]:
        """The variants whose assembled construct is available to export."""
        return tuple(v for v in self.variants if v.construct is not None)

    @property
    def price(self) -> float:
        """What the oligos cost at the spec's price per base.

        What is actually bought, so an ``on_hand`` molecule is not in it: it is
        the order sheet's total, and quoting one that counts tubes already in
        the freezer would be the same error as listing them.
        """
        return sum(p.price for p in self.primers if not p.on_hand)

    def raise_for_status(self) -> None:
        if not self.feasible:
            raise InfeasibleDesignError(self.errors)

    def summary(self) -> str:
        verdicts = Counter(v.verification.verdict for v in self.variants)
        severities = Counter(d.severity for d in self.diagnostics)
        longest = max((len(p.sequence) for p in self.primers), default=0)
        # NO SPEC IS TWO STATES, and only one of them is "no design".  An
        # unparseable spec or an unreadable part stopped the pipeline before
        # anything existed, and the diagnostics are the whole answer.  A result
        # assembled outside :func:`plan` -- cloned at overhangs an enzyme
        # fixes, where there was nothing to spec -- has molecules behind it and
        # no plan, and ``variants`` is what tells the two apart.  Without this
        # the page a cloned build opens with said "no design:" and then
        # nothing, of a design that had closed and verified.
        if self.spec is None and not self.variants:
            return "no design: " + "; ".join(d.message for d in self.diagnostics)
        if self.spec is None:
            return "\n".join(
                (
                    "cloned at fixed overhangs, not planned: "
                    + ("feasible" if self.feasible else "INFEASIBLE"),
                    f"  {len(self.variants)} variants, {len(self.primers)} "
                    f"primers (longest {longest} nt), {len(self.pcrs)} PCRs",
                    # Said rather than zeroed: 0 junctions reads as a count of
                    # seams that were scored, and nothing here was.
                    "  nothing was searched, tuned or scored, so there are no "
                    "footprints, no junctions and no price per base",
                    "  assembly: "
                    + ", ".join(
                        f"{n} {verdict}" for verdict, n in sorted(verdicts.items())
                    ),
                    "  diagnostics: "
                    + (
                        ", ".join(
                            f"{n} {sev}" for sev, n in sorted(severities.items())
                        )
                        or "none"
                    ),
                )
            )
        design = self.spec.design
        return "\n".join(
            (
                f"{design.name} [{design.topology}] "
                f"{'feasible' if self.feasible else 'INFEASIBLE'}",
                f"  {len(self.variants)} variants from "
                f"{len(self.spec.positions)} positions, "
                f"{len(self.footprints)} parts",
                f"  {len(self.junctions)} junctions, "
                f"{sum(1 for j in self.junctions if j.feasible)} feasible, "
                f"homology {self.spec.primer_design.junction.homology_length} bp"
                + (
                    " ("
                    + ", ".join(
                        f"{n} by {who}"
                        for who, n in sorted(
                            Counter(j.designed_by for j in self.junctions).items()
                        )
                    )
                    + ")"
                    if self.junctions
                    else ""
                ),
                "  temperatures: "
                + ", ".join(
                    f"{what} {engine}"
                    for what, engine in (
                        (
                            "Tm",
                            _one_engine(p.footprint_tm.engine for p in self.primers),
                        ),
                        (
                            "Ta",
                            _one_engine(
                                p.temperatures.ta_from_footprints.engine
                                for p in self.pcrs
                            ),
                        ),
                        ("structures", "primer3"),
                    )
                    if engine
                )
                # The concentration, because it is a term in every one of those
                # models and the reason a number can sit a degree under NEB's
                # own web form, which defaults to 500 nM.
                + f", at {self.spec.primer_design.primer_conc_um:g} uM primer",
                f"  {len(self.primers)} primers (longest {longest} nt), "
                f"{len(self.pcrs)} PCRs, "
                f"{self.price:.0f} {self.spec.objective.currency}"
                # The price is the sheet's, so the count it sits beside has to
                # say how many of those primers are not on the sheet.
                + (
                    f" for {sum(1 for p in self.primers if not p.on_hand)}"
                    " of them, the rest already held"
                    if any(p.on_hand for p in self.primers)
                    else ""
                ),
                # A second purchase, on its own line and without a price: an
                # oligo price per base is not a fragment quote.
                *(
                    [
                        f"  {len(self.ordered)} synthetic fragments ("
                        + ", ".join(
                            f"{f.part_id} {f.length_bp} bp" for f in self.ordered
                        )
                        + "), quoted by the vendor"
                    ]
                    if self.ordered
                    else []
                ),
                "  assembly: "
                + ", ".join(
                    f"{n} {verdict}" for verdict, n in sorted(verdicts.items())
                ),
                "  diagnostics: "
                + (
                    ", ".join(f"{n} {sev}" for sev, n in sorted(severities.items()))
                    or "none"
                ),
            )
        )

    def to_dict(self) -> dict:
        design = None
        cost = None
        if self.spec is not None:
            design = {
                "name": self.spec.design.name,
                "topology": self.spec.design.topology,
                "description": self.spec.design.description,
                "n_positions": len(self.spec.positions),
                "n_variants": self.spec.n_variants,
                "homology_length": self.spec.primer_design.junction.homology_length,
            }
            cost = {
                "bases": sum(len(p.sequence) for p in self.primers),
                "price": self.price,
                "price_per_base": self.spec.objective.price_per_base,
                "currency": self.spec.objective.currency,
            }
        return {
            "design": design,
            "feasible": self.feasible,
            "cost": cost,
            "variants": [v.to_dict() for v in self.variants],
            "footprints": [f.to_dict() for f in self.footprints],
            "junctions": [j.to_dict() for j in self.junctions],
            "primers": [p.to_dict() for p in self.primers],
            "pcrs": [p.to_dict() for p in self.pcrs],
            "ordered_fragments": [f.to_dict() for f in self.ordered],
            "diagnostics": [d.to_dict() for d in self.diagnostics],
        }


def plan(
    spec: Union[Mapping, DesignSpec],
    *,
    sources: Optional[SourceResolver] = None,
    offline: bool = False,
    include_designs: bool = False,
) -> DesignResult:
    """Design the whole library and verify it.

    ``sources`` is the filesystem boundary; without one, only ``inline`` part
    sources resolve.  ``offline=True`` makes zero network requests and every
    temperature comes from the local pydna models.  ``include_designs=True``
    keeps the assembled records on the result for :mod:`.export`; it changes
    nothing in :meth:`DesignResult.to_dict`.
    """
    try:
        validated = spec if isinstance(spec, DesignSpec) else load_spec(spec)
    except ValidationError as exc:
        return _stopped(None, "invalid_spec", f"the design spec is not valid: {exc}")

    resolver = SourceResolver() if sources is None else sources
    try:
        records = resolver.resolve_spec(validated)
    except SourceError as exc:
        return _stopped(validated, "unresolved_source", str(exc), part_id=exc.part_id)

    records, flag_notes = apply_slot_flags(records, validated)

    layout = plan_layout(validated, records)

    # One Conditions for the whole run, so NEB's conc, pydna's dnac and
    # primer3's dna_conc are the same number said three ways.
    conditions = replace(
        CONDITIONS, primer_nm=validated.primer_design.primer_conc_um * 1000.0
    )
    engine = FootprintTm(
        offline=offline,
        prodcode=validated.primer_design.polymerase,
        conditions=conditions,
    )
    try:
        footprints, diagnostics = design_footprints(records, validated, engine, layout)
        junctions = junctions_for_spec(
            validated, records, footprints, layout, conditions
        )
    except FootprintError as exc:
        return _stopped(
            validated,
            "no_footprint",
            str(exc),
            established=tuple(flag_notes) + layout.diagnostics,
            part_id=exc.part_id,
        )
    except JunctionError as exc:
        return _stopped(
            validated,
            "impossible_junction",
            str(exc),
            established=tuple(flag_notes) + layout.diagnostics,
            junction_id=exc.junction_id,
        )

    library = variants(validated, layout)
    oligos = {
        variant.id: variant_oligos(validated, variant, footprints, junctions)
        for variant in library
    }
    pairs = [pair for variant_pairs in oligos.values() for pair in variant_pairs]
    checks = check_pcrs(pairs, validated.constraints, conditions)
    temperatures, batch_failures = neb_pair_temperatures(
        [pair.oligos for pair in pairs],
        offline=offline,
        conditions=conditions,
        prodcode=validated.primer_design.polymerase,
    )

    primers, oligo_of = _primer_records(
        pairs, junctions, temperatures, validated, conditions
    )
    by_id = {primer.id: primer for primer in primers}
    pcrs = _pcr_records(pairs, checks, temperatures, records, oligo_of, by_id)
    plans, verification_diagnostics = _variant_plans(
        library,
        oligos,
        records,
        validated,
        oligo_of,
        by_id,
        include_designs=include_designs,
    )

    breaches = (
        [
            Diagnostic.from_violation(
                violation,
                junction_id=junction.id,
                severity=_severity(violation),
                exhausted=(
                    f"no split avoids it ({len(junction.profile)} tried)"
                    if (violation.constraint, violation.subject) in junction.unavoidable
                    else None
                ),
            )
            for junction in junctions.values()
            for violation in junction.chosen.violations
        ]
        + [
            Diagnostic.from_violation(
                violation, part_id=check.part_id, severity=_severity(violation)
            )
            for check in checks
            for violation in check.violations
        ]
        + [
            # Only the primers no junction produced: a tailed primer's breach is
            # already a diagnostic against its junction above, and reporting it
            # twice would double every count.  An untailed terminal primer is
            # the footprint itself -- no split, no tail, one possible molecule --
            # so a structure bound it breaches was never avoidable and the
            # search had exactly one option.
            Diagnostic.from_violation(
                violation,
                # Only when it is one real part: the composite ``part_id`` of a
                # shared molecule matches no Part.id anywhere.
                part_id=primer.part_ids[0] if len(primer.part_ids) == 1 else None,
                primer_id=primer.id,
                severity=_severity(violation),
                exhausted=(
                    "the footprint is fixed and this primer has no tail"
                    if violation.constraint in STRUCTURE_BOUNDS
                    else None
                ),
            )
            for primer in primers
            if not primer.tailed
            for violation in primer.violations
        ]
    )
    # A hairpin whose stem closes over the 3' end is one a polymerase cannot
    # extend through, and no bound catches it: `hairpin_dg_min` asks how deep
    # the structure is and `hairpin_tm_vs_anneal` how hot, neither of them
    # which base it holds.  So it is reported rather than enforced.
    #
    # Gated on the folded share at the Ta this oligo will actually see, which
    # is the coolest of its uses and so the most folded it ever gets.  Ungated
    # it fires on a stem with a Tm thirty degrees under Ta -- real geometry
    # over a population that is not there -- and a warning that is usually
    # nothing teaches people to ignore the one that is something.  The column
    # `hairpin_3prime_paired` still marks every one of them, gate or no gate,
    # for whoever is reading the table rather than the warnings.
    occluded = [
        Diagnostic(
            severity="warning",
            code="hairpin_blocks_3prime",
            message=(
                f"{primer.label}: a hairpin stem closes over the 3' end and "
                f"{primer.structures.folded_at(primer.anneal_ta):.0%} of the "
                f"molecules hold it at Ta {primer.anneal_ta:.0f} C (measured "
                "by primer3); a polymerase cannot extend through it"
            ),
            # Only when it is one real part, as the breaches above: a shared
            # molecule's composite id matches no Part.id anywhere.
            part_id=primer.part_ids[0] if len(primer.part_ids) == 1 else None,
            primer_id=primer.id,
        )
        for primer in primers
        if primer.structures.hairpin_3prime_paired
        and primer.anneal_ta is not None
        and primer.structures.folded_at(primer.anneal_ta)
        > FOLDED_SHARE_WORTH_SAYING
    ]
    unreachable = [
        Diagnostic(severity="warning", code="neb_unreachable", message=message)
        for message in engine.failures + batch_failures
    ]

    return DesignResult(
        spec=validated,
        ordered=_ordered_fragments(validated, layout, records, library),
        diagnostics=(
            tuple(flag_notes)
            + layout.diagnostics
            + tuple(diagnostics)
            + tuple(breaches)
            + tuple(occluded)
            + verification_diagnostics
            + tuple(unreachable)
        ),
        footprints=tuple(footprints.values()),
        junctions=tuple(junctions.values()),
        primers=primers,
        pcrs=pcrs,
        variants=plans,
    )


def _ordered_fragments(
    spec: DesignSpec,
    layout: Layout,
    records: Mapping[str, Dseqrecord],
    library: Sequence[Variant],
) -> Tuple[SyntheticFragment, ...]:
    """The second shopping list: what to have synthesised, one record each.

    Built from the layout rather than from the variants, so a fragment is
    reported once however many constructs contain it -- the same reasoning the
    primer table is deduplicated by molecule under.  ``because`` carries which
    request produced it: ``"asked"`` for a slot the spec marked ``ordered``,
    and otherwise the diagnostic code that pulled the slot in -- which today
    means ``in_tail_folded_into_ordered``, an ``in_tail`` slot sitting against
    an ordered one, since two synthetic fragments side by side share no
    sequence and have to be bought as a single piece.  A fold that will not fit
    is never one of these: it is reported as an error and left folded.
    """
    asked = {position.id for position in spec.positions if position.ordered}
    reasons = {
        note.part_id: note.code
        for note in layout.diagnostics
        if note.part_id is not None
    }
    names: Dict[str, str] = {}
    for position in spec.positions:
        for part in position.parts:
            names[part.id] = position.name or position.id
    counts = Counter(
        part_id for variant in library for part_id in (p.id for p in variant.ordered)
    )
    return tuple(
        SyntheticFragment(
            part_id=parts[0].id,
            position=names.get(parts[0].id, slot_id),
            sequence=str(records[parts[0].id].seq),
            because="asked" if slot_id in asked else reasons.get(parts[0].id, "asked"),
            in_constructs=counts.get(parts[0].id, 0),
        )
        for slot_id, parts in layout.ordered
    )


def _stopped(
    spec: Optional[DesignSpec],
    code: str,
    message: str,
    *,
    established: Tuple[Diagnostic, ...] = (),
    **location: str,
) -> DesignResult:
    """A result that says why the pipeline stopped.

    An unparseable spec or an unreadable part is bad *input*, not an infeasible
    design, so nothing downstream ran and the reason is all there is.

    The two later stops -- no footprint, an impossible junction -- happen after
    the slot flags and the layout have been decided, and those decisions pass
    in as ``established``.  Dropping them reported a part that could not be
    amplified without the line saying why that part was being amplified at all,
    which is the half of the explanation naming the number to change.  They
    come first, before the stop that ended the run.
    """
    return DesignResult(
        spec=spec,
        diagnostics=established
        + (Diagnostic(severity="critical", code=code, message=message, **location),),
    )


def _primer_records(
    pairs: Iterable[OligoPair],
    junctions: Mapping[Tuple[str, str], JunctionDesign],
    temperatures: Mapping[PcrOligos, PcrTemperatures],
    spec: DesignSpec,
    conditions: Conditions = CONDITIONS,
) -> Tuple[Tuple[PrimerRecord, ...], Dict[str, str]]:
    """One record per distinct oligo to order, plus the name-to-oligo map.

    Two junctions can need the same molecule -- parts that share an end give
    identical tails on identical footprints -- so records are keyed by sequence
    and every name that asked for one is collected in its ``uses``.  The second
    return value maps each of those names onto the id of the oligo that serves
    it, which is what the PCR table references.

    Every record carries the bounds its own molecule breaches, tailed or not: a
    row that showed a homodimer past the floor while reporting itself unflagged
    is the contradiction between these tables that this field exists to remove.
    What differs is where it is *reported* -- a tailed primer's breach becomes a
    diagnostic against its junction, where the split that caused it lives, and
    :attr:`PrimerRecord.tailed` is how :func:`plan` tells the two apart without
    recomputing which sequences came out of a sweep.
    """
    # Sequence -> the bounds that no sweep needing this molecule could avoid.
    # Several junctions can land on one molecule, and their sweeps are separate,
    # so the sets are intersected: if any one of them had a candidate that
    # avoided a bound, there is a choice to make and the breach stays an error.
    # A dict comprehension here would instead keep whichever junction happened
    # to be enumerated last.
    tailed: Dict[str, frozenset] = {}
    for junction in junctions.values():
        for subject, sequence in (
            ("forward_primer", junction.chosen.forward_primer),
            ("reverse_primer", junction.chosen.reverse_primer),
        ):
            # Only the pairs recorded against the role this sequence played.  A
            # junction's set covers both its primers, and scoring one molecule
            # against the other's evidence is the mistake this filter removes.
            avoided = frozenset(
                name for name, who in junction.unavoidable if who == subject
            )
            previous = tailed.get(sequence)
            tailed[sequence] = avoided if previous is None else previous & avoided
    records: Dict[str, PrimerRecord] = {}
    uses: Dict[str, List[str]] = {}
    parts: Dict[str, List[str]] = {}
    directions: Dict[str, List[str]] = {}
    coolest_ta: Dict[str, float] = {}
    for pair in pairs:
        temps = temperatures[pair.oligos]
        for direction, primer, footprint, footprint_tm, oligo_tm in (
            (
                "forward",
                pair.forward,
                pair.oligos.forward_footprint,
                temps.footprint_tm_forward,
                temps.oligo_tm_forward,
            ),
            (
                "reverse",
                pair.reverse,
                pair.oligos.reverse_footprint,
                temps.footprint_tm_reverse,
                temps.oligo_tm_reverse,
            ),
        ):
            sequence = str(primer.seq)
            this_ta = temps.ta_from_footprints.celsius
            coolest_ta[sequence] = min(coolest_ta.get(sequence, this_ta), this_ta)
            if sequence in records:
                if primer.id not in uses[sequence]:
                    uses[sequence].append(primer.id)
                if pair.part_id not in parts[sequence]:
                    parts[sequence].append(pair.part_id)
                if direction not in directions[sequence]:
                    directions[sequence].append(direction)
                continue
            uses[sequence] = [primer.id]
            parts[sequence] = [pair.part_id]
            directions[sequence] = [direction]
            structures = oligo_structures(sequence, conditions)
            records[sequence] = PrimerRecord(
                id=primer.id,
                part_id=pair.part_id,
                direction=direction,
                sequence=sequence,
                footprint=footprint,
                footprint_tm=footprint_tm,
                oligo_tm=oligo_tm,
                structures=structures,
                violations=oligo_violations(
                    f"{direction}_primer",
                    sequence,
                    structures,
                    spec.constraints,
                    footprint,
                    conditions,
                ),
                price=len(sequence) * spec.objective.price_per_base,
                tailed=sequence in tailed,
            )
    # Keyed by PART id, which is what a primer carries: a slot's flag holds
    # for every alternative at it, as every other slot flag does.  A slot whose
    # FRAGMENT is already made is on hand here too: a reaction nobody runs is
    # not a reason to buy its oligos.
    on_hand_parts = {
        part.id
        for position in spec.positions
        if position.on_hand or position.fragment_on_hand
        for part in position.parts
    }

    def held(sequence: str) -> bool:
        """Every part of a shared molecule has to be on hand before it is."""
        return bool(on_hand_parts) and set(parts[sequence]).issubset(on_hand_parts)

    # Numbered in the order the walk first met each molecule, which follows the
    # construct, so p001 is the first fragment's forward primer.  dict keeps
    # insertion order, and the walk is deterministic, so the same spec numbers
    # the same way every run -- which is the only reason a number is safe to
    # write down at all.
    #
    # EXCEPT THAT HELD MOLECULES SORT TO THE END, which is what keeps the order
    # sheet consecutive: it drops them, so numbering them last is the
    # difference between a sheet running p001 to p004 and one reading p003,
    # p004, p005, p006.  `sorted` on a bool is stable, so the walk's order
    # survives inside each group.  Nothing is left pointing at a number that
    # is not there, because every table takes its labels from here.
    ordering = sorted(records.items(), key=lambda item: held(item[0]))
    oligos = tuple(
        replace(
            record,
            number=position,
            on_hand=held(sequence),
            id=_shared_id(uses[sequence]),
            uses=tuple(uses[sequence]),
            # A shared molecule belongs to every part it amplifies, so the
            # column agrees with the row's own id and ``used_as`` and can be
            # joined against the PCR table.
            anneal_ta=coolest_ta[sequence],
            part_id="+".join(sorted(parts[sequence])),
            part_ids=tuple(sorted(parts[sequence])),
            # One molecule can be a part's forward primer and another part's
            # reverse primer -- one part's end being the reverse complement of
            # another's start is all it takes.  Keeping the first encounter's
            # direction had the order sheet call it forward while the PCR table
            # listed it under ``reverse_primer_id``.
            direction="+".join(sorted(directions[sequence])),
            # A tailed molecule inherits its sweep's verdict; an untailed one
            # had no sweep and no tail, so nothing it breaches was avoidable.
            unavoidable=(
                tuple(sorted(tailed[sequence]))
                if sequence in tailed
                else tuple(sorted({v.constraint for v in record.violations}))
            ),
        )
        for position, (sequence, record) in enumerate(ordering, start=1)
    )
    return oligos, {name: record.id for record in oligos for name in record.uses}


def _pcr_records(
    pairs: Iterable[OligoPair],
    checks: Iterable[PcrCheck],
    temperatures: Mapping[PcrOligos, PcrTemperatures],
    records: Mapping[str, Dseqrecord],
    oligo_of: Mapping[str, str],
    primers: Mapping[str, PrimerRecord],
) -> Tuple[PcrRecord, ...]:
    """One record per distinct reaction: one template, two oligos.

    Primers are referenced by the oligo that serves them, so two junctions that
    need the same two molecules on the same template are the same reaction and
    appear once.  The template is part of the key, because the same pair of
    oligos on a different template is a different reaction.

    The amplicon length is the part plus the two 5' tails: the footprints sit at
    the part's own ends, so everything a primer adds beyond its footprint is
    added to the product.
    """
    by_key = {(c.forward_id, c.reverse_id): c for c in checks}
    out: Dict[Tuple[str, str, str], PcrRecord] = {}
    for pair in pairs:
        forward_id = oligo_of[pair.forward.id]
        reverse_id = oligo_of[pair.reverse.id]
        key = (pair.part_id, forward_id, reverse_id)
        if key in out:
            continue
        oligos = pair.oligos
        check = by_key[(pair.forward.id, pair.reverse.id)]
        breaches = tuple(
            violation
            for primer_id in (forward_id, reverse_id)
            for violation in primers[primer_id].violations
        )
        out[key] = PcrRecord(
            part_id=pair.part_id,
            forward_id=forward_id,
            reverse_id=reverse_id,
            forward_label=primers[forward_id].label,
            reverse_label=primers[reverse_id].label,
            amplicon_bp=(
                len(records[pair.part_id])
                + len(oligos.forward_oligo)
                - len(oligos.forward_footprint)
                + len(oligos.reverse_oligo)
                - len(oligos.reverse_footprint)
            ),
            temperatures=temperatures[oligos],
            structures=check.structures,
            violations=check.violations,
            primer_violations=breaches,
            primer_severity=_worst(
                _flag_severity(primers[primer_id].violations)
                for primer_id in (forward_id, reverse_id)
            ),
            homodimer_dg_worst=min(
                primers[forward_id].structures.homodimer_dg,
                primers[reverse_id].structures.homodimer_dg,
            ),
            hairpin_folded_at_ta=max(
                primers[primer_id].structures.folded_at(
                    temperatures[oligos].ta_from_footprints.celsius
                )
                for primer_id in (forward_id, reverse_id)
            ),
            hairpin_3prime_paired=any(
                primers[primer_id].structures.hairpin_3prime_paired
                for primer_id in (forward_id, reverse_id)
            ),
            footprint_len_forward=len(oligos.forward_footprint),
            footprint_len_reverse=len(oligos.reverse_footprint),
            primer_len_forward=len(oligos.forward_oligo),
            primer_len_reverse=len(oligos.reverse_oligo),
        )
    return tuple(out.values())


def _annotate_primer_binds(
    construct: Optional[Dseqrecord],
    oligo_of: Mapping[str, str],
    primers: Mapping[str, "PrimerRecord"],
) -> Optional[Dseqrecord]:
    """Name each ``primer_bind`` as the order sheet does, and span the whole primer.

    Two corrections to what ``pydna.amplify.pcr`` leaves behind.

    THE NAME.  ``pcr`` labels a feature with the ``Primer.id`` of the junction
    it came from, which for a shared molecule is only one of the names that
    molecule serves.  Someone reading the map has to be able to find the label
    on the order sheet, so the label is the oligo's **number** and the name
    goes in a note beside it.

    The number rather than the name because GenBank wraps a qualifier at 58
    characters and Biopython rejoins the halves with a space, so a name like
    ``gene_gene-1+gene_gene-2+gene_gene-3+gene_gene-4__TER_ANID_TEF1_fw`` came
    back as ``...__TE R_ANID_TEF1_fw`` -- a map naming a primer that is on no
    order sheet, which is the exact failure the labelling was meant to prevent.
    ``007`` cannot wrap.  The note holds the name while the name is worth
    carrying, spaced at the ``+`` that
    joins the junctions an oligo serves, so the wrap falls on a space the name
    already has and the halves rejoin unharmed.  A part id longer than the
    wrap width would still break mid-token; the number is what a map promises
    to round-trip, and the note is a convenience beside it.

    THE SPAN.  ``pcr`` annotates where a primer *anneals on its template*, so
    the feature covers the footprint and stops.  In the assembled construct the
    tail is there too -- it is the neighbouring part's sequence -- so the
    feature under-reported a 43 nt primer as 30 bp.  A forward primer's tail
    runs upstream of its part and a reverse primer's downstream, which is the
    direction each is extended in.  In a circular design the first part's
    forward tail comes from the last part, so that one crosses the origin and
    becomes a two-part location rather than being clamped.

    Only features this design's own PCRs created are touched.  A part sourced
    from a GenBank file brings its own annotations through the assembly, and one
    could carry a label that happens to equal a constructed primer name;
    rewriting that would claim an oligo binds a site it does not.  ``pcr`` marks
    its own with a ``PCR_conditions`` qualifier, which is the discriminator.
    """
    if construct is None:
        return None
    length = len(construct)
    for feature in construct.features:
        if feature.type != "primer_bind" or "PCR_conditions" not in feature.qualifiers:
            continue
        labels = feature.qualifiers.get("label")
        if not labels:
            continue
        named = [oligo_of.get(label, label) for label in labels]
        primer = primers.get(named[0])
        if primer is None:
            # Not one of ours after all; leave the label pydna gave it.
            continue
        feature.qualifiers["label"] = [primer.label]
        feature.qualifiers["note"] = [f"primer {primer.label}: {_note(primer)}"]
        tail = len(primer.sequence) - len(primer.footprint)
        if tail <= 0:
            continue
        strand = feature.location.strand
        start, end = _logical_bounds(feature.location, length)
        if strand == -1:
            end += tail
        else:
            start -= tail
        feature.location = _span(start, end, strand, length, construct.circular)
    return construct


#: How long a name may be before it is summarised instead.  A shared oligo is
#: named after every junction it serves, which for the terminator primer of a
#: 67-gene library is 1,290 characters: two thirds of each of 67 GenBank files,
#: and one cell of a table that nothing else on the row can be read beside.
#: Past this, a name stops naming and starts listing, and a list belongs in the
#: column whose job is listing -- ``used_as`` -- or in the result JSON.
_NAME_MAX = 110

#: How much of the part name a summary carries.  ``part_id`` is itself a join
#: where one oligo amplifies several parts, so it is no more bounded than the
#: name it stands in for; trimming it beats trading one overrun for another.
_PART_MAX = 40


def _summarised(primer) -> str:
    """What to call an oligo whose own name has become a roll-call."""
    part = primer.part_id
    if len(part) > _PART_MAX:
        part = part[:_PART_MAX] + "..."
    return f"{part} {primer.direction}, shared by {len(primer.uses)} junctions"


def display_primer_id(primer) -> str:
    """The oligo's name for a table, summarised when the name is a roll-call.

    The name itself is never lost: ``used_as`` lists the junctions one per
    entry, and the result JSON keeps the id in full.  What is dropped is a
    1,290-character cell in the middle of a row.
    """
    if len(primer.id) <= _NAME_MAX:
        return primer.id
    return _summarised(primer)


def _display_uses(primer) -> str:
    """``used_as`` for a table: the junctions, or how many there are."""
    joined = ",".join(primer.uses)
    if len(joined) <= _NAME_MAX:
        return joined
    return f"{len(primer.uses)} junctions, listed in the result JSON"


def _note(primer) -> str:
    """What to say about an oligo on a map, beside its number."""
    shared = len(primer.uses) > 1
    if len(primer.id) <= _NAME_MAX:
        # Spaced at the + joining the junctions, so the GenBank line wraps on
        # a space the name already has instead of mid-token.
        name = primer.id.replace("+", " + ")
        return f"{name} (used {len(primer.uses)}x)" if shared else name
    # Not "see primers.csv": that table summarises the name too, now.  What a
    # reader of a map wants is the tube, and the order sheet row gives it --
    # the number, the sequence, and that it is shared 67 ways.
    return _summarised(primer) + "; see the order sheet"


def _logical_bounds(location, length: int) -> Tuple[int, int]:
    """``(start, end)`` reading along the molecule, which may pass the origin.

    ``location.start`` and ``.end`` are the minimum and maximum coordinates, so
    on a feature pydna has already wrapped -- ``[(0, 9), (3264, 3275)]`` -- they
    report 0 and 3275 and describe the whole plasmid rather than the 20 bases
    the primer anneals to.  Read in order it runs 3264 to 3275 and on to 9, so
    the end comes back as ``length + 9`` and the caller extends from there.
    """
    parts = list(location.parts)
    if len(parts) == 1:
        return int(parts[0].start), int(parts[0].end)
    before = next((part for part in parts if int(part.end) == length), None)
    after = next((part for part in parts if int(part.start) == 0), None)
    if before is None or after is None:
        # A join that is not an origin crossing: an intron-like feature from a
        # part's own annotation.  Not ours to reinterpret.
        return int(location.start), int(location.end)
    return int(before.start), length + int(after.end)


def _span(start: int, end: int, strand: int, length: int, circular: bool):
    """A location for ``start..end``, wrapped at the origin when it has to be.

    Only a circular construct can need the wrap: in a linear one the primers
    that would run off either end are the terminal ones, and those have no tail
    to extend by.
    """
    if 0 <= start and end <= length:
        return SimpleLocation(start, end, strand=strand)
    if not circular:
        # Nothing should reach here; clamping silently would hide a real
        # geometry error, so it is reported as one.
        raise ValueError(
            f"a primer_bind at {start}..{end} runs outside a linear "
            f"{length} bp construct"
        )
    return CompoundLocation(
        [
            SimpleLocation(start % length, length, strand=strand),
            SimpleLocation(0, end % length, strand=strand),
        ]
    )


def _variant_plans(
    library: Sequence[Variant],
    oligos: Mapping[str, Sequence[OligoPair]],
    records: Mapping[str, Dseqrecord],
    spec: DesignSpec,
    oligo_of: Mapping[str, str],
    by_id: Mapping[str, PrimerRecord],
    *,
    include_designs: bool,
) -> Tuple[Tuple[VariantPlan, ...], Tuple[Diagnostic, ...]]:
    """Verify every variant; keep the assembled record only if asked to.

    Verification is unconditional, so a result never reports a design it did not
    simulate; ``include_designs`` only decides whether the records survive the
    loop.
    """
    position_ids = tuple(position.id for position in spec.positions)
    slot_ids = tuple(slot_id for slot_id, _ in spec.ordered_slots())
    plans: List[VariantPlan] = []
    diagnostics: List[Diagnostic] = []
    for variant in library:
        by_slot = dict(zip(slot_ids, variant.parts))
        try:
            verification, construct = verify_variant(
                variant, oligos[variant.id], records, spec
            )
        except Exception as exc:  # noqa: BLE001 -- pydna raises freely here
            # Every other failure in plan() becomes a diagnostic, and an
            # assembly that pydna cannot carry out is a fact about the design,
            # not a bug in the caller.  pydna signals incompatible ends with a
            # bare TypeError out of ``Dseq.__add__``, so the type is no guide
            # and the class has to be broad to keep the contract that plan()
            # returns a result.
            verification, construct = (
                Verification(
                    verdict="assembly_failed",
                    message=f"pydna could not assemble this variant: {exc}",
                    n_products=0,
                    expected_bp=0,
                    observed_bp=None,
                ),
                None,
            )
        if not verification.ok:
            diagnostics.append(
                Diagnostic(
                    severity="error",
                    code=f"assembly_{verification.verdict}",
                    message=verification.message,
                    variant_id=variant.id,
                )
            )
        plans.append(
            VariantPlan(
                number=len(plans) + 1,
                id=variant.id,
                choices=tuple(
                    (position_id, by_slot[position_id].id)
                    for position_id in position_ids
                ),
                # What is amplified, which is not every part of the construct: an
                # in_tail slot reaches the product through the primer tails.
                fragment_ids=tuple(
                    part.id for part in (variant.fragments or variant.parts)
                ),
                # Not in fragment_ids: an ordered part is assembled but never
                # amplified, so counting it as a fragment would put a PCR in
                # every table that reads that field.
                ordered_ids=tuple(part.id for part in variant.ordered),
                length_bp=verification.expected_bp,
                verification=verification,
                construct=(
                    _annotate_primer_binds(construct, oligo_of, by_id)
                    if include_designs
                    else None
                ),
            )
        )
    return tuple(plans), tuple(diagnostics)


# --------------------------------------------------------------------------- #
# The three tables
# --------------------------------------------------------------------------- #


#: Display columns given as a percentage rather than the fraction stored.
#: The fraction is what the floors are compared against; a reader asked
#: "is it a percentage?", and the answer belongs in the heading.
_PERCENT = frozenset({"hairpin_folded_at_ta"})

#: Decimals a display column is rounded to, where the key convention does not
#: already say.  Rounding is for the TABLES only: the records keep every digit,
#: so a threshold is never compared against a rounded number.
#: ``gc_fraction`` is three because it is a count and not a prediction -- the
#: digits are real -- but a 60-mer's GC steps by 1/60, so three decimals tell
#: any two apart and sixteen only add noise beside bounds written as 0.2 and
#: 0.8.
_DECIMALS = {"price": 2, "gc_fraction": 3}

#: Columns shown as whole degrees, with a tie going to the LOWER degree.
#:
#: An annealing temperature is dialled into a machine, and NEB's web form --
#: which is what anyone checks against -- shows whole degrees.  That form is
#: not the API this gets its numbers from: it computes in the browser and
#: rounds with JavaScript's ``Math.round``, so its own value and the API's
#: differ by a hair, and a .5 from the API landed a degree above what the form
#: showed.  Ties go down because that matched the form on every pair tested,
#: and because it is the safe direction: an anneal set a degree low still
#: amplifies, one set a degree high may give nothing.
_WHOLE_TIES_DOWN = frozenset({"ta_from_footprints"})


def _is_temperature(key: str) -> bool:
    """A column of degrees, by the same convention that gives it its unit."""
    return ("_tm" in key or key.startswith("ta_")) and not key.endswith(
        ("_engine", "_flagged")
    )


def _decimals(key: str) -> Optional[int]:
    """How many decimals a column is worth, by the same key convention that
    decides whether it needs a unit.

    A prediction printed to sixteen figures claims a precision primer3 has
    not got: its deltaG is good to a few tenths of a kcal/mol and its Tm to
    about a degree, so ``-2.367446221426836`` reads as certainty where
    ``-2.37`` reads as an estimate.
    """
    if key in _DECIMALS:
        return _DECIMALS[key]
    if key in _PERCENT:
        return 1
    if "_dg" in key:
        return 2
    if "_tm" in key or key.startswith("ta_"):
        return 1
    return None


def whole_ties_down(celsius: float) -> int:
    """A temperature as the whole degree a machine is set to, ties going down.

    Extracted from :func:`_project` so the PCR table and
    :func:`pcr_worklist_dataframe` cannot round the same reaction two ways --
    a worklist headed 58 C beside a table printing 57 C for that reaction is
    two files disagreeing about what to dial in.  The direction is the one
    :data:`_WHOLE_TIES_DOWN` documents: an anneal set a degree low still
    amplifies, one set a degree high may give nothing.
    """
    return ceil(celsius - 0.5)


def _project(rows: List[dict], columns: Sequence[str], full: bool) -> pd.DataFrame:
    frame = pd.DataFrame(rows)
    if frame.empty:
        return frame
    if not full:
        frame = frame[list(columns)]
    for key in frame.columns:
        if not pd.api.types.is_numeric_dtype(frame[key]):
            continue
        if key in _WHOLE_TIES_DOWN:
            # A nullable integer, so the column prints 63 rather than 63.0 and
            # a reaction with no temperature at all is still representable.
            frame[key] = (
                frame[key]
                .map(lambda value: value if pd.isna(value) else whole_ties_down(value))
                .astype("Int64")
            )
            continue
        if key in _PERCENT:
            frame[key] = frame[key] * 100
        decimals = _decimals(key)
        if decimals is not None:
            frame[key] = frame[key].round(decimals)
        if _is_temperature(key):
            # NEB answers in whole degrees, so its columns are integral and
            # print 61 rather than 61.0, matching its own web form.  pydna
            # answers in tenths, so an offline run keeps them: the column
            # follows the engine instead of being told what to be.
            values = frame[key].dropna()
            if not values.empty and (values == values.round(0)).all():
                frame[key] = frame[key].astype("Int64")
    return frame.rename(columns=COLUMN_LABELS)


#: Columns the overview always has, which a position heading must not take.
_OVERVIEW_RESERVED = ("construct", "variant_id", "length_bp", "assembly")


def _overview_headings(spec: DesignSpec) -> Dict[str, str]:
    """A distinct column heading per position.

    ``Position.name`` is free text: nothing makes it unique or keeps it clear of
    the fixed columns.  Two positions sharing a name would collapse into one
    column and lose a position's choices, and a position named ``assembly``
    would be overwritten by the fixed key that follows it in the row literal.
    A name is used only when it is safe; otherwise the position's id is, which
    validation has already made unique.
    """
    names = Counter(
        position.name for position in spec.positions if position.name is not None
    )
    return {
        position.id: (
            position.name
            if position.name
            and names[position.name] == 1
            and position.name not in _OVERVIEW_RESERVED
            and position.name not in {p.id for p in spec.positions}
            else position.id
        )
        for position in spec.positions
    }


def variant_overview_dataframe(result: DesignResult) -> pd.DataFrame:
    """One row per variant, one column per position, headed by its name.

    The column headings come from the spec, so a renamed position renames the
    column and nothing has to be kept in step by hand.

    WITHOUT A SPEC IT IS THE FOUR FIXED COLUMNS, because those four are
    properties of the variant and not of the plan behind it: a construct built
    outside :func:`plan` still has a label, an id, a length and a verdict, and
    only the choices have nowhere to go -- there are no positions to head them
    with.  Returning nothing at all left ``constructs.csv`` empty beside the
    annotated map of the construct it was supposed to describe.
    """
    headings = {} if result.spec is None else _overview_headings(result.spec)
    return pd.DataFrame(
        [
            {
                "construct": variant.label,
                "variant_id": variant.id,
                **{
                    headings[position_id]: part_id
                    for position_id, part_id in variant.choices
                },
                "length_bp": variant.length_bp,
                "assembly": variant.verification.verdict,
            }
            for variant in result.variants
        ]
    )


def synthetic_fragment_dataframe(result: DesignResult) -> pd.DataFrame:
    """The fragments to have synthesised, one row per distinct molecule.

    The second order sheet, and it is not the primer table with a column added:
    there is no Tm, no structure, no footprint and no price, because none of
    those is what a fragment is quoted or judged on.  ``because`` says whether
    the spec asked for it or an ``in_tail`` request could not be honoured.

    Empty with the same columns when nothing is ordered, so a caller writing it
    out always gets a readable header rather than a blank file.
    """
    columns = [
        "part_id",
        "position",
        "length_bp",
        "in_constructs",
        "because",
        "sequence(5'-3')",
    ]
    rows = [
        {
            "part_id": fragment.part_id,
            "position": fragment.position,
            "length_bp": fragment.length_bp,
            "in_constructs": fragment.in_constructs,
            "because": fragment.because,
            "sequence(5'-3')": fragment.sequence,
        }
        for fragment in result.ordered
    ]
    return pd.DataFrame(rows, columns=columns)


def synthetic_fragments_fasta(result: DesignResult) -> str:
    """The same fragments as FASTA, for a vendor form that takes no CSV."""
    return "".join(
        f">{fragment.part_id} {fragment.length_bp} bp\n{fragment.sequence}\n"
        for fragment in result.ordered
    )


def primer_dataframe(result: DesignResult, *, full: bool = False) -> pd.DataFrame:
    """The order sheet: one row per distinct **molecule**.

    An oligo several junctions share is one row, with ``n_uses`` above 1 and
    every name that asked for it in ``used_as``, so it is ordered and paid for
    once.  ``footprint_Tm (C)`` is the annealing region and ``oligo_Tm (C)`` the
    whole tailed molecule, both from ``tm_engine``; ΔG is kcal/mol and more
    positive is better.  ``GC_fraction (0-1)`` is the whole molecule too, since
    that is what its bounds are read on.  ``not_analysable_over_60nt`` marks an oligo longer than
    primer3 will align: it is ordered exactly as designed, but its ΔG and
    structure Tm describe only its 3'-most 60 bases, so they bound the structure
    rather than read the whole molecule.  ``flagged_by`` names the bounds it
    breaches
    and ``flag_severity`` says whether to act: ``error`` when some other split
    avoids it, ``warning`` when none does.  ``full=True`` adds the structure Tm,
    the footprint sequence, the engine of each Tm and the breached bounds in
    full.

    WHAT TO BUY, NOT WHAT TO RUN.  An oligo at an ``on_hand`` slot is already
    held and is left out of this table, out of the IDT forms and out of
    :attr:`DesignResult.price`, while staying in ``primer_uses_dataframe`` and
    the PCR tables, which are the ones a bench follows.  Held molecules are
    numbered after every molecule being bought, so this table runs ``p001`` to
    ``pN`` unbroken and a row's number is its line on the order -- see
    :attr:`PrimerRecord.number`.

    NEB ANSWERS IN WHOLE DEGREES, and its web form can show one more than its
    API for the same sequence at the same concentration -- the two round a
    value sitting on a boundary differently.  Of the chaperone library's 142
    footprints, 126 agree with the form exactly and 16 sit close enough to the
    next whole degree that a 6% change in concentration crosses it.  So a
    single row differing by 1 C from the web form is that boundary, not a
    different calculation: the same request made twice gives the same answer,
    and a difference above 1 C is worth reporting.
    """
    rows = []
    for primer in result.primers:
        if primer.on_hand:
            continue
        row = primer.to_dict()
        # Every row left is one being ordered, so the column would say False
        # all the way down.  It stays in the result JSON, where a caller can
        # still tell which molecules were held.
        row.pop("on_hand", None)
        # A name that has become a roll-call is summarised for the table only;
        # the row still carries the junctions in ``used_as``, and the result
        # JSON the name in full.
        row["primer_id"] = display_primer_id(primer)
        row["used_as"] = _display_uses(primer)
        rows.append(row)
    return _project(rows, PRIMER_COLUMNS, full)


#: The long form of ``used_as``: one row per oligo per junction it serves.
PRIMER_USE_COLUMNS = ("primer", "junction", "part_id", "direction", "n_uses")


def primer_uses_dataframe(result: DesignResult) -> pd.DataFrame:
    """Which junctions each oligo serves, one row each.

    ``used_as`` on the order sheet is this table squeezed into a cell, and for
    an oligo shared 67 ways it does not fit in one -- 1,290 characters that
    nothing else on the row can be read beside.  The long form is what a
    spreadsheet can sort and filter.

    A junction appears exactly once, because exactly one molecule serves it.
    An oligo appears ``n_uses`` times, so the row count is the number of primer
    slots in the library rather than the number of tubes to order.

    ``part_id`` and ``direction`` are the oligo's, not the junction's: where
    one molecule amplifies several parts the id is their join, and splitting
    that back out per row would mean parsing a junction name, which is how the
    name got mangled the last time anyone tried it.
    """
    made = made_already(result)
    return pd.DataFrame(
        [
            {
                "primer": primer.label,
                "junction": use,
                "part_id": primer.part_id,
                "direction": primer.direction,
                "n_uses": len(primer.uses),
            }
            for primer in result.primers
            if not _all_made_already(primer, made)
            for use in primer.uses
        ],
        columns=list(PRIMER_USE_COLUMNS),
    )


#: The worklist: one row per reaction, sorted into the temperature it runs at.
PCR_WORKLIST_COLUMNS = (
    "anneal_c",
    "n_at_this_temperature",
    "part_id",
    "forward_primer",
    "reverse_primer",
    "amplicon_bp",
)


def made_already(result: DesignResult) -> frozenset:
    """Parts whose fragment is already in the freezer, by part id.

    ``fragment_on_hand`` is a claim about a tube, so what follows from it is
    only ever subtraction: the reaction leaves the worklist and the PCR table,
    and the two oligos that would have run it leave the oligo-use list, having
    already left the order sheet with every other held oligo.  Nothing about
    the design moves, which is why this is read where the tables are built
    rather than carried on the records.
    """
    if result.spec is None:
        return frozenset()
    return frozenset(
        part.id
        for position in result.spec.positions
        if position.fragment_on_hand
        for part in position.parts
    )


def _all_made_already(primer: PrimerRecord, made: frozenset) -> bool:
    """True when no reaction this oligo serves is one anybody runs.

    The same rule the order sheet uses for a shared molecule, and for the same
    reason: one oligo can prime several parts, so it is spent as long as ONE of
    them is still amplified.
    """
    return bool(made) and set(primer.part_ids).issubset(made)


def pcr_worklist_dataframe(result: DesignResult) -> pd.DataFrame:
    """The reactions in the order someone would actually set them up.

    ``pcrs.csv`` is one row per reaction with everything measured about it.
    This is the same reactions sorted by the temperature they anneal at, so
    the reactions that can go in together are adjacent and
    ``n_at_this_temperature`` says how many that is.

    ROUNDED TO THE WHOLE DEGREE, by :func:`whole_ties_down`, which is the same
    rounding ``pcrs.csv`` prints -- so a reaction appears here under the
    temperature the table beside it shows.  Grouping on the raw number instead
    would be useless offline: pydna answers in tenths, so 57.64 and 57.72
    would be two groups of one reaction each, where NEB would have called both
    58.

    It does NOT say how many thermocycler runs this is.  That depends on the
    machine -- a gradient block covers a range of these in one go -- so this
    reports the temperatures and the counts and leaves the arithmetic to
    whoever knows what they are running it on.
    """
    made = made_already(result)
    rows = [
        {
            "anneal_c": whole_ties_down(
                pcr.temperatures.ta_from_footprints.celsius
            ),
            "part_id": pcr.part_id,
            "forward_primer": pcr.forward_label,
            "reverse_primer": pcr.reverse_label,
            "amplicon_bp": pcr.amplicon_bp,
        }
        for pcr in result.pcrs
        if pcr.part_id not in made
    ]
    frame = pd.DataFrame(
        rows,
        columns=[c for c in PCR_WORKLIST_COLUMNS if c != "n_at_this_temperature"],
    )
    if not frame.empty:
        counts = frame["anneal_c"].value_counts()
        frame["n_at_this_temperature"] = frame["anneal_c"].map(counts)
        frame = frame.sort_values(
            ["anneal_c", "part_id"], kind="stable"
        ).reset_index(drop=True)
    # ONE EXIT, because the empty plan and the full one are the same file.
    # Returning early on empty emitted `anneal_c` where every other plan
    # emitted `anneal (C)`, so `worklist_by_ta.csv` changed its header with the
    # plan and anything reading the first column by name read it correctly only
    # sometimes.  `reindex` rather than `frame[...]` so the empty frame GAINS
    # `n_at_this_temperature` instead of being asked for a column it lacks.
    return frame.reindex(columns=list(PCR_WORKLIST_COLUMNS)).rename(
        columns=COLUMN_LABELS
    )


def pcr_dataframe(result: DesignResult, *, full: bool = False) -> pd.DataFrame:
    """One row per distinct reaction: one template, two molecules.

    ``Ta_from_footprints (C)`` is the annealing temperature of the **footprint**
    pair, which is what anneals in cycle 1; the tailed oligos' own Tm are in
    their own columns and are never what Ta is taken from.

    The ΔG columns are the *pair* --
    ``heterodimer_fwd_rev_deltaG (kcal/mol)`` and the 3' dimer -- plus
    ``worst_primer_homodimer_deltaG (kcal/mol)``, which is the worse of the two
    primers' own homodimers.  That last one is why a reaction holding a flagged
    oligo cannot read as unflagged here while the order sheet flags it.

    The last four columns are the lengths each number was measured on: the
    footprint Ta came from, and the whole molecule that goes in the tube.  A Tm
    cannot be checked against the engine that produced it without knowing how
    many bases the engine was given, and the two differ by the tail.
    """
    by_id = {primer.id: primer for primer in result.primers}
    made = made_already(result)
    rows = []
    for pcr in result.pcrs:
        if pcr.part_id in made:
            continue
        row = pcr.to_dict()
        for key in ("forward_primer_id", "reverse_primer_id"):
            primer = by_id.get(row[key])
            if primer is not None:
                row[key] = display_primer_id(primer)
        rows.append(row)
    return _project(rows, PCR_COLUMNS, full)
