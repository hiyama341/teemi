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

"""FLOW's design document as the input, since it is what drives the app.

:class:`FlowDocument` mirrors FLOW's design schemas -- every field, every enum,
every rule they state -- so a document the frontend sends is checked here and
nothing downstream has to guess what it meant.

TWO SCHEMAS, ONE MODEL.  FLOW writes ``heterologous-expression.schema.json`` and
``gene-deletion.schema.json`` as separate files, and they share only the header,
the organism and the assembly settings: an expression design is a ``construct``
of positions, a deletion is a ``target`` of genes and has no construct at all.
One model rather than two because ``task`` is what tells them apart and the
endpoint has to read either from the same body -- so ``construct`` and
``target`` are both optional here, and ``_the_task_brings_its_own_half``
enforces which one the task requires.  That is the same arrangement
``_topology_matches_method`` already uses for the schema's ``allOf`` branches: a
rule the schema states structurally, restated as a validator.

COMPOSITION, NOT REPLACEMENT.  FLOW's schema says of itself:

    It carries no primer-design policy, no reaction conditions and no objective
    weights.  Those belong to the backend's own spec, which owns them and
    defaults every one.  FLOW sends what the user decided and nothing else, so
    an absent field means 'not decided' rather than 'decided to be the default'.

So this module does not replace :mod:`teemi.design.combinatorial.spec`; it
composes with it.  The document supplies the construct, the variants, the slot
flags and the assembly settings the user chose; ``policy`` supplies the bounds,
the weights and the price, which FLOW deliberately never sends.  Both end up in
one :class:`~teemi.design.combinatorial.spec.DesignSpec`, which stays the
internal model.

Mirrored in pydantic rather than validated against the JSON Schema on purpose:
pydantic is already a dependency, the errors name the field, and the result is
one validation boundary instead of two.  The schema remains the authority, and
``tests/test_combinatorial_flow.py`` cross-checks the mirror against it.

A ``library`` source is a ``part_id`` and the backend owns resolving it -- the
schema is explicit that the sequence comes from the id and never from the name
-- so :func:`from_flow` takes the mapping rather than going looking for one.
"""

from __future__ import annotations

from typing import (
    Annotated,
    Any,
    Dict,
    Literal,
    Mapping,
    NamedTuple,
    Optional,
    Sequence,
    Tuple,
    Union,
)

import pandas as pd
from pydantic import BaseModel, ConfigDict, Field, StringConstraints, model_validator

from teemi.design.combinatorial.spec import DesignSpec, load_spec

__all__ = [
    "Arm",
    "CASSETTE_BY_METHOD",
    "VECTOR_BY_METHOD",
    "CheckingPair",
    "CAS_TYPE_BY_NUCLEASE",
    "DeletionPlan",
    "CheckingPrimers",
    "Guide",
    "FlowDocument",
    "GuideFilter",
    "GuideWindow",
    "METHODS_BY_TASK",
    "RepairTemplate",
    "TRANSLATED_TYPES",
    "Target",
    "TargetGene",
    "UnhonouredSetting",
    "UnplannedTask",
    "USER_TEMPLATE",
    "UserCassette",
    "checking_primers_for",
    "deletion_primer_dataframe",
    "deletion_specs",
    "guide_dataframe",
    "guides_for",
    "nicked_vector_for",
    "plan_deletion",
    "repairs_for",
    "user_cassettes_for",
    "UndecidedPosition",
    "UnknownPart",
    "from_flow",
    "load_flow",
    "plan_flow",
]

#: The part types a start or stop codon means anything for, as FLOW's own
#: ``drop_start`` description lists them.  A ``drop_`` flag on anything else is
#: reported: it is not wrong to send, but nothing will come of it.
TRANSLATED_TYPES = frozenset(
    {
        "selection_marker",
        "fluorescent_protein",
        "signal_peptide",
        "cds",
        "linker_peptide",
        "nls_tag",
    }
)

#: ``Method.circular`` resolved, which the schema's ``allOf`` pins per method.
TOPOLOGY_BY_METHOD = {
    "he-invivo-plasmid": "circular",
    "he-genomic-integration": "linear",
    # Multi-copy integration.  The substrate is a circular gene-targeting
    # construct, so the topology is not a drawing here: a linear design leaves
    # the first fragment's forward primer and the last one's reverse primer
    # untailed, which on a two-block RoCi document would leave the plasmid backbone's
    # outer ends with no homology and nothing to close on.
    "he-roci": "circular",
}

#: The slot in a cassette that the design's own guide fills. FLOW writes it
#: this way in ``Method.cassette``: every other entry is a ``part_id`` and this
#: one is the thing being designed.
GUIDE_SLOT = "protospacer"

#: The sgRNA expression cassette each method builds, exactly as FLOW declares it
#: on ``Method.cassette`` -- the app renders that list, so a second copy here
#: that disagreed would be two answers to one question.
#:
#: ONE METHOD, because one method declares one. The ``gd-invivo`` entry is the
#: ESF-CRISPR cassette, and the paper's reason for a third cassette architecture
#: is that the older two carry repeated sequence: every element here is unique
#: in the assembly, which is the property homology fusion depends on.
CASSETTE_BY_METHOD = {
    "gd-invivo": (
        "PRO_AFUM_U3",
        "TRNA_ANID_GLY",
        GUIDE_SLOT,
        "SCAF_SPCAS9_FULL",
        "RIBO_HDV_NOD",
        "TER_ANID_TRPC",
    ),
}

#: The PCR fragments a method's plasmid is assembled from, in the order they sit
#: on the closed circle, with :data:`GUIDE_SLOT` where the design's own guide
#: goes. The entries are fragment ids, which FLOW resolves out of
#: ``data/external/fungal/fragments/`` rather than out of its parts CSVs.
#:
#: THE VECTOR, NOT THE CASSETTE, and the difference is what this route took a
#: while to get right. :data:`CASSETTE_BY_METHOD` says what the sgRNA cassette
#: contains and is what FLOW's method card renders; this says what goes in the
#: tube. A cassette spec is linear and is only the insert; this closes.
#:
#: FIVE FRAGMENTS, WHERE JARCZYNSKA 2022 PUBLISHES FOUR. Table S1 gives pAC1935
#: as ``cas9-Af_pyrG-AMA1::Af_U3p-tRNA-yA-sgRNA1-HDV-An_TtrpC``, so cas9 sits
#: between the cassette and the marker, while Figure S10A draws the assembled
#: vector with Af_pyrG first. The assembly reorders the two, and Table S3 has no
#: reverse primer between the scaffold and An_PTEF1 -- so the published
#: ``sgRNA-part2::Af_pyrG`` can only stop 7.5 kb downstream past cas9, and the
#: circle then closes with Ptef1-cas9-Ttef1 twice, pyrG caught between the copies
#: of a 5,506 bp direct repeat. Splitting that fragment at the An_TtrpC end costs
#: one primer and nothing else: see ESF_CRISPR_FRAGMENTS.md in FLOW.
VECTOR_BY_METHOD = {
    "gd-invivo": (
        "IVA_ESF_AMA1_PART1",
        "IVA_ESF_AMA1_PART2_SGRNA1",
        GUIDE_SLOT,
        "IVA_ESF_SGRNA2_TTRPC",
        "IVA_ESF_PYRG",
        "IVA_ESF_CAS9",
    ),
}

#: Why a method with no cassette has none, so the refusal can say which fact is
#: missing rather than only that one is. Delete an entry the day its blocker
#: clears -- each is a statement about FLOW's library, not about teemi.
#:
#: ``gd-user`` HAD A ROW HERE AND LOST IT, which is that instruction being
#: followed. It gave the hammerhead's length as the blocker and the length was
#: never the blocker: FLOW's RIBO_HH_NOD carries the whole 37 nt core, and
#: :data:`USER_ARM_HEAD` writes the cassette down from S1 Table. What that
#: method cannot state is the six bases computed from the guide, which is not a
#: fact FLOW's library is missing, so :func:`_vector_for` says what it is in its
#: own words instead.
CASSETTE_BLOCKED_BY_METHOD = {
    "gd-multiplex": (
        "the parts are all in the library -- REP_LBCAS12A, PRO_AFUM_U3, "
        "TER_AFUM_U3, TRNA_ANID_GLY -- but how many times the repeat and the "
        "spacer alternate, and where the tRNA sits among them, is not declared "
        "anywhere; guessing the order of an array is guessing the design"
    ),
}

#: What a ``gd-user`` guide's two PCR fragments are amplified from, in Nodvig
#: 2015's own words (Figure 2): "The two PCR fragments necessary for
#: construction of the sgRNA gene, are both obtained by using pFC334 as
#: template".
#:
#: THE TEMPLATE AND NEVER A RECIPIENT. pFC334 is the deposited USER *product*,
#: and closing it consumed its PacI site -- which is why
#: :func:`nicked_vector_for` refuses it as a vector by name. The two roles are
#: the same plasmid on purpose: the constant parts of the cassette are copied
#: off the one molecule that already carries them.
USER_TEMPLATE = "pFC334"

#: The two universal primers that face the vector, whole, from Nodvig 2015 S1
#: Table rows 35 and 36 (``pone.0133085.s007.docx``): CSN389 "PgpdA-pac-up-fwd"
#: and CSN390 "TtrpC-short-pac-dw-rv". Each is a 9 nt uracil tail on a 20 nt
#: footprint, and the tails are the two overhangs
#: :func:`~teemi.design.cloning.Nt_Bbc_CI` leaves with the terminal T written as
#: U -- so what the enzyme cuts and what anybody orders are one measurement read
#: from two sources. SHARED BY EVERY DESIGN IN A RUN, since neither touches the
#: guide.
USER_VECTOR_FWD = "GGGTTTAAU" + "GCGTAAGCTCCCTAATTGGC"
USER_VECTOR_RV = "GGTCTTAAU" + "GAGCCAAGAGCGGATTCCTC"

#: The two halves of the sgRNA 5' primer, which the guide's hammerhead arm goes
#: between: S1 Table rows 37, 39 and 41 (CSN414, CSN421, CSN444) are all
#: ``USER_ARM_HEAD`` + the guide's own first 6 nt + ``USER_ARM_FOOTPRINT``, and
#: the paper calls that a 39 nt tail, which is what these two sum to minus the
#: footprint.
#:
#: SIX BASES THAT CANNOT BE A PART. The head is the reverse complement of the
#: hammerhead's first 33 bases, so on the product the 6 nt it carries land
#: immediately 5' of the core, reverse complemented -- which is the paper's "6 bp
#: inverted repeat of the 5'-end of the protospacer, which needs to be present in
#: the HH sequence, where it serves to complete the HH cleavage site". A fixed
#: part list cannot state a sequence that is a function of the guide, which is
#: why ``gd-user`` has no :data:`CASSETTE_BY_METHOD` row and no vector one.
USER_ARM_HEAD = "AGCTTACUCGTTTCGTCCTCACGGACTCATCAG"
USER_ARM_FOOTPRINT = "CGGTGATGTCTGCTCAAGCG"

#: The two halves of the sgRNA 3' primer, which the whole 20 nt protospacer goes
#: between: S1 Table rows 38, 40 and 42 (CSN416, CSN422, CSN445) are all
#: ``USER_SPACER_HEAD`` + the guide + ``USER_SPACER_FOOTPRINT``, a 32 nt tail on
#: a 28 nt footprint in the sgRNA scaffold.
#:
#: THE HEAD IS THE HAMMERHEAD'S LAST 12 BASES, so the two fragments overlap by
#: the 8 nt ``AGTAAGCT`` inside the ribozyme core and that overlap is the USER
#: junction between them -- both primers carry their uracil at index 7. The split
#: is the paper's, not a choice made here.
USER_SPACER_HEAD = "AGTAAGCUCGTC"
USER_SPACER_FOOTPRINT = "GTTTTAGAGCTAGAAATAGCAAGTTAAA"

#: Where to fetch the map of a plasmid FLOW can offer for ``gd-user`` and has no
#: sequence for, read off ``data/external/fungal/plasmids.csv`` in FLOW: the
#: plasmid rows whose ``user_cassette`` is ``empty`` and whose ``nuclease`` is
#: set, which is what the app's picker gates on.
#:
#: IT EXISTS FOR THE REFUSAL, the same way :data:`CASSETTE_BLOCKED_BY_METHOD`
#: does. A ``gd-user`` document can name any of these and none of them is on
#: disk, so the honest answer is a refusal pointing at a fetchable file rather
#: than at a defect. Delete an entry the day its map lands in FLOW -- the id is
#: no longer needed once the sequence resolves -- and never guess one: a plasmid
#: absent from here is refused by name and without an Addgene id.
ADDGENE_BY_PLASMID = {
    # pFC330 to pFC333 were here and are not, because their maps landed in
    # FLOW's `data/external/fungal/maps/` and an entry for a plasmid whose
    # sequence is already on disk tells somebody to download a file they have.
    # `check_addgene_mirror` derives this table from the offerable rows minus
    # the mapped ones, so it caught the four the day the files arrived.
    "pAC1430": "127981",
    "pAC1748": "127982",
    "pAC1749": "127983",
    "pAC1750": "127984",
    "pDIV298": "204957",
    "pDIV299": "204967",
    "pDIV300": "204968",
    "pDIV301": "204969",
    "pDIV302": "204973",
    "pDIV303": "204978",
}

#: FLOW's nuclease names against the ``cas_type`` the guide finder knows.
#:
#: MAD7 IS ABSENT ON PURPOSE. It is a Cas12a-family enzyme and the obvious thing
#: is to send it down the ``cas12a`` route, but that route scans ``TTT[ACG]``,
#: which is TTTV. FLOW's library records MAD7's PAM as TTTN, from Mortensen, and
#: TTTN includes TTTT. Scanning TTTV for a TTTN enzyme silently drops every site
#: whose fourth base is T, and a guide table missing a quarter of its sites with
#: nothing said is worse than no guide table. Giving teemi a MAD7 of its own is a
#: change to the nuclease parameters every caller shares and needs its own
#: source read, so it is a decision rather than a line here.
CAS_TYPE_BY_NUCLEASE = {
    "Cas9": "cas9",
    "Cpf1/Cas12a": "cas12a",
}

#: The methods each task offers, which no single enum can express: FLOW states
#: it by having two schema files, each with its own ``method`` enum, and a
#: document naming the other task's method matches neither schema.
METHODS_BY_TASK = {
    "heterologous-expression": (
        "he-invivo-plasmid",
        "he-genomic-integration",
        "he-roci",
    ),
    "gene-deletion": ("gd-user", "gd-invivo", "gd-multiplex"),
}

PartId = Annotated[str, StringConstraints(pattern=r"^[A-Za-z0-9_]+$")]
NonEmpty = Annotated[str, StringConstraints(min_length=1)]


class _Frozen(BaseModel):
    """``extra="forbid"`` mirrors the schema's ``additionalProperties: false``,
    so a key FLOW does not define is an error rather than a silent no-op."""

    model_config = ConfigDict(frozen=True, extra="forbid", populate_by_name=True)


class Genome(_Frozen):
    """A REFERENCE, never the sequence, as the schema says."""

    accession: Annotated[str, StringConstraints(pattern=r"^GC[AF]_[0-9]{9}\.[0-9]+$")]
    assembly_name: Optional[str] = None
    strain: Optional[str] = None


class Organism(_Frozen):
    key: Literal[
        "a-nidulans",
        "a-oryzae",
        "a-niger",
        "t-reesei",
        "s-cerevisiae",
        "p-pastoris",
        "d-hansenii",
    ]
    genome: Optional[Genome] = None


class LibrarySource(_Frozen):
    type: Literal["library"] = "library"
    part_id: PartId


class InlineSource(_Frozen):
    type: Literal["inline"] = "inline"
    sequence: NonEmpty
    format: Literal["fasta", "genbank"]
    upload_id: Optional[str] = None


Source = Union[LibrarySource, InlineSource]


class Variant(_Frozen):
    """One alternative at a combinatorial position: a CHOICE, not a segment."""

    id: NonEmpty
    name: Optional[str] = None
    source: Optional[Source] = None


class ConstructPart(_Frozen):
    """One position on the DNA.  Slot-level facts live here, content on the
    source or on each variant, so alternatives cannot disagree about the slot."""

    id: NonEmpty
    type: Literal[
        "selection_marker",
        "replicator",
        "fluorescent_protein",
        "platform_flank",
        "plasmid_backbone",
        "promoter",
        "kozak_like",
        "signal_peptide",
        "cds",
        "linker_peptide",
        "nls_tag",
        "terminator",
        "protospacer",
        "sgRNA_scaffold",
        "crRNA_direct_repeat",
        "trna",
        "ribozyme",
    ]
    name: Optional[str] = None
    source: Optional[Source] = None
    variants: Optional[Tuple[Variant, ...]] = Field(default=None, min_length=1)
    reverse: bool = False
    in_tail: bool = False
    on_hand: bool = False
    fragment_on_hand: bool = False
    no_tail_fwd: bool = False
    no_tail_rev: bool = False
    drop_start: bool = False
    drop_stop: bool = False

    @model_validator(mode="after")
    def _one_source_of_truth(self) -> "ConstructPart":
        """The schema's ``not: required [source, variants]``.

        Its reason, verbatim: two sources of truth for "what goes here" is a bug
        waiting to be read the wrong way.
        """
        if self.source is not None and self.variants is not None:
            raise ValueError(
                f"position {self.id!r} has both source and variants; when "
                "variants is set it is the sole source of truth for what can "
                "sit here"
            )
        return self


class OligoPart(_Frozen):
    """Something ordered alongside the construct, not sitting in it.

    The slot flags are absent by design: none of them means anything off the
    DNA.  Nothing here is assembled, so these do not reach the plan.
    """

    id: NonEmpty
    type: Literal["crRNA_oligo", "repair_oligo", "ddpcr_probe"]
    name: Optional[str] = None
    source: Optional[Source] = None


class AssemblySettings(_Frozen):
    """In vivo assembly settings as collected, with no ranges enforced.

    Following FLOW: it does not know what a sensible Tm or overlap is for your
    host and polymerase, and a made-up limit that quietly rejects a valid
    number is worse than no limit.  Every quantity carries its unit in the
    name, because the one real bug in this area is 0.5 uM and 250 nM being the
    same number written two ways.
    """

    homology_bp: Optional[int] = Field(default=None, ge=0)
    target_tm_c: Optional[float] = None
    primer_conc_um: Optional[float] = Field(default=None, gt=0)
    min_footprint_nt: Optional[int] = Field(default=None, ge=1)
    polymerase: Optional[str] = None
    tune_overhangs: Optional[bool] = None


# --------------------------------------------------------------------------- #
# The deletion half: ``gene-deletion.schema.json``
#
# A deletion asks for a cut and a repair, not a construct, so none of these
# composes with the models above.  What they have in common is the header: the
# same ``flow_schema_version``, the same :class:`Organism`, the same
# :class:`AssemblySettings`, which FLOW's deletion schema takes by ``$ref`` from
# the expression one rather than restating.
# --------------------------------------------------------------------------- #


class GuideFilter(_Frozen):
    """How the backend narrows the guides it finds.  streptocad's defaults.

    Required in full rather than defaulted, because these are the numbers the
    user is shown and may change: a default here would be a second opinion
    about a value FLOW already sends.
    """

    off_target_upper: int = Field(ge=0)
    off_target_seed: int = Field(ge=1)
    gc_lower: float = Field(ge=0, le=1)
    gc_upper: float = Field(ge=0, le=1)
    pick: Literal["fewest-off-targets", "start-of-gene"]


class GuideWindow(_Frozen):
    """Where along the gene a guide may sit, as two fractions and an offset.

    The wire name of the first field is ``from``, which is a Python keyword, so
    the attribute is ``start`` -- the same split ``construct``/``positions``
    already makes, and for the same reason.  Both names validate.
    """

    start: float = Field(alias="from", ge=0, le=1)
    to: float = Field(ge=0, le=1)
    upstream_bp: int = Field(ge=0)


class CheckingPrimers(_Frozen):
    """Primers to verify the deletion afterwards.  ``on`` is the whole of what
    is required: the two numbers are FLOW's working values and absent means not
    decided, as the schema says of every optional field."""

    on: bool
    flanking_bp: Optional[int] = Field(default=None, ge=1)
    target_tm_c: Optional[float] = None


class Repair(_Frozen):
    """What is designed to repair the cut, if anything.

    ``none`` is a real answer and not an absence of one, which is why ``kind``
    is required and the two lengths are not: a document saying ``none`` carries
    neither length and is complete.
    """

    kind: Literal["oligo", "arms", "none"]
    oligo_length_nt: Optional[int] = Field(default=None, ge=2)
    arm_length_bp: Optional[int] = Field(default=None, ge=1)


class TargetGene(_Frozen):
    """One gene to delete.

    ``sgrna_count`` is a COUNT and ``library_guides`` is a list, and they are
    not two ways of saying the same thing: the guides named here fill slots in
    the count rather than adding to them, so a gene wanting two guides where one
    is published wants one designed.  The count stays the total because the
    total is what the backend is being asked for.

    A ``library_guide`` is a plain string and not :data:`PartId`, because the
    schema says ``string`` -- the pattern is the expression schema's rule for a
    position's source, and restating it here would reject an id FLOW's own
    schema accepts.
    """

    locus_tag: NonEmpty
    sgrna_count: Optional[int] = Field(default=None, ge=1)
    library_guides: Tuple[str, ...] = ()


class Target(_Frozen):
    """What to cut, with what, and what to put back.

    ``genes`` and ``site_ids`` are both optional and ``route`` says which one
    the document means: ``gene`` deletes the genes, ``diversify`` lands at
    platform sites.  The schema does not require the matching list for either,
    and neither does this -- an empty target is a design in progress, the same
    way a position with no part chosen is.
    """

    route: Literal["gene", "diversify"]
    nuclease: Literal["Cas9", "Cpf1/Cas12a", "MAD7"]
    plasmid_id: Optional[str] = None
    marker: Optional[str] = None
    genes: Tuple[TargetGene, ...] = ()
    site_ids: Tuple[str, ...] = ()
    repair: Repair
    guide_filter: GuideFilter
    guide_window: Optional[GuideWindow] = None
    checking_primers: Optional[CheckingPrimers] = None


class FlowDocument(_Frozen):
    """A whole FLOW design, as the frontend sends it: expression or deletion."""

    flow_schema_version: Literal["1.0"]
    task: Literal["heterologous-expression", "gene-deletion"]
    method: Literal[
        "he-invivo-plasmid",
        "he-genomic-integration",
        "he-roci",
        "gd-user",
        "gd-invivo",
        "gd-multiplex",
    ]
    organism: Organism
    #: The wire name is ``construct``; the attribute is ``positions`` because
    #: ``construct`` shadows a pydantic ``BaseModel`` member.  Both names
    #: validate, so a document is read exactly as FLOW writes it.
    #:
    #: Optional because a deletion has no construct, NOT because an expression
    #: design may omit it -- ``min_length`` still rejects an empty one, and
    #: ``_the_task_brings_its_own_half`` requires it for the task that needs it.
    positions: Optional[Tuple[ConstructPart, ...]] = Field(
        default=None, alias="construct", min_length=1
    )
    #: The deletion half, absent on an expression design.
    target: Optional[Target] = None
    name: Optional[str] = Field(default=None, max_length=200)
    topology: Optional[Literal["circular", "linear"]] = None
    oligos: Tuple[OligoPart, ...] = ()
    assembly: AssemblySettings = AssemblySettings()
    design_count: Optional[int] = Field(default=None, ge=1)
    library_version: Optional[str] = None

    @model_validator(mode="after")
    def _the_method_belongs_to_the_task(self) -> "FlowDocument":
        """FLOW says this by writing two schemas, each with its own enum."""
        allowed = METHODS_BY_TASK[self.task]
        if self.method not in allowed:
            raise ValueError(
                f"task {self.task!r} has methods {', '.join(allowed)}; the "
                f"document says method {self.method!r}"
            )
        return self

    @model_validator(mode="after")
    def _the_task_brings_its_own_half(self) -> "FlowDocument":
        """``construct`` for an expression design, ``target`` for a deletion.

        Each schema requires its own and forbids the other by having no
        property for it at all under ``additionalProperties: false``, so
        sending both is two documents in one envelope rather than a rich one.
        """
        needs, forbids = (
            ("positions", "target")
            if self.task == "heterologous-expression"
            else ("target", "positions")
        )
        wire = {"positions": "construct", "target": "target"}
        if getattr(self, needs) is None:
            raise ValueError(f"task {self.task!r} requires {wire[needs]!r}")
        if getattr(self, forbids) is not None:
            raise ValueError(
                f"task {self.task!r} has no {wire[forbids]!r}; that belongs to "
                "the other task's document"
            )
        return self

    @model_validator(mode="after")
    def _topology_matches_method(self) -> "FlowDocument":
        """The schema's ``allOf`` branches: the method pins the topology.

        A deletion has no ``topology`` property at all, so the only thing to
        check there is that the document did not send one.
        """
        expected = TOPOLOGY_BY_METHOD.get(self.method)
        if expected is None:
            if self.topology is not None:
                raise ValueError(
                    f"method {self.method!r} assembles no single molecule, so "
                    f"topology {self.topology!r} says nothing"
                )
            return self
        if self.topology is not None and self.topology != expected:
            raise ValueError(
                f"method {self.method!r} is {expected} but the document says "
                f"topology {self.topology!r}"
            )
        return self

    @property
    def resolved_topology(self) -> str:
        """The topology to build with, from the method when it is not sent.

        FLOW resolves it from ``Method.circular`` rather than leaving the
        backend to infer, but it is not a required field, so it is derived here
        when absent instead of guessed at later.
        """
        if self.method not in TOPOLOGY_BY_METHOD:
            raise ValueError(
                f"method {self.method!r} has no single assembled molecule, so "
                "it has no topology"
            )
        return self.topology or TOPOLOGY_BY_METHOD[self.method]


class UnhonouredSetting(ValueError):
    """The document asks for something this version would have to ignore.

    Raised rather than noted, and noted rather than ignored, because the
    settings it covers are ones the user chose on a screen. A window the app
    offers and the backend quietly widens, or a nuclease it offers and the
    backend quietly substitutes, gives back guides that answer a different
    question from the one that was asked -- and nothing in the result says so.
    Refusing is the only answer that cannot mislead.

    Attributes
    ----------
    setting : str
        The field, by the name it travels under.
    """

    def __init__(self, setting: str, reason: str) -> None:
        super().__init__(f"{setting}: {reason}")
        self.setting = setting
        self.reason = reason


class Guide(NamedTuple):
    """One spacer against one gene, designed here or taken from the library.

    A library guide carries only what a ``part_id`` and its DNA can say, so
    ``pam``, ``location``, ``strand`` and ``off_target_count`` are ``None`` on
    one: it was published as working rather than scored against this genome, and
    a zero would read as "no off-targets" when what is true is "not counted".
    """

    locus_tag: str
    spacer: str
    source: str
    gc: float
    pam: Optional[str] = None
    location: Optional[int] = None
    strand: Optional[int] = None
    off_target_count: Optional[int] = None


class Arm(NamedTuple):
    """One PCR-amplified homology arm, with the primers that make it.

    ``start`` and ``end`` are where it sits on the genome it was read from, so
    an arm can be checked against the assembly rather than taken on trust.
    """

    name: str
    amplicon: Any
    forward: Any
    reverse: Any
    tm_forward: float
    tm_reverse: float
    start: int
    end: int


class RepairTemplate(NamedTuple):
    """What is put back after the cut, for one gene.

    Named for the DNA rather than the setting: :class:`Repair` above is the
    document's own block, three fields the user chose, and this is what those
    three turn into.

    Exactly one of ``oligo`` and ``arms`` is set, and ``kind`` says which --
    ``none`` sets neither, because FLOW's schema is explicit that it is "end
    joining doing it, which is a choice and not an omission" and therefore
    something to report rather than an absence to skip.
    """

    locus_tag: str
    kind: Literal["oligo", "arms", "none"]
    oligo: Optional[str] = None
    oligo_name: Optional[str] = None
    arms: Optional[Tuple[Arm, Arm]] = None


class CheckingPair(NamedTuple):
    """One primer pair for reading an edit afterwards, for one gene.

    ``product_bp`` is what the pair amplifies from an unedited genome and
    ``deleted_product_bp`` what it amplifies once the CDS has gone; the
    difference between them IS the readout, so both are carried rather than
    either alone.
    """

    locus_tag: str
    forward: str
    reverse: str
    forward_name: str
    reverse_name: str
    tm_forward: float
    tm_reverse: float
    start: int
    end: int
    product_bp: int
    deleted_product_bp: int


class DeletionPlan(NamedTuple):
    """One plasmid's worth of a deletion: one guide, its cassette, its repair.

    One per GUIDE and not per gene, which is the other way round from
    :class:`RepairTemplate`: FLOW says of ``sgrna_count`` that more guides is
    more plasmids, so three guides against one gene are three of these sharing
    one repair.

    ``result`` is filled by :func:`plan_deletion` and left empty by the specs
    alone, the same split :func:`from_flow` and :func:`plan_flow` already make.

    ``spec`` IS EMPTY ON THE ONE METHOD THAT CLONES, and that is a statement
    rather than an omission: ``gd-invivo`` assembles a plasmid out of fragments
    and so has junctions to plan, while ``gd-user`` clones two amplicons into a
    deposited vector at overhangs the enzyme fixes. There is nothing for
    ``plan`` to decide, so there is no :class:`DesignSpec` to carry.

    ``result`` IS A ``DesignResult`` ON BOTH METHODS, because that is what a
    backend serves: the order sheet, the reactions, the construct and the
    tables built from them. On ``gd-user`` it is assembled by
    :func:`_user_result` out of measurements rather than returned by ``plan``,
    and the fields ``plan`` fills by searching are empty in it -- see there for
    which and why. ``cassette`` is the molecules those measurements were taken
    on, kept beside the paperwork rather than behind it: the two amplicons as
    pydna built them and the plasmid they closed into, which no
    ``DesignResult`` field holds.
    """

    locus_tag: str
    guide: Guide
    spec: Optional[DesignSpec] = None
    repair: Optional[RepairTemplate] = None
    checking: Optional[CheckingPair] = None
    result: Optional[Any] = None
    cassette: Optional["UserCassette"] = None


class UserCassette(NamedTuple):
    """One guide's RGR cassette, built and closed in its chosen plasmid.

    What ``gd-user`` puts in :attr:`DeletionPlan.cassette`. IT IS NOT A
    ``DesignResult`` AND DOES NOT IMITATE ONE. A ``DesignResult`` is what
    ``plan`` returns once it has searched footprints, tuned overhangs and
    scored junctions; every oligo here is transcribed from Nodvig 2015 S1 Table
    with 6 or 20 bases of the guide spliced into the middle, so there is
    nothing to score and a result shaped like a planned one would be claiming
    diagnostics nobody computed. :func:`_user_result` therefore builds the
    result this one goes beside with every searched field left empty, rather
    than this class growing the members a backend asks a result for.

    ``up`` is the PgpdA-side amplicon and ``dw`` the sgRNA-side one, each
    carrying the two primers that made it, and ``product`` is the closed
    plasmid. Order the four oligos, run the two PCRs, USER them together with
    the nicked vector in one step.
    """

    plasmid_id: str
    up: Any
    dw: Any
    product: Any

    @property
    def primers(self) -> Tuple[Any, ...]:
        """The four oligos, in the order they sit along the product."""
        return (
            self.up.forward_primer,
            self.up.reverse_primer,
            self.dw.forward_primer,
            self.dw.reverse_primer,
        )

    @property
    def feasible(self) -> bool:
        """Whether the plasmid closed, read off the molecule.

        :func:`guide_dataframe` asks this of every result, and here the honest
        answer is the one the topology gives: ligation raises rather than
        returning an open molecule, so a cassette that exists is a cassette
        that closed -- and this reads it back rather than restating it.
        """
        return bool(self.product.circular)


class UnplannedTask(NotImplementedError):
    """A document this module can read and :func:`from_flow` cannot design.

    The two halves of the contract moved apart on purpose.  Mirroring a schema
    is reading; planning is a route through ``crispr_cas`` and
    ``gibson_cloning`` that does not exist yet, and a deletion needs something
    neither has: the genome itself.  FLOW sends an accession and nothing in
    either repository turns one into a sequence.

    So a deletion validates here and stops here, loudly and by name, rather
    than reaching ``plan`` and failing somewhere that does not know what a task
    is.
    """

    def __init__(self, task: str, method: str) -> None:
        super().__init__(
            f"task {task!r} (method {method!r}) is a document this version can "
            f"validate but not design; only 'heterologous-expression' has a "
            f"planner"
        )
        self.task = task
        self.method = method


class UndecidedPosition(ValueError):
    """A position with no part chosen, which FLOW explicitly allows.

    A block drawn amber reading "Choose a part" is a legitimate state of a saved
    design, so this is not a malformed document -- there is simply nothing to
    design against that position yet.  ``fill`` stands a sequence in when a
    preview is wanted before every choice has been made.
    """

    def __init__(self, position_id: str) -> None:
        super().__init__(
            f"position {position_id!r} has no part chosen yet, so there is "
            "nothing to design against it; pass fill={{{0!r}: sequence}} to "
            "stand one in".format(position_id)
        )
        self.position_id = position_id


class UnknownPart(ValueError):
    """A ``part_id`` the library handed in does not have.

    FLOW's schema notes that ``parts.json`` is generated, that ids have been
    retired before, and that its own lookup returns undefined silently -- so an
    unpinned reference can fail quietly.  Here it fails loudly.

    ``wanted_by`` is the whole phrase for what asked, not an id, because the two
    documents name parts in places that are not alike: an expression design
    wants one at a position, a deletion wants a published spacer for a gene or a
    protospacer for a platform site, and calling any of those a position would
    make the message wrong for two of them.
    """

    def __init__(self, part_id: str, wanted_by: str) -> None:
        super().__init__(
            f"{wanted_by} wants part_id {part_id!r}, which the library does not "
            "have; check library_version"
        )
        self.part_id = part_id
        self.wanted_by = wanted_by


def _primer_design_from(settings: AssemblySettings, policy: Mapping) -> Dict[str, object]:
    """The spec's ``primer_design`` block, from the assembly settings.

    Lifted out of :func:`from_flow` unchanged when the deletion task arrived:
    both documents carry the same ``assembly`` block, by the same ``$ref``, so
    both translate it the same way or one of them is quietly planning at
    different reaction conditions from the other.
    """
    junction: Dict[str, object] = {}
    if settings.homology_bp is not None:
        junction["homology_length"] = settings.homology_bp
    if settings.tune_overhangs is not None:
        junction["tune_overhangs"] = settings.tune_overhangs
    # The one piece of policy that hangs off a FLOW field: how to search, once
    # tune_overhangs has said to.
    if "split_search" in policy:
        junction["split_search"] = policy["split_search"]

    primer_design: Dict[str, object] = {}
    if settings.target_tm_c is not None:
        primer_design["target_tm"] = settings.target_tm_c
    if settings.min_footprint_nt is not None:
        primer_design["footprint_len_min"] = settings.min_footprint_nt
    if settings.polymerase:
        # "It selects the Tm model; choosing that model is the backend's job."
        primer_design["polymerase"] = settings.polymerase
    if settings.primer_conc_um is not None:
        # Parsed since the schema was first mirrored and dropped on the floor
        # ever since, which left a document asking for 0.5 uM being planned at
        # pydna's 0.25 and every NEB number a degree under the web form.
        primer_design["primer_conc_um"] = settings.primer_conc_um
    if junction:
        primer_design["junction"] = junction
    return primer_design


def _sequence(
    source: Source, position_id: str, library: Mapping[str, str]
) -> Tuple[str, str]:
    """``(part id, DNA)`` for one source.

    A library source resolves through the mapping, because the schema is
    explicit that the backend resolves from the id and never from the name.  An
    inline source carries the uploaded file's *text*, so it is parsed -- with
    Biopython over a string buffer rather than pydna's parser, which reads a
    string that looks like a path and would turn browser text into a file read.
    Its id is the record's own, which :func:`_uploaded_id` still has to vet.
    """
    if isinstance(source, LibrarySource):
        if source.part_id not in library:
            raise UnknownPart(source.part_id, f"position {position_id!r}")
        return source.part_id, library[source.part_id]

    from io import StringIO

    from Bio import SeqIO

    record = SeqIO.read(StringIO(source.sequence), source.format)
    return record.id, str(record.seq).upper()


def _uploaded_id(
    record_id: str, where: str, fallback: str, taken: set, notes: list
) -> str:
    """An uploaded record's own id if a part can carry it, else ``fallback``.

    The record's id is the name the user knows the part by, and it is what the
    primer and PCR tables print.  A part id still has to be a :class:`Slug`,
    free of the separator composite ids are joined with, and unique across the
    spec, so an id failing any of those is replaced and the note says why.
    """
    from pydantic import TypeAdapter, ValidationError

    from teemi.design.combinatorial.spec import ID_SEPARATOR, Slug

    try:
        TypeAdapter(Slug).validate_python(record_id)
        why = (
            f"contains {ID_SEPARATOR!r}, so it cannot be a part id"
            if ID_SEPARATOR in record_id
            else "already names another part" if record_id in taken else ""
        )
    except ValidationError:
        why = "cannot be a part id"
    if why:
        notes.append(
            f"{where}: the uploaded record's id {record_id!r} {why}, so the "
            f"part is called {fallback!r}"
        )
        record_id = fallback
    taken.add(record_id)
    return record_id


def from_flow(
    document: Union[FlowDocument, Mapping],
    *,
    library: Mapping[str, str],
    policy: Optional[Mapping] = None,
    fill: Optional[Mapping[str, str]] = None,
) -> Tuple[DesignSpec, Tuple[str, ...]]:
    """A FLOW document plus the backend's policy -> one :class:`DesignSpec`.

    ``library`` maps ``part_id`` to DNA.  ``policy`` carries what FLOW says it
    never sends -- ``constraints``, ``objective``, and the ``split_search``
    detail behind ``tune_overhangs`` -- and every one of those has a default, so
    ``policy`` is optional.

    ``fill`` stands DNA in where a document has made no choice yet.  A key is
    either a position id, which replaces that whole position with one part, or
    ``"<position>/<variant>"``, which supplies one alternative at a
    combinatorial position -- the form :class:`UndecidedPosition` names, and the
    only one that can give four different genes to one slot.

    Returns the spec and any notes about the document: a ``drop_`` flag on a
    part type no codon applies to, a ``fill`` that was used, an ``oligos`` list
    that is not part of the construct.  They are notes rather than errors
    because none of them makes the design unbuildable.
    """
    doc = (
        document
        if isinstance(document, FlowDocument)
        else FlowDocument.model_validate(document)
    )
    # Read first, refuse second: a malformed deletion should still be named
    # field by field by the mirror rather than dismissed for its task.
    if doc.task != "heterologous-expression":
        raise UnplannedTask(doc.task, doc.method)
    fill = dict(fill or {})
    policy = dict(policy or {})
    notes: list = []
    unused = set(fill)
    # Every library id up front, because an upload named like a library part
    # further along would otherwise take the id first and collide with it.
    taken = {
        source.part_id
        for slot in doc.positions
        for source in [slot.source, *(v.source for v in slot.variants or ())]
        if isinstance(source, LibrarySource)
    }

    positions = []
    for slot in doc.positions:
        flags = {
            flag: True
            for flag in (
                "reverse",
                "in_tail",
                "on_hand",
                "fragment_on_hand",
                "no_tail_fwd",
                "no_tail_rev",
                "drop_start",
                "drop_stop",
            )
            if getattr(slot, flag)
        }
        if (slot.drop_start or slot.drop_stop) and slot.type not in TRANSLATED_TYPES:
            notes.append(
                f"{slot.id}: drop_start/drop_stop on a {slot.type}, which is not "
                "translated, so there is no codon of its own to drop"
            )
        # Said once per slot and at the run's level, because it is the one
        # thing about this design a reader cannot get from the order sheet:
        # the sheet's evidence is a missing row.
        if slot.on_hand and not slot.fragment_on_hand:
            notes.append(
                f"{slot.id}: its primers were marked as already held, so they "
                "are not on the order sheet and not in the price; the PCR is "
                "still designed, still on the worklist and still assembled"
            )
        if slot.fragment_on_hand:
            notes.append(
                f"{slot.id}: its fragment was marked as already made, so the "
                "PCR is not on the worklist and its two oligos are nowhere to "
                "be ordered or used; the fragment is still designed, still "
                "carries its homology and is still assembled. It fits only "
                "while the design either side of it is unchanged"
            )

        if slot.id in fill:
            unused.discard(slot.id)
            notes.append(
                f"{slot.id}: a sequence was stood in for it by the caller, not "
                "chosen in the document"
            )
            parts = [
                {
                    "id": f"{slot.id}.filled",
                    "name": slot.name,
                    "source": {"type": "inline", "sequence": fill[slot.id]},
                }
            ]
        elif slot.variants is not None:
            parts = []
            for variant in slot.variants:
                key = f"{slot.id}/{variant.id}"
                if key in fill:
                    unused.discard(key)
                    notes.append(
                        f"{key}: a sequence was stood in for it by the caller, "
                        "not chosen in the document"
                    )
                    parts.append(
                        {
                            # Not the bare variant id: that is only unique
                            # within its position, and part ids are unique
                            # across the whole spec.
                            "id": f"{slot.id}.{variant.id}",
                            "name": variant.name,
                            "source": {"type": "inline", "sequence": fill[key]},
                        }
                    )
                    continue
                if variant.source is None:
                    raise UndecidedPosition(key)
                part_id, dna = _sequence(variant.source, slot.id, library)
                if isinstance(variant.source, InlineSource):
                    part_id = _uploaded_id(
                        part_id, key, f"{slot.id}_{variant.id}", taken, notes
                    )
                parts.append(
                    {
                        "id": part_id,
                        "name": variant.name,
                        "source": {"type": "inline", "sequence": dna},
                    }
                )
        else:
            if slot.source is None:
                raise UndecidedPosition(slot.id)
            part_id, dna = _sequence(slot.source, slot.id, library)
            if isinstance(slot.source, InlineSource):
                part_id = _uploaded_id(
                    part_id, slot.id, f"{slot.id}_part", taken, notes
                )
            parts = [
                {
                    "id": part_id,
                    "name": slot.name,
                    "source": {"type": "inline", "sequence": dna},
                }
            ]
        positions.append({"id": slot.id, "name": slot.name, "parts": parts, **flags})

    if unused:
        raise KeyError(
            f"fill names {', '.join(sorted(unused))}, which is not a position "
            "or a position/variant in this document; a typo here would "
            "silently leave the real slot undecided"
        )

    if doc.oligos:
        notes.append(
            f"{len(doc.oligos)} oligo(s) sit alongside the construct and are not "
            f"assembled, so they are not in this plan: "
            f"{', '.join(o.id for o in doc.oligos)}"
        )

    primer_design = _primer_design_from(doc.assembly, policy)

    raw: Dict[str, object] = {
        "design": {
            "name": doc.name or doc.method,
            "topology": doc.resolved_topology,
            "description": f"{doc.task} / {doc.method} / {doc.organism.key}",
        },
        "positions": positions,
    }
    if primer_design:
        raw["primer_design"] = primer_design
    for key in ("constraints", "objective"):
        if key in policy:
            raw[key] = policy[key]

    return load_spec(raw), tuple(notes)


def load_flow(
    path,
    *,
    library: Mapping[str, str],
    policy: Optional[Mapping] = None,
    fill: Optional[Mapping[str, str]] = None,
) -> Tuple[DesignSpec, Tuple[str, ...]]:
    """:func:`from_flow` on a document read from a JSON file."""
    import json
    from pathlib import Path

    return from_flow(
        json.loads(Path(path).read_text()),
        library=library,
        policy=policy,
        fill=fill,
    )


def plan_flow(
    document: Union[FlowDocument, Mapping],
    *,
    library: Mapping[str, str],
    policy: Optional[Mapping] = None,
    fill: Optional[Mapping[str, str]] = None,
    **plan_kwargs,
):
    """Design a FLOW document: :func:`from_flow` then
    :func:`~teemi.design.combinatorial.report.plan`.

    Returns ``(result, notes)``.  ``plan_kwargs`` go straight to ``plan``, so
    ``offline`` and ``include_designs`` work as they do there.  ``sources`` is
    not among them on purpose: every part is resolved to an inline sequence
    before the spec exists, so there is no path for a file source to come from.
    """
    from teemi.design.combinatorial.report import plan
    from teemi.design.combinatorial.sources import SourceResolver

    spec, notes = from_flow(document, library=library, policy=policy, fill=fill)
    return plan(spec, sources=SourceResolver(), **plan_kwargs), notes


def _cds_lengths(genome, locus_tags) -> Dict[str, int]:
    """The spliced length of each wanted CDS, which is what a window is a
    fraction of. ``len`` of a compound location is the sum of its parts, so an
    intron-bearing gene measures as the finder reads it rather than as the
    span it covers on the chromosome."""
    wanted = set(locus_tags)
    lengths: Dict[str, int] = {}
    for feature in genome.features:
        if feature.type != "CDS":
            continue
        tag = feature.qualifiers.get("locus_tag", [None])[0]
        if tag in wanted and tag not in lengths:
            lengths[tag] = len(feature.location)
    return lengths


def _library_guide(
    part_id: str, locus_tag: str, library: Mapping[str, str], wanted_by: str
) -> Guide:
    """A spacer the user chose from the library, by its ``part_id``."""
    if part_id not in library:
        raise UnknownPart(part_id, wanted_by)
    spacer = str(library[part_id]).strip().upper()
    gc = sum(1 for base in spacer if base in "CG") / len(spacer) if spacer else 0.0
    return Guide(locus_tag=locus_tag, spacer=spacer, source=part_id, gc=gc)


def guides_for(
    document: Union[FlowDocument, Mapping],
    *,
    library: Mapping[str, str],
    genome=None,
    cache_dir=None,
) -> Tuple[Tuple[Guide, ...], Tuple[str, ...]]:
    """A gene deletion document -> the spacers it asks for, and any notes.

    The first half of designing a deletion: what to cut. Turning those guides
    into cassettes, primers and a repair is the rest, and is not here yet.

    ``library`` maps ``part_id`` to DNA, the same mapping :func:`from_flow`
    takes, and is what a ``library_guides`` entry resolves through. ``genome``
    is for tests and for a caller that already holds one; left out, it is
    fetched from the accession the document carries, which is the arrangement
    FLOW asked for -- its schema sends a reference and never a sequence.

    Returns
    -------
    guides : tuple of Guide
        Every gene's guides in the document's own gene order, each gene's own in
        the order ``pick`` asked for.
    notes : tuple of str
        What the document said that the result does not show on its face: a gene
        that could not fill its count, a library guide that filled a slot.

    Raises
    ------
    UnplannedTask
        The document is not a gene deletion.
    UnhonouredSetting
        It asks for a nuclease or a window this version would have to ignore.
    UnknownPart
        A ``library_guides`` or ``site_ids`` entry is not in ``library``.

    Notes
    -----
    WHAT IS HONOURED, AND WHAT IS REFUSED. ``guide_filter`` goes through whole:
    its four numbers are four of ``SgRNAargs``' own, under the same names, so
    nothing is reinterpreted. ``guide_window`` is honoured as the fractions it
    is, measured on the protospacer's start along the spliced CDS -- but
    ``upstream_bp`` is refused, because the finder scans inside the CDS and
    nothing upstream of it is ever a candidate, so a non-zero value could only
    be ignored. ``pick`` chooses between the guides that survive: fewest
    off-targets, or nearest the start of the gene.

    ONE SCAN FOR EVERY GENE. ``find_off_target_hits`` counts seeds across the
    whole genome and takes about as long as the rest of the work put together,
    so every locus tag goes into one :class:`SgRNAargs` and the result is split
    afterwards. Ten genes cost one scan rather than ten.
    """
    from teemi.design.crispr_cas import SgRNAargs, extract_sgRNAs, _nuclease_for

    doc = (
        document
        if isinstance(document, FlowDocument)
        else FlowDocument.model_validate(document)
    )
    if doc.task != "gene-deletion":
        raise UnplannedTask(doc.task, doc.method)

    target = doc.target
    notes: list = []

    # The diversify route designs nothing: a platform site is a curated
    # protospacer, so its id IS the answer and no genome is needed to give it.
    if target.route == "diversify":
        guides = tuple(
            _library_guide(site_id, site_id, library, f"site {site_id!r}")
            for site_id in target.site_ids
        )
        if not guides:
            notes.append("route 'diversify' with no site_ids: nothing to target")
        return guides, tuple(notes)

    if target.nuclease not in CAS_TYPE_BY_NUCLEASE:
        raise UnhonouredSetting(
            "nuclease",
            f"{target.nuclease!r} has no parameters here; this version scans for "
            f"{', '.join(sorted(CAS_TYPE_BY_NUCLEASE))}",
        )
    cas_type = CAS_TYPE_BY_NUCLEASE[target.nuclease]

    window = target.guide_window
    if window is not None and window.upstream_bp:
        raise UnhonouredSetting(
            "guide_window.upstream_bp",
            f"{window.upstream_bp} bp upstream was asked for and the finder scans "
            "inside the CDS only, so no candidate could ever lie there",
        )

    genes = [gene for gene in target.genes if gene.locus_tag]
    if not genes:
        return (), ("route 'gene' with no genes: nothing to target",)

    # Each gene's own library guides fill slots in its count rather than adding
    # to them, which is what FLOW's schema says of the field: a gene wanting two
    # guides where one is published wants one designed.
    chosen: Dict[str, list] = {}
    wanted: Dict[str, int] = {}
    asked: Dict[str, int] = {}
    for gene in genes:
        from_library = [
            _library_guide(
                part_id, gene.locus_tag, library, f"gene {gene.locus_tag!r}"
            )
            for part_id in gene.library_guides
        ]
        count = gene.sgrna_count if gene.sgrna_count is not None else 1
        chosen[gene.locus_tag] = from_library
        asked[gene.locus_tag] = count
        wanted[gene.locus_tag] = max(count - len(from_library), 0)
        if from_library:
            notes.append(
                f"{gene.locus_tag}: {len(from_library)} of {count} guides came from "
                f"the library ({', '.join(gene.library_guides)})"
            )

    to_design = [tag for tag, number in wanted.items() if number]
    if to_design:
        if genome is None:
            genome = _genome_of(doc, cache_dir)

        hits = extract_sgRNAs(
            SgRNAargs(
                genome,
                to_design,
                cas_type=cas_type,
                off_target_seed=target.guide_filter.off_target_seed,
                off_target_upper=target.guide_filter.off_target_upper,
                gc_lower=target.guide_filter.gc_lower,
                gc_upper=target.guide_filter.gc_upper,
            )
        )
        protospacer_len = _nuclease_for(cas_type).protospacer_len
        lengths = _cds_lengths(genome, to_design)

        for tag in to_design:
            mine = hits[hits.locus_tag == tag].copy()
            # Where the protospacer STARTS along the CDS, as a fraction of it.
            # ``sgrna_loc`` is one past its end, in the coordinates the finder
            # reads the CDS in, so the start is that less the spacer's length.
            length = lengths.get(tag)
            if length:
                mine["along_gene"] = (mine.sgrna_loc - protospacer_len) / length
                if window is not None:
                    mine = mine[
                        (mine.along_gene >= window.start) & (mine.along_gene <= window.to)
                    ]
            elif window is not None and (window.start, window.to) != (0.0, 1.0):
                notes.append(
                    f"{tag}: no CDS of that locus tag in the genome, so the guide "
                    "window could not be applied"
                )

            if target.guide_filter.pick == "start-of-gene":
                mine = mine.sort_values(by="sgrna_loc", ascending=True)
            else:
                mine = mine.sort_values(by="off_target_count", ascending=True)

            for row in mine.head(wanted[tag]).itertuples():
                chosen[tag].append(
                    Guide(
                        locus_tag=tag,
                        spacer=row.sgrna,
                        source="designed",
                        gc=float(row.gc),
                        pam=row.pam,
                        location=int(row.sgrna_loc),
                        strand=int(row.sgrna_strand),
                        off_target_count=int(row.off_target_count),
                    )
                )
            if len(chosen[tag]) < asked[tag]:
                notes.append(
                    f"{tag}: asked for {asked[tag]} guides and "
                    f"{len(chosen[tag])} survived the filters"
                )

    return (
        tuple(guide for gene in genes for guide in chosen[gene.locus_tag]),
        tuple(notes),
    )


def _genome_of(document: FlowDocument, cache_dir=None):
    """The host sequence a deletion is designed against, fetched if need be."""
    if document.organism.genome is None:
        raise UnhonouredSetting(
            "organism.genome",
            "a deletion is designed against the host sequence and the document "
            "carries no accession to fetch it by",
        )
    from teemi.design.fetch_sequences import genome_for

    return genome_for(document.organism.genome.accession, cache_dir)


def repairs_for(
    document: Union[FlowDocument, Mapping],
    *,
    genome=None,
    cache_dir=None,
    offline: bool = True,
) -> Tuple[Tuple[RepairTemplate, ...], Tuple[str, ...]]:
    """A gene deletion document -> what is put back after the cut.

    The other half of :func:`guides_for`, and the schema keeps them apart on
    purpose: "How the break is repaired, which is a different question from how
    the plasmid is built." One repair per GENE, not per guide -- FLOW says of
    ``sgrna_count`` that "more guides is more chances and more plasmids", so
    three guides against one gene are three attempts at the same deletion and
    share the one template.

    Parameters
    ----------
    genome : Dseqrecord, optional
        The host. Left out, it is fetched from the document's accession, which
        ``kind: "none"`` and the diversify route never need.
    offline : bool, optional
        Default ``True``: primer melting temperatures come from
        :func:`~teemi.design.combinatorial.tm.local_tm`, at the reaction's own
        salts, and nothing is asked of NEB. Pass ``False`` for NEB's answer and
        a network request per primer.

    Returns
    -------
    repairs : tuple of RepairTemplate
        One per gene, in the document's gene order.
    notes : tuple of str
        What the document asked that the result does not show on its face.

    Raises
    ------
    UnhonouredSetting
        A repair kind with no length to build it to, or no genome to read.

    Notes
    -----
    BOTH CONVENTIONS ARE THE SCHEMA'S OWN, not a reading of it. Of
    ``oligo_length_nt`` it says "the whole oligo, both halves together. Split
    evenly around the join", and of ``arm_length_bp`` "how much genome each arm
    reaches into". So an oligo is ``oligo_length_nt // 2`` either side of the
    join and an arm is ``arm_length_bp`` of genome, and in both cases what is
    removed is the whole CDS: the task's own blurb is "Remove a gene from the
    host genome", and the arms flank the gene rather than the cut.

    An odd ``oligo_length_nt`` cannot be split evenly, so it is rounded down by
    one base and noted. That is reported rather than refused because the result
    is still the oligo that was asked for to within a base, where a widened
    window or a substituted nuclease would be a different answer altogether.

    ON A CONCATENATED GENOME, an arm reaching past the end of its own contig
    reads into the next one. :func:`~teemi.design.fetch_sequences.genome_for`
    joins the chromosomes, so a gene within ``arm_length_bp`` of a contig edge
    takes an arm that is partly somebody else's sequence. The slice is clamped
    at the genome's two ends and nowhere in between, which is the one place this
    is worth knowing before trusting an arm near a scaffold boundary.
    """
    from teemi.design.combinatorial.tm import local_tm

    doc = (
        document
        if isinstance(document, FlowDocument)
        else FlowDocument.model_validate(document)
    )
    if doc.task != "gene-deletion":
        raise UnplannedTask(doc.task, doc.method)

    target = doc.target
    notes: list = []

    if target.route == "diversify":
        return (), ("route 'diversify' lands cargo at a site and deletes nothing",)

    genes = [gene for gene in target.genes if gene.locus_tag]
    if not genes:
        return (), ("route 'gene' with no genes: nothing to repair",)
    tags = [gene.locus_tag for gene in genes]

    if target.repair.kind == "none":
        return (
            tuple(RepairTemplate(locus_tag=tag, kind="none") for tag in tags),
            ("repair 'none': the break is left to end joining, as asked",),
        )

    if genome is None:
        genome = _genome_of(doc, cache_dir)

    if target.repair.kind == "oligo":
        length = target.repair.oligo_length_nt
        if length is None:
            raise UnhonouredSetting(
                "repair.oligo_length_nt",
                "kind 'oligo' was asked for with no length, and an oligo of "
                "undecided length cannot be ordered",
            )
        half = length // 2
        if length % 2:
            notes.append(
                f"repair.oligo_length_nt {length} is odd and the schema splits "
                f"it evenly, so each oligo is {half * 2} nt"
            )
        from teemi.design.gibson_cloning import extract_locus_tag_homology_arms

        frame = extract_locus_tag_homology_arms(genome, tags, arm_length=half)
        by_tag = (
            {row.locus_tag: row for row in frame.itertuples()}
            if not frame.empty
            else {}
        )
        repairs = []
        for tag in tags:
            row = by_tag.get(tag)
            if row is None:
                notes.append(f"{tag}: no CDS of that locus tag in the genome")
                continue
            if len(row.repair_oligo) != half * 2:
                notes.append(
                    f"{tag}: the gene lies within {half} bp of the end of the "
                    f"sequence, so its oligo is {len(row.repair_oligo)} nt"
                )
            repairs.append(
                RepairTemplate(
                    locus_tag=tag,
                    kind="oligo",
                    oligo=row.repair_oligo,
                    oligo_name=row.repair_oligo_name,
                )
            )
        return tuple(repairs), tuple(notes)

    # kind == "arms"
    length = target.repair.arm_length_bp
    if length is None:
        raise UnhonouredSetting(
            "repair.arm_length_bp",
            "kind 'arms' was asked for with no length, and an arm of undecided "
            "length cannot be amplified",
        )
    from teemi.build.PCR import primer_tm_neb
    from teemi.design.gibson_cloning import find_up_dw_repair_templates

    def celsius(seq: str) -> float:
        return local_tm(str(seq)).celsius

    found = find_up_dw_repair_templates(
        genome,
        tags,
        target_tm=int(doc.assembly.target_tm_c or 65),
        primer_calc_function=celsius if offline else primer_tm_neb,
        arm_length_bp=length,
    )
    by_tag = {record["name"]: record for record in found}
    repairs = []
    for tag in tags:
        record = by_tag.get(tag)
        if record is None:
            notes.append(f"{tag}: no CDS of that locus tag in the genome")
            continue
        repairs.append(
            RepairTemplate(
                locus_tag=tag,
                kind="arms",
                arms=(
                    Arm(
                        name=f"{tag}_UP{length}",
                        amplicon=record["up_repair"],
                        forward=record["up_forwar_p"],
                        reverse=record["up_reverse_p"],
                        tm_forward=record["tm_up_forwar_p"],
                        tm_reverse=record["tm_up_reverse_p"],
                        start=record["location_up_start"],
                        end=record["location_up_end"],
                    ),
                    Arm(
                        name=f"{tag}_DW{length}",
                        amplicon=record["dw_repair"],
                        forward=record["dw_forwar_p"],
                        reverse=record["dw_reverse_p"],
                        tm_forward=record["tm_dw_forwar_p"],
                        tm_reverse=record["tm_dw_reverse_p"],
                        start=record["location_dw_start"],
                        end=record["location_dw_end"],
                    ),
                ),
            )
        )
    return tuple(repairs), tuple(notes)


def _vector_for(method: str) -> Tuple[str, ...]:
    """The fragments a method's plasmid is assembled from, or why it has none.

    The refusals are still phrased about the cassette, because that is what is
    missing: a method whose cassette cannot be written down has no vector to
    write down either, and naming the cassette says which fact is absent.

    ``gd-user`` IS NOT MISSING A FACT, it is somebody else's work.
    :func:`user_cassettes_for` designs it and :func:`plan_deletion` sends it
    there, so only this planner cannot have it -- and a refusal saying no
    cassette is declared would be true of this function and misleading about the
    method. Naming the function that does design it is the useful answer.
    """
    if method in VECTOR_BY_METHOD:
        return VECTOR_BY_METHOD[method]
    if method == "gd-user":
        raise UnhonouredSetting(
            "method",
            "'gd-user' clones its cassette into a plasmid the user picks rather "
            "than assembling it from fragments, so this planner has nothing to "
            "resolve for it; user_cassettes_for designs it, and plan_deletion "
            "is the door that knows both routes",
        )
    raise UnhonouredSetting(
        "method",
        CASSETTE_BLOCKED_BY_METHOD.get(
            method, f"no cassette is declared for {method!r}"
        ),
    )


def deletion_specs(
    document: Union[FlowDocument, Mapping],
    *,
    library: Mapping[str, str],
    genome=None,
    cache_dir=None,
    policy: Optional[Mapping] = None,
    offline: bool = True,
) -> Tuple[Tuple[DeletionPlan, ...], Tuple[str, ...]]:
    """A gene deletion document -> one :class:`DesignSpec` per guide.

    :func:`from_flow`'s counterpart for the other task, and it returns many
    where that returns one: a deletion's guides are separate plasmids, so a
    document asking for three guides against one gene is three designs that
    happen to share a repair template.

    Parameters
    ----------
    library : Mapping[str, str]
        ``part_id`` to DNA, and fragment id to DNA: every element of
        :data:`VECTOR_BY_METHOD` is resolved through it, so the sequences come
        from the same library the guides were chosen from. FLOW merges its
        ``fragments/`` records into this mapping for exactly that reason.
    genome : Dseqrecord, optional
        Passed to :func:`guides_for` and :func:`repairs_for`; fetched from the
        document's accession when both need one and neither was given it.
    policy : Mapping, optional
        As :func:`from_flow` takes it: the bounds and weights FLOW never sends.
    offline : bool
        Passed to :func:`checking_primers_for`, which is the only part of this
        that can go to NEB. The cassette's own primers are designed by
        ``plan``, which takes the same flag separately.

    Returns
    -------
    plans : tuple of DeletionPlan
        One per guide, in gene order then guide order, each with its spec, its
        gene's repair and its gene's checking pair -- both of which several
        plans may share, since a gene is deleted once however many guides are
        aimed at it. ``result`` is empty; :func:`plan_deletion` fills it.
    notes : tuple of str
        Everything :func:`guides_for` and :func:`repairs_for` reported, and
        anything this step added.

    Notes
    -----
    THE SPEC IS THE PLASMID, and it is circular. It was the cassette and linear
    until pAC1935 turned up -- the template every ESF-CRISPR fragment is
    amplified from, which the paper never deposited and the authors supplied on
    21 December 2026. Before it there was no way to say what was in a fragment,
    only what was in the insert; with it the five fragments of
    :data:`VECTOR_BY_METHOD` are molecules, and what closes in the host is a
    vector rather than a cassette waiting for one.

    Which means the junctions are now teemi's to design -- all five of them,
    including the 60 bp one that carries the guide. A fragment here is the
    template span between its primers' anchors with the tails trimmed off,
    because a tail IS a junction and the junctions change with the guide.
    ``data/external/fungal/ESF_CRISPR_FRAGMENTS.md`` in the app's repository is
    where the five-fragment architecture is written down, and
    ``scripts/build_invivo_fragments.py`` is what cuts the fragments.
    """
    doc = (
        document
        if isinstance(document, FlowDocument)
        else FlowDocument.model_validate(document)
    )
    if doc.task != "gene-deletion":
        raise UnplannedTask(doc.task, doc.method)

    vector = _vector_for(doc.method)
    policy = dict(policy or {})

    if genome is None and doc.target.route == "gene":
        genome = _genome_of(doc, cache_dir)

    guides, notes = guides_for(doc, library=library, genome=genome)
    repairs, repair_notes = repairs_for(doc, genome=genome, cache_dir=cache_dir)
    checks, check_notes = checking_primers_for(
        doc, genome=genome, cache_dir=cache_dir, offline=offline
    )
    notes = tuple(notes) + tuple(repair_notes) + tuple(check_notes)
    repair_by_tag = {repair.locus_tag: repair for repair in repairs}
    check_by_tag = {check.locus_tag: check for check in checks}

    primer_design = _primer_design_from(doc.assembly, policy)
    plans = []
    seen: Dict[str, int] = {}
    for guide in guides:
        seen[guide.locus_tag] = seen.get(guide.locus_tag, 0) + 1
        number = seen[guide.locus_tag]
        positions = []
        for element in vector:
            if element == GUIDE_SLOT:
                # THE GUIDE RIDES IN THE TAILS. A spacer is 20 bp and pydna
                # cannot design a footprint onto 20 bp at any sensible Tm, so a
                # slot amplified like the rest comes back as a critical
                # `no_footprint` for every design. It is not a fragment in any
                # of these methods: it is built into the primers that join the
                # elements either side of it, which is what in_tail means.
                positions.append(
                    {
                        "id": f"{guide.locus_tag}_{number}_{GUIDE_SLOT}",
                        "name": f"{guide.locus_tag} guide {number} ({guide.source})",
                        "parts": [
                            {
                                "id": f"{guide.locus_tag}_{number}_spacer",
                                "source": {
                                    "type": "inline",
                                    "sequence": guide.spacer,
                                },
                            }
                        ],
                        "in_tail": True,
                    }
                )
                continue
            if element not in library:
                raise UnknownPart(element, f"method {doc.method!r} vector")
            positions.append(
                {
                    "id": element,
                    "parts": [
                        {
                            "id": element,
                            "source": {
                                "type": "inline",
                                "sequence": library[element],
                            },
                        }
                    ],
                }
            )

        raw: Dict[str, object] = {
            "design": {
                "name": f"{doc.method} {guide.locus_tag} guide {number}",
                # Circular, because this IS the vector. Every junction in it
                # is made by a primer tail, the closing one included: cas9 ends
                # in 50 bp of homology to AMA1-part1, which is oKST_337's tail
                # in the paper and teemi's to design here.
                "topology": "circular",
                "description": (
                    f"{doc.task} / {doc.method} / {doc.organism.key} / "
                    f"{guide.locus_tag}"
                ),
            },
            "positions": positions,
        }
        if primer_design:
            raw["primer_design"] = primer_design
        for key in ("constraints", "objective"):
            if key in policy:
                raw[key] = policy[key]

        plans.append(
            DeletionPlan(
                locus_tag=guide.locus_tag,
                guide=guide,
                spec=load_spec(raw),
                repair=repair_by_tag.get(guide.locus_tag),
                checking=check_by_tag.get(guide.locus_tag),
            )
        )

    if not plans:
        notes = notes + ("no guide survived, so there is nothing to design",)
    return tuple(plans), notes


def nicked_vector_for(
    plasmid_id: str, *, library: Mapping[str, str], maps: Optional[Mapping] = None
) -> Any:
    """``target.plasmid_id`` -> the nicked vector a USER cassette goes into.

    The other half of what :func:`deletion_specs` resolves, for the method whose
    vector is not a table entry: ``gd-invivo`` assembles its plasmid out of the
    fragments :data:`VECTOR_BY_METHOD` names, while ``gd-user`` clones into a
    deposited one the user picked on a screen. One method, many vectors, so the
    plasmid arrives per document and is resolved through the same ``library``
    mapping every other sequence comes out of.

    Parameters
    ----------
    plasmid_id : str
        ``target.plasmid_id``, by the name FLOW's ``plasmids.csv`` calls it in
        its ``plasmid_name`` column.
    library : Mapping[str, str]
        ``part_id`` to DNA, as :func:`deletion_specs` takes it, with FLOW's
        plasmid maps merged in.
    maps : Mapping[str, Dseqrecord], optional
        ``plasmid_name`` to the deposited map, for the plasmids a caller has one
        of. SEPARATE FROM ``library`` BECAUSE IT IS A DIFFERENT KIND OF THING: a
        library value is the DNA of a part, and a map is that DNA plus what is
        known about it. Where a map is given, its features ride through to the
        product, which is the deliverable this route exists to produce; where it
        is not, the bare sequence still designs the same molecule, unannotated.

    Returns
    -------
    Dseqrecord
        PacI linearised and nicked, carrying the two 9 nt 3' overhangs
        :func:`~teemi.design.cloning.Nt_Bbc_CI` leaves, which are what a USER
        primer's uracil tail anneals to, and the deposited map's features when
        ``maps`` carried them.

    Raises
    ------
    UnhonouredSetting
        If the plasmid has no map in the library, no PacI site, or more than
        one. NO FALLBACK, and the reason is that every fallback here designs
        against a molecule nobody has: substituting a mapped plasmid for an
        unmapped one builds the right cassette into the wrong backbone, and
        nicking a plasmid whose cassette is already occupied plans a cloning
        step that cannot physically happen. Both verify happily afterwards,
        because what is verified is the molecule that was designed.
    """
    from Bio.Restriction import PacI
    from pydna.dseqrecord import Dseqrecord

    from teemi.design.cloning import Nt_Bbc_CI

    deposited = (maps or {}).get(plasmid_id)
    sequence = str(deposited.seq) if deposited is not None else library.get(plasmid_id)
    if not sequence:
        addgene = ADDGENE_BY_PLASMID.get(plasmid_id)
        raise UnhonouredSetting(
            "plasmid_id",
            f"{plasmid_id!r} has no map in the library, so there is no sequence "
            + (
                f"to linearise; its map is Addgene {addgene}"
                if addgene
                else "to linearise, and no Addgene id for it is recorded here"
            ),
        )

    # The cut and not a count of ``TTAATTAA``: a site straddling the origin of a
    # circular map is a site, and a string search over the written-down sequence
    # misses it.
    cuts = Dseqrecord(
        sequence if deposited is None else deposited, circular=True
    ).cut(PacI)
    if not cuts:
        raise UnhonouredSetting(
            "plasmid_id",
            f"{plasmid_id!r} has no PacI site to linearise at; in a USER vector "
            "that means the cassette is occupied and the site was consumed "
            "closing it, so there is nothing left to clone into",
        )
    if len(cuts) > 1:
        raise UnhonouredSetting(
            "plasmid_id",
            f"{plasmid_id!r} has {len(cuts)} PacI sites and a USER vector is "
            "linearised at one, so which of them the cassette goes in at is not "
            "declared anywhere; picking one is picking the design",
        )

    try:
        nicked = Nt_Bbc_CI(cuts[0])
    except ValueError as unnickable:
        # PacI linearises plenty that Nt.BbvCI cannot nick, and the plasmid is a
        # field the user picked on a screen -- so the refusal has to name that
        # field. A bare ValueError out of the chemistry is a 500 at the API
        # boundary, which reads as a defect rather than as an answer.
        raise UnhonouredSetting(
            "plasmid_id",
            f"{plasmid_id!r} has a PacI site with no Nt.BbvCI linker around it, "
            f"so there is no USER overhang to clone into: {unnickable}",
        ) from unnickable

    # NOTHING IS SHIFTED, AND THAT IS A MEASUREMENT RATHER THAN AN ASSUMPTION.
    # The nick moves no base: it changes which strand covers each end, and
    # `str(Dseq)` spans both strands, so the cut record's own coordinates are
    # already in register on the nicked molecule. Every feature of pAC573 was
    # checked to extract the same DNA before and after, which is the only check
    # an off-by-one cannot pass.
    #
    # `source` is left behind: it spans the deposited circle, and what this
    # returns is a linear fragment of it that is about to become a different
    # plasmid. A feature saying the whole molecule is pAC573 would be the one
    # annotation here that is false.
    record = Dseqrecord(nicked)
    record.features = [
        feature for feature in cuts[0].features if feature.type != "source"
    ]
    return record


def _user_cassette(guide: Guide, number: int, plasmid_id: str, nicked, template):
    """One guide -> its two amplicons and the plasmid they close.

    The chemistry, with no document in it, so the molecules can be read without
    a genome: :func:`user_cassettes_for` is what turns a document into calls of
    this.
    """
    from pydna.amplify import pcr
    from pydna.assembly2 import Assembly, sticky_end_sub_strings
    from pydna.dseqrecord import Dseqrecord
    from pydna.primer import Primer

    from teemi.design.cloning import USER_enzyme

    name = f"{guide.locus_tag}_{number}"
    up = pcr(
        Primer(USER_VECTOR_FWD, name="PgpdA-pac-up-fwd"),
        # The guide's own first 6 nt, written forwards: this is a reverse
        # primer, so they land on the product reverse complemented, which is the
        # inverted repeat the hammerhead needs to cleave at the guide's 5' end.
        Primer(
            USER_ARM_HEAD + guide.spacer[:6] + USER_ARM_FOOTPRINT,
            name=f"{name}_RGR_rv",
        ),
        template,
    )
    dw = pcr(
        Primer(
            USER_SPACER_HEAD + guide.spacer + USER_SPACER_FOOTPRINT,
            name=f"{name}_RGR_fwd",
        ),
        Primer(USER_VECTOR_RV, name="TtrpC-short-pac-dw-rv"),
        template,
    )

    # NAMED BEFORE THEY ARE JOINED, because pydna labels each row of the
    # assembly figure with the fragment's `name`, and `simulate` names its
    # amplicons after their part for the same reason. These are the words the
    # primer and PCR tables already use for the same three pieces.
    vector = Dseqrecord(nicked)
    vector.name = plasmid_id[:16]
    upstream = USER_enzyme(up)
    upstream.name = "PgpdA side"
    downstream = USER_enzyme(dw)
    downstream.name = "sgRNA side"

    # THE VERIFICATION IS THE LIGATION, and pydna's own assembler is what
    # performs it. Three defined overhangs -- 9 nt at each vector end and the
    # 8 nt inside the ribozyme between the amplicons -- so `sticky_end_sub_strings`
    # joins a pair only where the single strands are complementary over their
    # whole length, which is a better answer than a score.
    #
    # `sticky_end_sub_strings` AND NOT THE HOMOLOGY SEARCH. `common_sub_strings`,
    # which `simulate` uses for `gd-invivo`, looks for a shared stretch anywhere
    # in either molecule and, when this route was scoped, did not terminate in
    # 120 s on a vector this size. The sticky-end algorithm compares the two
    # overhangs and nothing else, so it costs 31 ms here. `limit=False` is what
    # makes it refuse a partial annealing, and `use_all_fragments` is what makes
    # a path that leaves a fragment out not a product.
    #
    # IT IS ALSO WHAT GIVES THE CONSTRUCT A FIGURE. `Dseqrecord.figure` reads
    # off `source`, which an `Assembly` sets and the `+` operator does not, so
    # going through the assembler is what puts a real figure in the response and
    # an `assemblies.txt` in the bundle rather than a dump of the sequence.
    products = Assembly(
        [vector, upstream, downstream],
        algorithm=sticky_end_sub_strings,
        limit=False,
        use_all_fragments=True,
    ).assemble_circular()
    if len(products) != 1:
        # Reachable: `nicked_vector_for` proves a plasmid cuts once and nicks,
        # not that the two overhangs it leaves are the pair CSN389 and CSN390
        # were made for, so a plasmid carrying the linker the other way round
        # gets this far and ligates to nothing.
        raise UnhonouredSetting(
            "plasmid_id",
            f"{plasmid_id!r} nicks, but its overhangs and the uracil tails of "
            f"the four primers give {len(products)} circular products instead "
            f"of one, so there is no cassette to build",
        )
    product = products[0]
    # Named, because `01_SUMMARY.txt` calls what goes to `05_constructs/` an
    # annotated map and pydna's own placeholders are `name`, `description` and
    # `id`. The description is worded as `plan` words an assembled construct's,
    # so the two routes' maps read alike; the name says which deposited plasmid
    # the cassette went into, which is the thing a tube gets labelled with.
    product.name = product.id = f"{plasmid_id}_{name}"
    product.description = f"gd-user {guide.locus_tag} guide {number}"
    return UserCassette(plasmid_id=plasmid_id, up=up, dw=dw, product=product)


def _user_result(cassette: UserCassette, nicked, *, name: str, offline: bool):
    """One cassette as the ``DesignResult`` a backend serves: measured, not scored.

    ``gd-invivo`` hands its caller what ``plan`` returned, so this hands it the
    same class and one route reads both -- a cloned plasmid that cannot be put
    on a wire or into a build folder is a design nobody can order.

    WHAT IS EMPTY IN IT IS THE STATEMENT, and the four empty fields are the
    four things nobody did here. ``spec`` is what ``plan`` was asked for;
    ``footprints`` is a search for an annealing region; ``junctions`` is a
    sweep of splits scored against bounds; ``ordered`` is dsDNA to have
    synthesised. The overhangs are Nt.BbvCI's and the USER junction's, the
    oligos are Nodvig 2015 S1 Table's, and nothing in either was chosen, so a
    number in any of those fields would be a diagnostic nobody computed. See
    :class:`UserCassette`, which is why this is built beside that class rather
    than inside it.

    WHAT IS FILLED IS MEASURED. A melting temperature is a property of a
    sequence whatever picked the sequence, and ``worklist_by_ta.csv`` has no
    annealing temperature without one, so the four oligos and the two reactions
    go through the same :mod:`.tm` and :mod:`.design` helpers ``plan`` calls, at
    the same conditions. The footprints are not a choice either: each is where
    that oligo anneals on :data:`USER_TEMPLATE` and is a constant of this
    module.

    PRIMER3 CANNOT READ A URACIL. primer3 2.4.0 answers ``...TTAAU...`` exactly
    as it answers ``...TTAAN...`` -- a structure for a molecule with a hole in
    it rather than for the one that gets ordered -- while pydna's Tm already
    answers the same for U as for T. So every engine here is handed the oligo
    with its uracil written as the thymine 2'-deoxyuridine is an analogue of,
    which is what makes the two engines describe one molecule;
    :func:`user_cassettes_for` says so in a note, and the ``sequence`` on every
    row is still the oligo as ordered, uracil included.

    ``feasible`` IS NOT A SECOND OPINION. ``DesignResult.feasible`` is "no
    blocking diagnostic", which with nothing scored would read True whatever
    the molecule did -- so the measurement is carried by the variant's
    :class:`~teemi.design.combinatorial.simulate.Verification` instead, and a
    product whose length the three pieces do not account for raises a
    diagnostic that makes ``feasible`` False. :attr:`UserCassette.feasible`
    reads the topology and agrees in practice, because ``looped`` raises rather
    than handing back an open molecule.
    """
    from pydna.dseqrecord import Dseqrecord

    from teemi.design.cloning import USER_enzyme
    from teemi.design.combinatorial.design import (
        Diagnostic,
        _pair_structures,
        oligo_structures,
    )
    from teemi.design.combinatorial.report import (
        DesignResult,
        PcrRecord,
        PrimerRecord,
        VariantPlan,
    )
    from teemi.design.combinatorial.simulate import Verification
    from teemi.design.combinatorial.tm import (
        CONDITIONS,
        PcrOligos,
        neb_pair_temperatures,
    )

    # part_id, direction, the oligo, and where it anneals on pFC334. The two
    # universal oligos are a 9 nt uracil tail on a 20 nt footprint, so theirs is
    # whatever lies 3' of the uracil; the other two carry the guide between head
    # and footprint and their uracil sits inside the head, so the same rule
    # would cut them in the wrong place and theirs is the named constant.
    # ``part_id`` is what `_user_primer_rows` already calls the two amplicons.
    oligos = (
        (
            "PgpdA side",
            "forward",
            cassette.up.forward_primer,
            USER_VECTOR_FWD.partition("U")[2],
        ),
        ("PgpdA side", "reverse", cassette.up.reverse_primer, USER_ARM_FOOTPRINT),
        ("sgRNA side", "forward", cassette.dw.forward_primer, USER_SPACER_FOOTPRINT),
        (
            "sgRNA side",
            "reverse",
            cassette.dw.reverse_primer,
            USER_VECTOR_RV.partition("U")[2],
        ),
    )
    # Handed to an engine and nowhere else; see the uracil paragraph above.
    as_dna = {
        str(primer.seq): str(primer.seq).replace("U", "T") for _, _, primer, _ in oligos
    }
    sides = (oligos[:2], oligos[2:])
    amplicons = (cassette.up, cassette.dw)
    reactions = tuple(
        PcrOligos(
            part_id=part_id,
            forward_oligo=as_dna[str(forward.seq)],
            reverse_oligo=as_dna[str(reverse.seq)],
            forward_footprint=forward_footprint,
            reverse_footprint=reverse_footprint,
        )
        for (
            (part_id, _, forward, forward_footprint),
            (_, _, reverse, reverse_footprint),
        ) in sides
    )
    temperatures, unreachable = neb_pair_temperatures(
        reactions, offline=offline, conditions=CONDITIONS
    )

    primers = []
    pcrs = []
    for reaction, (forward, reverse), amplicon in zip(reactions, sides, amplicons):
        temps = temperatures[reaction]
        for (part_id, direction, primer, footprint), footprint_tm, oligo_tm in (
            (forward, temps.footprint_tm_forward, temps.oligo_tm_forward),
            (reverse, temps.footprint_tm_reverse, temps.oligo_tm_reverse),
        ):
            sequence = str(primer.seq)
            primers.append(
                PrimerRecord(
                    id=primer.name,
                    part_id=part_id,
                    direction=direction,
                    sequence=sequence,
                    footprint=footprint,
                    footprint_tm=footprint_tm,
                    oligo_tm=oligo_tm,
                    structures=oligo_structures(as_dna[sequence], CONDITIONS),
                    # No spec, so no `Constraints` and no bounds: an empty
                    # `violations` says nothing was scored, where a tuple scored
                    # against teemi's defaults would say bounds were applied
                    # that nobody on this route chose.
                    violations=(),
                    # No `Objective`, so no price per base. The row's cost is
                    # the absence of one rather than zero DKK, which is why
                    # `build_summary` prints the bases and not the figure.
                    #
                    # The field is a `float`, so 0.0 is the only absence it can
                    # hold, and it is not absent everywhere: `primers.csv` and
                    # `analysis.csv` both carry a `price` column, so a reader of
                    # those two sheets is told four oligos cost nothing. What a
                    # user sees instead is ANNEAL's, which reprices every row
                    # from its own ladder before the sheet is drawn.
                    price=0.0,
                    number=len(primers) + 1,
                    uses=(primer.name,),
                    part_ids=(part_id,),
                    anneal_ta=temps.ta_from_footprints.celsius,
                )
            )
        pcrs.append(
            PcrRecord(
                part_id=reaction.part_id,
                forward_id=primers[-2].id,
                reverse_id=primers[-1].id,
                forward_label=primers[-2].label,
                reverse_label=primers[-1].label,
                # What comes out of the tube, before USER touches it.
                amplicon_bp=len(amplicon),
                temperatures=temps,
                structures=_pair_structures(
                    reaction.forward_oligo, reaction.reverse_oligo, CONDITIONS
                ),
                violations=(),
                homodimer_dg_worst=min(
                    primers[-2].structures.homodimer_dg,
                    primers[-1].structures.homodimer_dg,
                ),
                hairpin_folded_at_ta=max(
                    record.structures.folded_at(temps.ta_from_footprints.celsius)
                    for record in primers[-2:]
                ),
                hairpin_3prime_paired=any(
                    record.structures.hairpin_3prime_paired for record in primers[-2:]
                ),
                footprint_len_forward=len(reaction.forward_footprint),
                footprint_len_reverse=len(reaction.reverse_footprint),
                primer_len_forward=len(reaction.forward_oligo),
                primer_len_reverse=len(reaction.reverse_oligo),
            )
        )

    # THE CHECK IS ARITHMETIC ON THE PIECES, which is the only expectation this
    # route has that is not read off the product itself: three molecules of
    # known length joined at three overhangs of known length come to one
    # number, and the closed plasmid measures another. `looped` has already
    # refused every join that does not fit, so this is what is left to check --
    # that nothing was lost or doubled in the ones it accepted.
    pieces = (Dseqrecord(nicked), USER_enzyme(cassette.up), USER_enzyme(cassette.dw))
    overhangs = tuple(len(piece.seq.three_prime_end()[1]) for piece in pieces)
    expected = sum(len(piece) for piece in pieces) - sum(overhangs)
    observed = len(cassette.product)
    verification = Verification(
        verdict="verified" if observed == expected else "mismatch",
        message=(
            f"{name}: the nicked {cassette.plasmid_id} and the two USER-digested "
            f"amplicons are {', '.join(str(len(p)) for p in pieces)} bp joined at "
            f"{', '.join(str(n) for n in overhangs)} nt of overhang, so {expected} "
            f"bp closed, and the product measures {observed} bp"
        ),
        n_products=1,
        expected_bp=expected,
        observed_bp=observed,
    )
    return DesignResult(
        spec=None,
        diagnostics=tuple(
            Diagnostic(severity="warning", code="neb_unreachable", message=message)
            for message in unreachable
        )
        + (
            ()
            if verification.ok
            else (
                Diagnostic(
                    severity="error",
                    code=f"assembly_{verification.verdict}",
                    message=verification.message,
                    variant_id=name,
                ),
            )
        ),
        primers=tuple(primers),
        pcrs=tuple(pcrs),
        variants=(
            VariantPlan(
                number=1,
                id=name,
                # No positions to choose at and no part amplified from the
                # library: the two fragments ARE the parts, and the vector is
                # neither amplified nor synthesised.
                choices=(),
                fragment_ids=tuple(reaction.part_id for reaction in reactions),
                length_bp=observed,
                verification=verification,
                construct=cassette.product,
            ),
        ),
    )


def _user_primer_rows(cassette: UserCassette) -> list:
    """One cassette's four oligos as order-sheet rows.

    ``primer_dataframe``'s shape minus every column a USER primer has no answer
    for. ``part_id`` says which amplicon the oligo makes, as it does there, and
    ``primer_name`` carries the role rather than a number because two of the
    four are the same molecule in every design in the run.
    """
    return [
        {
            "part_id": part_id,
            "primer_name": primer.name,
            "direction": direction,
            "length_nt": len(primer.seq),
            "sequence(5'-3')": str(primer.seq),
        }
        for part_id, direction, primer in (
            ("PgpdA side", "fwd", cassette.up.forward_primer),
            ("PgpdA side", "rv", cassette.up.reverse_primer),
            ("sgRNA side", "fwd", cassette.dw.forward_primer),
            ("sgRNA side", "rv", cassette.dw.reverse_primer),
        )
    ]


def user_cassettes_for(
    document: Union[FlowDocument, Mapping],
    *,
    library: Mapping[str, str],
    maps: Optional[Mapping] = None,
    genome=None,
    cache_dir=None,
    offline: bool = True,
) -> Tuple[Tuple[DeletionPlan, ...], Tuple[str, ...]]:
    """A ``gd-user`` document -> one cloned plasmid per guide.

    :func:`deletion_specs`'s counterpart for the method that clones rather than
    assembles, and it returns finished molecules where that returns specs: there
    is no :class:`DesignSpec` in between because there is nothing for ``plan`` to
    design. Both answer with :class:`DeletionPlan`, so ``guide_dataframe``,
    ``deletion_primer_dataframe``, ``repairs_for`` and ``checking_primers_for``
    read a ``gd-user`` run exactly as they read a ``gd-invivo`` one.

    Parameters
    ----------
    library : Mapping[str, str]
        ``part_id`` to DNA, as :func:`deletion_specs` takes it, with FLOW's
        plasmid maps merged in: both the vector ``target.plasmid_id`` names and
        :data:`USER_TEMPLATE` are resolved through it.
    genome, cache_dir, offline
        As :func:`deletion_specs` takes them, and for the same three callees.

    Returns
    -------
    plans : tuple of DeletionPlan
        One per guide, in gene order then guide order, each with its
        :class:`UserCassette` in ``cassette`` and the ``DesignResult``
        :func:`_user_result` measured on it in ``result``, its gene's repair
        and its gene's checking pair.
    notes : tuple of str
        As :func:`deletion_specs` returns them, plus what this route honours
        differently from the planned one.

    Raises
    ------
    UnhonouredSetting
        If the document chose no plasmid, if the one it chose cannot be nicked
        (see :func:`nicked_vector_for`), or if its nuclease is not the one this
        cassette expresses.
    UnknownPart
        If :data:`USER_TEMPLATE` has no map in the library.

    Notes
    -----
    NO ``Method.cassette`` AND NO ``VECTOR_BY_METHOD`` ROW, which is why this is
    a function rather than two table entries. Three reasons, each measured
    rather than argued. The vector is per document: it is whichever of up to 20
    deposited plasmids the user picked, so one method has many. The junctions
    are 9, 8 and 9 nt where ``Junction.homology_length`` floors at 12, and they
    are not teemi's to choose anyway -- the enzyme fixes them. And two elements
    come from the guide rather than one: the protospacer, which ``GUIDE_SLOT``
    could stand for, and the hammerhead's 6 nt arm, which no entry in a list of
    part ids can express.
    """
    doc = (
        document
        if isinstance(document, FlowDocument)
        else FlowDocument.model_validate(document)
    )
    if doc.task != "gene-deletion":
        raise UnplannedTask(doc.task, doc.method)

    # REFUSED ON THE FIELD, NOT AT THE DOOR. FLOW's schema says of `plasmid_id`
    # that "Null is a real answer: the plasmid is chosen late and a document may
    # legitimately not carry one", so a document without one is a design in
    # progress rather than a malformed document -- the same state as a position
    # with no part chosen. Making the mirror require it would reject a document
    # FLOW's own schema accepts, and would report it as a bad field rather than
    # as an undecided one.
    plasmid_id = doc.target.plasmid_id
    if not plasmid_id:
        raise UnhonouredSetting(
            "plasmid_id",
            f"{doc.method!r} clones its cassette into a plasmid the user picks "
            "and this document carries none, so there is no vector to cut; the "
            "other deletion methods assemble their own and do not need one",
        )

    # The cassette expresses an SpCas9 sgRNA: its 3' primer's footprint is 28 nt
    # of the SpCas9 scaffold, copied off pFC334. Building it around a Cas12a
    # spacer would put a working Cas9 scaffold behind a guide that cannot use
    # it, and the product would close and verify, because what gets verified is
    # the molecule that was designed. This runs BEFORE `nicked_vector_for`, so
    # it is the live refusal every Cpf1 and MAD7 `gd-user` document gets today,
    # rather than one waiting for a map to land.
    if doc.target.nuclease != "Cas9":
        raise UnhonouredSetting(
            "nuclease",
            f"{doc.method!r} builds the Nodvig hammerhead-sgRNA-HDV cassette, "
            f"whose scaffold is SpCas9's, and this document asks for "
            f"{doc.target.nuclease!r}; a cassette for it is a different "
            "architecture and is not declared anywhere",
        )

    nicked = nicked_vector_for(plasmid_id, library=library, maps=maps)
    if USER_TEMPLATE not in library:
        raise UnknownPart(USER_TEMPLATE, f"method {doc.method!r} template")

    from pydna.dseqrecord import Dseqrecord

    # The deposited map where there is one, for the same reason the vector
    # takes one: pFC334 carries the RGR cassette's own parts, and pydna's `pcr`
    # keeps the features an amplicon spans, so the gpdA intron, the gRNA
    # scaffold and the HDV ribozyme reach the product labelled. The bare
    # sequence amplifies the same two molecules, unlabelled.
    template = Dseqrecord(
        (maps or {}).get(USER_TEMPLATE) or library[USER_TEMPLATE], circular=True
    )

    if genome is None and doc.target.route == "gene":
        genome = _genome_of(doc, cache_dir)

    guides, notes = guides_for(doc, library=library, genome=genome)

    # AND THE SPACER, which the nuclease field above cannot see. `diversify`
    # takes its guide out of the library by `site_ids` rather than from the
    # nuclease, so a document declaring Cas9 and naming a curated Cas12a or MAD7
    # protospacer walks straight past that check, and most of the ones FLOW
    # curates for those two are 21 to 23 nt. Length is the whole constraint:
    # whatever arrives is cloned in whole, and a plasmid carrying a 23 nt spacer
    # in front of a 28 nt SpCas9 scaffold closes, verifies and would be ordered.
    # The field named is the one the user would change, which is where the
    # spacer came from and not the nuclease they correctly declared.
    for guide in guides:
        if len(guide.spacer) != 20:
            raise UnhonouredSetting(
                "site_ids" if doc.target.route == "diversify" else "library_guides",
                f"guide {guide.source!r} is {len(guide.spacer)} nt and this "
                f"cassette's scaffold is SpCas9's, which completes a 20 nt "
                f"spacer; one of another length would be cloned in whole and "
                f"the product would close around it",
            )
    repairs, repair_notes = repairs_for(doc, genome=genome, cache_dir=cache_dir)
    checks, check_notes = checking_primers_for(
        doc, genome=genome, cache_dir=cache_dir, offline=offline
    )
    notes = tuple(notes) + tuple(repair_notes) + tuple(check_notes)
    repair_by_tag = {repair.locus_tag: repair for repair in repairs}
    check_by_tag = {check.locus_tag: check for check in checks}

    plans = []
    seen: Dict[str, int] = {}
    for guide in guides:
        seen[guide.locus_tag] = seen.get(guide.locus_tag, 0) + 1
        number = seen[guide.locus_tag]
        cassette = _user_cassette(guide, number, plasmid_id, nicked, template)
        plans.append(
            DeletionPlan(
                locus_tag=guide.locus_tag,
                guide=guide,
                repair=repair_by_tag.get(guide.locus_tag),
                checking=check_by_tag.get(guide.locus_tag),
                cassette=cassette,
                result=_user_result(
                    cassette,
                    nicked,
                    name=f"{guide.locus_tag}_{number}",
                    offline=offline,
                ),
            )
        )

    if not plans:
        notes = notes + ("no guide survived, so there is nothing to design",)
    else:
        notes = notes + (
            f"the cassette was cloned into {plasmid_id} from {USER_TEMPLATE} at "
            "the overhangs Nt.BbvCI leaves, so its three junctions are the "
            "enzyme's and carry no primer-design diagnostics: nothing was "
            "tuned, scored or searched for a footprint",
            # Said here because it is a property of the ANSWER rather than of
            # the design: somebody comparing a hairpin in this run against one
            # they computed themselves needs to know which molecule it was
            # measured on. See `_user_result` for the measurement.
            "primer3 reads a uracil as an unknown base, so the structure "
            "numbers were measured with each U written as the T that "
            "2'-deoxyuridine is an analogue of; the ordered sequences carry "
            "the uracil",
        )
    return tuple(plans), notes


def guide_dataframe(plans: Sequence[DeletionPlan]) -> pd.DataFrame:
    """One row per SELECTED guide: the spacers a deletion is to be built
    around, with what was known about each when it was picked.

    This is the sheet to read before ordering anything, and it is the only place
    the guides appear together: :func:`plan_deletion` returns one plan per
    guide, each carrying its own plasmid, so three genes with two guides each
    are six results and no overview.

    ``n`` numbers the guides WITHIN a gene, because that is what tells the
    plasmids apart -- gene A's second guide is a different plasmid from gene
    B's second, and neither is "guide 2" on its own.

    FOUR COLUMNS ARE EMPTY FOR A LIBRARY GUIDE, deliberately. ``PAM``,
    ``location_bp``, ``strand`` and ``off_targets`` are what scoring a spacer
    against this genome produces, and a published spacer was never scored here.
    An empty cell reads as not counted, which is true; a 0 under ``off_targets``
    would read as none found, which is a claim nobody made. ``source`` says
    which kind each row is.

    ``feasible`` is that guide's own plasmid, and is empty until
    :func:`plan_deletion` has filled the plans in: :func:`deletion_specs` stops
    before planning, so its rows say what was chosen and not what came of it.
    """
    rows = []
    seen: Dict[str, int] = {}
    for item in plans:
        seen[item.locus_tag] = seen.get(item.locus_tag, 0) + 1
        g = item.guide
        rows.append({
            "locus_tag": item.locus_tag,
            "n": seen[item.locus_tag],
            "spacer": g.spacer,
            "length_nt": len(g.spacer),
            "PAM": g.pam,
            # The sign is the readable half of a strand and the one a bench
            # scientist checks; 1/-1 is teemi's internal spelling of it.
            "strand": None if g.strand is None else ("+" if g.strand > 0 else "-"),
            "location_bp": g.location,
            # Guide.gc is a FRACTION, which is how the filter bounds are
            # written. A sheet of spacers is read in percent.
            "GC (%)": round(g.gc * 100, 1),
            "off_targets": g.off_target_count,
            "source": g.source,
            "feasible": None if item.result is None else item.result.feasible,
        })
    frame = pd.DataFrame(rows, columns=[
        "locus_tag", "n", "spacer", "length_nt", "PAM", "strand", "location_bp",
        "GC (%)", "off_targets", "source", "feasible"])
    # NULLABLE INTEGERS, or one library guide turns both columns to float and
    # the sheet reads `28.0` and `0.0` for a base position and a count of
    # off-targets. Int64 keeps the integers integers and the empty cells empty.
    return frame.astype({"location_bp": "Int64", "off_targets": "Int64"})


def deletion_primer_dataframe(plans: Sequence[DeletionPlan]) -> pd.DataFrame:
    """The WHOLE RUN's order sheet: one row per distinct oligo across every
    plasmid, not one sheet per plasmid.

    A deletion run builds the same cassette around a different spacer each
    time, so the plasmids share all but two of their primers -- the pair whose
    tails carry the guide. Printed per plasmid that is the same eight oligos
    over and over, and the two that differ are buried among them. Printed once,
    with ``plasmids`` saying how many use each, the sheet is the order: the
    shared stock at the top, bought once, and the guide-specific pairs under it.

    ``used_by`` names the plasmids as ``<locus tag> guide <n>``, the same ``n``
    :func:`guide_dataframe` numbers them by.

    Rows are ordered by how many plasmids share them, most first, so the
    reusable oligos lead and the per-guide pairs follow. Within a count they
    keep the order they were designed in.

    A plan with no result contributes nothing: there are no primers until it is
    planned.

    A ``gd-user`` run prints four oligos a guide rather than ten, and the two
    that face the vector are the same two in every design, so its sheet is two
    universal rows over a pair per guide. It carries no Tm, no fold and no
    footprint columns: this is the sheet an ORDER is placed from, and what a
    reaction is set up from is the design's own, where :func:`_user_result`
    measures all three. None of these primers was designed -- see
    :class:`UserCassette` -- so the columns a design sweep fills are absent
    there too.
    """
    from teemi.design.combinatorial.report import primer_dataframe

    sequence = "sequence(5'-3')"
    rows: Dict[str, dict] = {}
    users: Dict[str, list] = {}
    seen: Dict[str, int] = {}
    for item in plans:
        seen[item.locus_tag] = seen.get(item.locus_tag, 0) + 1
        label = f"{item.locus_tag} guide {seen[item.locus_tag]}"
        if item.result is None:
            continue
        if item.cassette is not None:
            records = _user_primer_rows(item.cassette)
        else:
            records = primer_dataframe(item.result).to_dict("records")
        for row in records:
            oligo = row[sequence]
            if oligo not in rows:
                rows[oligo] = row
                users[oligo] = []
            if label not in users[oligo]:
                users[oligo].append(label)

    # The per-design columns that do not survive the merge: `primer` and
    # `primer_id` name an oligo WITHIN one design, and `n_uses` counts the
    # junctions it serves in that design. Across the run the honest counts are
    # the two added below.
    drop = {"primer", "primer_id", "n_uses"}
    out = []
    for oligo, row in rows.items():
        kept = {k: v for k, v in row.items() if k not in drop}
        kept["plasmids"] = len(users[oligo])
        kept["used_by"] = ", ".join(users[oligo])
        out.append(kept)
    frame = pd.DataFrame(out)
    if frame.empty:
        return frame
    columns = [c for c in frame.columns if c not in ("plasmids", "used_by")]
    frame = frame[["plasmids", "used_by"] + columns]
    return frame.sort_values(
        "plasmids", ascending=False, kind="stable"
    ).reset_index(drop=True)


def plan_deletion(
    document: Union[FlowDocument, Mapping],
    *,
    library: Mapping[str, str],
    maps: Optional[Mapping] = None,
    genome=None,
    cache_dir=None,
    policy: Optional[Mapping] = None,
    **plan_kwargs,
) -> Tuple[Tuple[DeletionPlan, ...], Tuple[str, ...]]:
    """:func:`deletion_specs`, then :func:`~teemi.design.combinatorial.report.plan`
    on each one.

    Returns the same plans with ``result`` filled in. ``plan_kwargs`` go straight
    to ``plan``, so ``offline`` and ``include_designs`` work as they do there.

    ONE DOOR FOR BOTH ROUTES, because a caller holds a document rather than a
    method: ``gd-user`` goes to :func:`user_cassettes_for`, which builds its
    molecules outright and never reaches ``plan``. Of what that route is handed
    only ``offline`` means anything -- ``include_designs`` asks for records a
    planner writes, and ``policy`` carries the bounds a planner is scored
    against, so neither has anything to act on where there is no planner.
    """
    from teemi.design.combinatorial.report import plan
    from teemi.design.combinatorial.sources import SourceResolver

    doc = (
        document
        if isinstance(document, FlowDocument)
        else FlowDocument.model_validate(document)
    )
    if doc.method == "gd-user":
        return user_cassettes_for(
            doc,
            library=library,
            maps=maps,
            genome=genome,
            cache_dir=cache_dir,
            offline=plan_kwargs.get("offline", True),
        )

    plans, notes = deletion_specs(
        doc,
        library=library,
        genome=genome,
        cache_dir=cache_dir,
        policy=policy,
        offline=plan_kwargs.get("offline", True),
    )
    resolver = SourceResolver()
    return (
        tuple(
            found._replace(result=plan(found.spec, sources=resolver, **plan_kwargs))
            for found in plans
        ),
        notes,
    )


def checking_primers_for(
    document: Union[FlowDocument, Mapping],
    *,
    genome=None,
    cache_dir=None,
    offline: bool = True,
) -> Tuple[Tuple[CheckingPair, ...], Tuple[str, ...]]:
    """A gene deletion document -> the primer pairs that read the edit.

    "Primers for reading the edit afterwards, which is a separate design from
    the one that makes it", as the schema puts it -- so this is its own function
    and its own Tm, and nothing here goes near the cassette.

    ONE PAIR PER GENE, like the repair and unlike the guides: a colony check
    asks whether the gene is gone, which is one question however many guides
    were aimed at it.

    Parameters
    ----------
    document : FlowDocument or Mapping
        A gene deletion document. ``target.checking_primers.on`` decides whether
        anything is designed at all.
    genome : Dseqrecord, optional
        Fetched from the document's accession when a gene route needs one and
        none was given.
    offline : bool
        True keeps the Tm local; False reports and designs against NEB's model,
        which is what streptocad does by default.

    Returns
    -------
    pairs : tuple of CheckingPair
        One per gene, in the document's order.
    notes : tuple of str
        Why a pair is missing, and anything that was honoured differently from
        the way it was asked.

    Notes
    -----
    ``flanking_bp`` and ``target_tm_c`` are both optional in the schema, and
    their defaults here are streptocad's own 500 and 65 rather than anything
    derived from the assembly settings. FLOW's own card says the same in as many
    words: the Tm "does NOT match the 60 C in Assembly parameters -- those are
    the assembly PCRs and these are the colony checks".
    """
    from teemi.design.gibson_cloning import checking_primers
    from teemi.design.combinatorial.tm import local_tm
    from teemi.build.PCR import primer_tm_neb

    doc = (
        document
        if isinstance(document, FlowDocument)
        else FlowDocument.model_validate(document)
    )
    if doc.task != "gene-deletion":
        raise UnplannedTask(doc.task, doc.method)

    target = doc.target
    # Absent and off are different states, and the schema allows both: FLOW's
    # own serialiser always sends the block, so an absent one means the document
    # was written by something else and never considered the question.
    if target.checking_primers is None:
        return (), ("the document carries no checking_primers block, so none "
                    "were designed",)
    if not target.checking_primers.on:
        return (), ("checking primers are off, so none were designed",)
    if target.route == "diversify":
        return (), (
            "route 'diversify' deletes nothing, so there is no length change "
            "for a checking primer to read",
        )

    tags = [gene.locus_tag for gene in target.genes]
    if not tags:
        return (), ()

    if genome is None:
        genome = _genome_of(doc, cache_dir)

    def celsius(seq):
        return local_tm(str(seq)).celsius

    settings = target.checking_primers
    pairs = checking_primers(
        genome,
        tags,
        flanking_region=settings.flanking_bp if settings.flanking_bp else 500,
        target_tm=int(settings.target_tm_c if settings.target_tm_c else 65),
        primer_calc_function=celsius if offline else primer_tm_neb,
    )

    notes = []
    by_tag = {pair["name"]: pair for pair in pairs}
    for tag in tags:
        if tag not in by_tag:
            notes.append(
                f"gene {tag!r} has no CDS in the genome, so it has no checking "
                "primers; the locus tag may be from another assembly"
            )
    for pair in pairs:
        if pair["clamped"]:
            notes.append(
                f"gene {pair['name']!r} sits nearer a contig end than the "
                f"flank asked for, so its checking product is "
                f"{pair['product_bp']} bp rather than the full span"
            )

    return (
        tuple(
            CheckingPair(
                locus_tag=pair["name"],
                forward=str(pair["forward_primer"].seq),
                reverse=str(pair["reverse_primer"].seq),
                forward_name=pair["forward_primer"].name,
                reverse_name=pair["reverse_primer"].name,
                tm_forward=pair["tm_forward"],
                tm_reverse=pair["tm_reverse"],
                start=pair["start"],
                end=pair["end"],
                product_bp=pair["product_bp"],
                deleted_product_bp=pair["deleted_product_bp"],
            )
            # The document's order, not the genome's: the genes come back in
            # feature order and a reader matching them against the card needs
            # the order the card has.
            for tag in tags
            if (pair := by_tag.get(tag)) is not None
        ),
        tuple(notes),
    )
