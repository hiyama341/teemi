#!/usr/bin/env python
# MIT License
# Copyright (c) 2024, Technical University of Denmark (DTU)

"""FLOW's design document as the input boundary.

The schema is the authority and :class:`FlowDocument` is a mirror of it, so the
mirror is cross-checked against it here rather than trusted: for every case
below, both have to agree on accept or reject.  Drift between them would
otherwise be invisible until a real document was refused or, worse, accepted.

The fixtures are the suite's own copies.  ``notebooks/specs/`` holds the ones
the notebooks iterate on and is gitignored, so a test reading those would break
on an unrelated edit and would not run at all in a fresh clone.
"""

from __future__ import annotations

import copy
import json
from pathlib import Path

import pandas as pd
import pytest
from pydantic import ValidationError

import teemi.design.combinatorial as cb
from teemi.design.combinatorial.flow import (
    ADDGENE_BY_PLASMID,
    GUIDE_SLOT,
    CASSETTE_BLOCKED_BY_METHOD,
    CASSETTE_BY_METHOD,
    TOPOLOGY_BY_METHOD,
    VECTOR_BY_METHOD,
    TRANSLATED_TYPES,
    USER_ARM_FOOTPRINT,
    USER_ARM_HEAD,
    USER_SPACER_FOOTPRINT,
    USER_SPACER_HEAD,
    USER_TEMPLATE,
    USER_VECTOR_FWD,
    USER_VECTOR_RV,
    FlowDocument,
    UndecidedPosition,
    UnhonouredSetting,
    UnknownPart,
    UnplannedTask,
    UserCassette,
    checking_primers_for,
    deletion_primer_dataframe,
    deletion_specs,
    from_flow,
    guide_dataframe,
    guides_for,
    nicked_vector_for,
    plan_deletion,
    plan_flow,
    repairs_for,
)

from tests.combinatorial_netguard import no_network  # noqa: F401

FIXTURES = Path(__file__).resolve().parents[1] / "tests" / "files_for_testing"
SCHEMA = FIXTURES / "flow_heterologous_expression.schema.json"
DELETION_SCHEMA = FIXTURES / "flow_gene_deletion.schema.json"
DELETION = FIXTURES / "flow_example_gene_deletion.json"
PLASMID = FIXTURES / "flow_example_invivo_plasmid.json"
INTEGRATION = FIXTURES / "flow_example_genomic_integration.json"
ROCI = FIXTURES / "flow_example_roci.json"
PARTS = FIXTURES / "flow_parts_used.json"


def document(path: Path) -> dict:
    return json.loads(path.read_text())


@pytest.fixture(scope="module")
def library() -> dict:
    saved = json.loads(PARTS.read_text())["parts"]
    return {part_id: row["sequence"] for part_id, row in saved.items()}


# --------------------------------------------------------------------------- #
# The mirror against the schema
# --------------------------------------------------------------------------- #


def _first_library_source(raw: dict) -> dict:
    """The first ``library`` source in the document, wherever it sits.

    The documents differ in shape -- the plasmid's first position carries
    ``variants`` while the integration's and RoCi's carry ``source`` -- so a
    mutation that wants a library source has to go looking for one.
    """
    for slot in raw["construct"]:
        if isinstance(slot.get("source"), dict):
            return slot["source"]
        for variant in slot.get("variants") or ():
            if isinstance(variant.get("source"), dict):
                return variant["source"]
    raise AssertionError("no library source in this document")


#: ``(label, mutation)``.  ``None`` means the document unchanged.
CASES = [
    ("unchanged", None),
    (
        "both source and variants",
        lambda d: d["construct"][0].update(
            {"variants": [{"id": "v1", "source": {"type": "library", "part_id": "X"}}]}
        ),
    ),
    ("topology against method", lambda d: d.update({"topology": "circular"})),
    ("unknown top-level key", lambda d: d.update({"surprise": 1})),
    ("unknown part key", lambda d: d["construct"][0].update({"surprise": 1})),
    (
        "part type not in the vocabulary",
        lambda d: d["construct"][0].update({"type": "not_a_type"}),
    ),
    (
        "malformed accession",
        lambda d: d["organism"]["genome"].update({"accession": "nope"}),
    ),
    ("organism not in the list", lambda d: d.update({"organism": {"key": "e-coli"}})),
    (
        "part_id with a hyphen",
        lambda d: _first_library_source(d).update({"part_id": "NOT-ALLOWED"}),
    ),
    ("empty construct", lambda d: d.update({"construct": []})),
    (
        "empty variants list",
        lambda d: d["construct"][0].update({"source": None, "variants": []}),
    ),
    (
        "inline without a format",
        lambda d: d["construct"][0].update(
            {"source": {"type": "inline", "sequence": "ACGT"}}
        ),
    ),
    ("wrong schema version", lambda d: d.update({"flow_schema_version": "2.0"})),
    ("missing task", lambda d: d.pop("task")),
    ("design_count of zero", lambda d: d.update({"design_count": 0})),
    (
        "primer_conc_um of zero",
        lambda d: d.setdefault("assembly", {}).update({"primer_conc_um": 0}),
    ),
    (
        "oligo type not in the vocabulary",
        lambda d: d.update({"oligos": [{"id": "o1", "type": "not_an_oligo"}]}),
    ),
]


def mutated(path: Path, mutate) -> dict:
    raw = copy.deepcopy(document(path))
    if mutate is not None:
        mutate(raw)
    return raw


def accepted_by_mirror(raw: dict) -> bool:
    try:
        FlowDocument.model_validate(raw)
    except ValidationError:
        return False
    return True


def accepted_by_schema(raw: dict) -> bool:
    jsonschema = pytest.importorskip("jsonschema")
    validator = jsonschema.Draft202012Validator(json.loads(SCHEMA.read_text()))
    return not list(validator.iter_errors(raw))


def accepted_by_deletion_schema(raw: dict) -> bool:
    """The deletion schema, with the expression schema it refers to registered.

    FLOW's deletion schema takes ``organism`` and ``assembly_settings`` from the
    expression one by ``$ref`` to its ``$id``, which is how the two stay one
    definition rather than two that drift.  So validating it needs both files,
    and the registry is where the second one is handed over.  Copying the
    referenced blocks into this fixture instead would make it a thing somebody
    has to maintain, which is the drift it exists to catch.
    """
    jsonschema = pytest.importorskip("jsonschema")
    referencing = pytest.importorskip("referencing")
    from referencing.jsonschema import DRAFT202012

    expression = json.loads(SCHEMA.read_text())
    registry = referencing.Registry().with_resource(
        expression["$id"], DRAFT202012.create_resource(expression)
    )
    validator = jsonschema.Draft202012Validator(
        json.loads(DELETION_SCHEMA.read_text()), registry=registry
    )
    return not list(validator.iter_errors(raw))


#: The deletion document's own mutations.  Separate from ``CASES`` because
#: almost none of them has a counterpart: a deletion has no construct, no
#: positions, no oligos and no topology, so the rules worth bending are the ones
#: around the target.
DELETION_CASES = [
    ("unchanged", None),
    ("the other task's method", lambda d: d.update({"method": "he-roci"})),
    ("a construct as well", lambda d: d.update({"construct": []})),
    ("no target", lambda d: d.pop("target")),
    ("no route", lambda d: d["target"].pop("route")),
    ("a nuclease nobody has", lambda d: d["target"].update({"nuclease": "Cas3"})),
    ("no repair", lambda d: d["target"].pop("repair")),
    (
        "a repair kind that is not one",
        lambda d: d["target"]["repair"].update({"kind": "hope"}),
    ),
    ("no guide filter", lambda d: d["target"].pop("guide_filter")),
    (
        "a GC bound above one",
        lambda d: d["target"]["guide_filter"].update({"gc_upper": 1.5}),
    ),
    (
        "a window fraction above one",
        lambda d: d["target"]["guide_window"].update({"to": 2}),
    ),
    (
        "upstream_bp below zero",
        lambda d: d["target"]["guide_window"].update({"upstream_bp": -1}),
    ),
    ("sgrna_count of zero", lambda d: d["target"]["genes"][0].update({"sgrna_count": 0})),
    ("an empty locus tag", lambda d: d["target"]["genes"][0].update({"locus_tag": ""})),
    (
        "checking primers with no on",
        lambda d: d["target"]["checking_primers"].pop("on"),
    ),
    ("a key the target does not define", lambda d: d["target"].update({"extra": 1})),
]


@pytest.mark.parametrize("label,mutate", DELETION_CASES, ids=[c[0] for c in DELETION_CASES])
def test_the_deletion_mirror_and_its_schema_agree(label, mutate):
    """Neither may accept what the other rejects, the deletion half."""
    raw = mutated(DELETION, mutate)
    by_schema = accepted_by_deletion_schema(raw)
    by_mirror = accepted_by_mirror(raw)
    assert by_mirror == by_schema, (
        f"{label}: schema {'accepts' if by_schema else 'rejects'} but the "
        f"mirror {'accepts' if by_mirror else 'rejects'}"
    )


def test_a_deletion_document_parses_whole():
    """FLOW's own worked example, unmodified."""
    doc = FlowDocument.model_validate(document(DELETION))
    assert doc.task == "gene-deletion"
    assert doc.positions is None
    assert [gene.locus_tag for gene in doc.target.genes] == ["ANIA_06635", "ANIA_08209"]
    assert doc.target.genes[1].library_guides == ("PS_ROCI_wA_2gRNA",)
    # ``from`` is a keyword, so the attribute is ``start`` and the wire name is
    # what the document actually carries.
    assert (doc.target.guide_window.start, doc.target.guide_window.to) == (0.0, 1.0)


def test_a_deletion_has_no_topology_to_resolve():
    """``resolved_topology`` answers for a molecule, and a deletion assembles
    no single one, so it raises rather than inventing ``circular``."""
    doc = FlowDocument.model_validate(document(DELETION))
    with pytest.raises(ValueError, match="no topology"):
        doc.resolved_topology


def test_a_deletion_validates_and_then_refuses_to_be_designed(library):
    """The two halves of the contract moved apart on purpose: this version can
    read a deletion and has no planner for one, and says which by name."""
    with pytest.raises(UnplannedTask) as refused:
        from_flow(document(DELETION), library=library)
    assert refused.value.task == "gene-deletion"
    assert refused.value.method == "gd-user"


@pytest.mark.parametrize(
    "path", [PLASMID, INTEGRATION, ROCI], ids=["plasmid", "integration", "roci"]
)
@pytest.mark.parametrize("label,mutate", CASES, ids=[c[0] for c in CASES])
def test_the_mirror_and_the_schema_agree(path, label, mutate):
    """Neither may accept what the other rejects."""
    raw = mutated(path, mutate)
    by_schema = accepted_by_schema(raw)
    by_mirror = accepted_by_mirror(raw)
    assert by_mirror == by_schema, (
        f"{label}: schema {'accepts' if by_schema else 'rejects'} but the "
        f"mirror {'accepts' if by_mirror else 'rejects'}"
    )


def test_every_real_document_parses():
    """The point of the whole exercise: FLOW's own files, unmodified."""
    for path, positions, oligos in (
        (PLASMID, 6, 1),
        (INTEGRATION, 8, 0),
        (ROCI, 2, 0),
    ):
        doc = FlowDocument.model_validate(document(path))
        assert len(doc.positions) == positions
        assert len(doc.oligos) == oligos
        assert doc.resolved_topology == TOPOLOGY_BY_METHOD[doc.method]


def test_the_wire_name_is_construct_and_the_attribute_is_positions():
    """``construct`` shadows a pydantic member, so the attribute is renamed.

    Both names have to validate, or a document could only be read by going
    through the alias and the mirror would stop being a mirror.
    """
    raw = document(INTEGRATION)
    assert "construct" in raw and "positions" not in raw
    by_wire = FlowDocument.model_validate(raw)
    by_name = FlowDocument.model_validate(
        {
            **{k: v for k, v in raw.items() if k != "construct"},
            "positions": raw["construct"],
        }
    )
    assert by_wire == by_name


def test_topology_is_derived_when_the_document_leaves_it_out():
    """It is not a required field, so it is resolved rather than guessed later."""
    raw = document(INTEGRATION)
    raw.pop("topology")
    assert FlowDocument.model_validate(raw).resolved_topology == "linear"
    raw = document(PLASMID)
    raw.pop("topology")
    assert FlowDocument.model_validate(raw).resolved_topology == "circular"


# --------------------------------------------------------------------------- #
# Document plus policy -> spec
# --------------------------------------------------------------------------- #


def test_the_document_supplies_the_design_and_policy_the_bounds(library):
    """The division of labour the schema itself sets out.

    It carries no primer-design policy, no reaction conditions and no objective
    weights; those belong to the backend's spec, which defaults every one.  So
    a document with no policy at all still makes a complete spec.
    """
    gene = library["FP_MRFP1"]
    spec, _ = from_flow(document(INTEGRATION), library=library, fill={"pos4": gene})

    # From the document.
    assert spec.design.topology == "linear"
    assert spec.primer_design.junction.homology_length == 40
    assert spec.primer_design.target_tm == 65
    assert spec.primer_design.footprint_len_min == 15
    assert [p.id for p in spec.positions][:2] == ["pos1", "pos2"]

    # Defaulted by the backend, because FLOW never sends them.
    assert spec.constraints.homodimer_dg_min == -9.0
    assert spec.constraints.primer_len_max == 60
    assert spec.objective.price_per_base > 0

    # And overridable as policy.
    tightened, _ = from_flow(
        document(INTEGRATION),
        library=library,
        policy={"constraints": {"primer_len_max": 90}},
        fill={"pos4": gene},
    )
    assert tightened.constraints.primer_len_max == 90


def test_tune_overhangs_comes_across_under_its_own_name(library):
    gene = library["FP_MRFP1"]
    plasmid, _ = from_flow(document(PLASMID), library=library, fill={"pos3": gene})
    assert plasmid.primer_design.junction.tune_overhangs is True

    integration, _ = from_flow(
        document(INTEGRATION), library=library, fill={"pos4": gene}
    )
    assert integration.primer_design.junction.tune_overhangs is False


def test_every_slot_flag_survives_the_translation(library):
    gene = library["FP_MRFP1"]
    spec, _ = from_flow(document(INTEGRATION), library=library, fill={"pos4": gene})
    by_id = {p.id: p for p in spec.positions}
    assert by_id["pos3"].in_tail is True
    assert by_id["pos5"].drop_start is True and by_id["pos5"].drop_stop is True
    assert by_id["pos6"].drop_start is True
    assert by_id["pos7"].no_tail_rev is True
    assert by_id["pos8"].reverse is True
    assert by_id["pos1"].reverse is False


def test_a_position_with_no_choice_yet_is_named_not_guessed(library):
    """FLOW allows it; there is simply nothing to design against it."""
    with pytest.raises(UndecidedPosition) as caught:
        from_flow(document(INTEGRATION), library=library)
    assert caught.value.position_id == "pos4"
    assert "fill=" in str(caught.value)


def test_a_retired_part_id_fails_loudly(library):
    """FLOW's own schema warns that its lookup returns undefined silently."""
    raw = document(INTEGRATION)
    raw["construct"][0]["source"]["part_id"] = "PRO_RETIRED_LONG_AGO"
    with pytest.raises(UnknownPart) as caught:
        from_flow(raw, library=library, fill={"pos4": library["FP_MRFP1"]})
    assert caught.value.part_id == "PRO_RETIRED_LONG_AGO"
    assert "library_version" in str(caught.value)


def test_a_drop_flag_on_an_untranslated_type_is_reported(library):
    """A note, not an error: it is not wrong to send, but nothing comes of it."""
    raw = document(INTEGRATION)
    assert raw["construct"][1]["type"] == "promoter"
    assert raw["construct"][1]["type"] not in TRANSLATED_TYPES
    raw["construct"][1]["drop_start"] = True
    _, notes = from_flow(raw, library=library, fill={"pos4": library["FP_MRFP1"]})
    assert any("not" in n and "translated" in n for n in notes), notes


def test_the_oligos_are_reported_as_not_assembled(library):
    """They sit alongside the construct, so they are not in the plan."""
    _, notes = from_flow(
        document(PLASMID), library=library, fill={"pos3": library["FP_MRFP1"]}
    )
    assert any("not assembled" in n and "o1" in n for n in notes), notes


def test_an_inline_source_is_parsed_from_the_file_text(library):
    """FLOW sends the uploaded file's text, not bare DNA."""
    raw = document(PLASMID)
    inline = raw["construct"][2]["source"]
    assert inline["type"] == "inline" and inline["format"] == "genbank"
    spec, _ = from_flow(raw, library=library)
    sequence = spec.positions[2].parts[0].source.sequence
    assert sequence == "ATGAGCAAAGGTGAAGAATTG"


def test_an_uploaded_part_keeps_its_own_id(library):
    """The record's id is what the user knows the part by, and it is what
    the primer and PCR tables should print, not the browser's position id."""
    raw = document(PLASMID)
    raw["construct"][2]["source"] = {
        "type": "inline",
        "sequence": ">KP2612_004875 hypothetical protein\nATGAGCAAAGGTGAAGAATTG\n",
        "format": "fasta",
    }
    spec, notes = from_flow(raw, library=library)
    assert spec.positions[2].parts[0].id == "KP2612_004875"
    assert not any("KP2612_004875" in n for n in notes), notes


@pytest.mark.parametrize(
    "header, why",
    [
        ("sp|P12345|GENE", "cannot be a part id"),
        ("my__gene", "cannot be a part id"),
        ("TER_ANID_TEF1", "already names another part"),
    ],
)
def test_an_uploaded_id_a_part_cannot_carry_falls_back_and_says_so(
    library, header, why
):
    raw = document(PLASMID)
    raw["construct"][2]["source"] = {
        "type": "inline",
        "sequence": f">{header}\nATGAGCAAAGGTGAAGAATTG\n",
        "format": "fasta",
    }
    spec, notes = from_flow(raw, library=library)
    slot = raw["construct"][2]["id"]
    assert spec.positions[2].parts[0].id == f"{slot}_part"
    assert any(header in n and why in n for n in notes), notes


# --------------------------------------------------------------------------- #
# End to end
# --------------------------------------------------------------------------- #


def test_plan_flow_designs_a_real_document(library):
    result, notes = plan_flow(
        document(INTEGRATION),
        library=library,
        policy={"constraints": {"primer_len_max": 90}},
        fill={"pos4": library["FP_MRFP1"]},
        offline=True,
        include_designs=True,
    )
    assert result.spec is not None
    assert len(result.variants) == 1
    variant = result.variants[0]
    assert variant.verification.verdict == "verified"

    # pos3 is in_tail at 6 bp, so it is in the construct but not amplified.
    assert "KOZ_SC_TIS8" not in variant.fragment_ids
    assert "KOZ_SC_TIS8" in variant.id
    assert len(result.pcrs) == len(variant.fragment_ids)

    # The no_tail_rev position's junction cannot go through pydna.
    built_by = {j.designed_by for j in result.junctions}
    assert built_by == {"pydna", "forced"}

    json.dumps(result.to_dict())
    assert result.designs and len(result.designs[0].construct) == variant.length_bp


# --------------------------------------------------------------------------- #
# Multi-copy integration: a whole backbone and a gene, closing on itself
# --------------------------------------------------------------------------- #


def test_roci_is_two_pcrs_and_a_closed_circle(library):
    """The route the method exists for, end to end.

    A RoCi document is two positions -- a preformed circle with its reporter
    cut out, and the gene that goes where the reporter was -- so it is the
    smallest design that has to close on itself.  The topology is what makes it
    work: on a linear design the first fragment's forward primer and the last
    one's reverse primer carry no tail, which here would leave the arm's outer
    ends with no homology to anneal to.  Circular tails all four, and the
    second junction runs the gene back onto the arm.
    """
    result, _ = plan_flow(
        document(ROCI),
        library=library,
        fill={"pos2": library["FP_MRFP1"]},
        offline=True,
    )
    assert result.spec.design.topology == "circular"
    assert len(result.pcrs) == 2
    assert len(result.primers) == 4
    assert len(result.junctions) == 2

    arm, gene = "BB_ROCI_PDIV089", "pos2.filled"
    ends = {(j.upstream_id, j.downstream_id) for j in result.junctions}
    assert ends == {(arm, gene), (gene, arm)}, (
        "one junction runs the arm into the gene and the other runs the gene "
        "back onto the arm, which is the overlap that closes the circle"
    )

    variant = result.variants[0]
    assert variant.verification.verdict == "verified"
    assert variant.length_bp > 7000


# --------------------------------------------------------------------------- #
# A combinatorial position whose variants carry no sequences
# --------------------------------------------------------------------------- #


CDS_LIBRARY = FIXTURES / "flow_example_cds_library.json"

#: Four real coding sequences, standing in for four genes of the user's own.
GENE_PARTS = ("FP_GP_EGFP", "FP_MCITRINE", "FP_MRFP1", "MRK_GP_KANMX")


@pytest.fixture()
def genes(library) -> dict:
    return {
        f"gene/gene-{n}": library[part] for n, part in enumerate(GENE_PARTS, start=1)
    }


def test_fill_can_target_one_variant_rather_than_a_whole_position(library, genes):
    """A library of four genes needs four sequences at one position.

    Keyed by position alone, ``fill`` can only replace the whole slot with a
    single part, which would collapse the library to one member.  The key is
    the ``position/variant`` form :class:`UndecidedPosition` names.
    """
    spec, notes = from_flow(sourceless_genes(), library=library, fill=genes)

    gene_slot = next(p for p in spec.positions if p.id == "gene")
    assert len(gene_slot.parts) == 4
    assert [p.id for p in gene_slot.parts] == [f"gene.gene-{n}" for n in (1, 2, 3, 4)]
    assert {p.source.sequence for p in gene_slot.parts} == {
        library[part] for part in GENE_PARTS
    }
    assert spec.n_variants == 4 == document(CDS_LIBRARY)["design_count"]
    assert sum("stood in" in n for n in notes) == 4


def sourceless_genes() -> dict:
    """The CDS-library document with its four sequences taken back out.

    Built here rather than kept as a second fixture: it is the same document in
    the state FLOW saves it in before any gene has been chosen, and deriving it
    cannot drift from the real one.
    """
    raw = document(CDS_LIBRARY)
    for slot in raw["construct"]:
        if slot["id"] == "gene":
            for variant in slot["variants"]:
                variant.pop("source", None)
    return raw


def test_a_variant_with_no_sequence_and_no_fill_is_named(library):
    """Named by position AND variant, so it says which of the four is missing."""
    partial = {f"gene/gene-{n}": library["FP_MRFP1"] for n in (1, 2, 3)}
    with pytest.raises(UndecidedPosition) as caught:
        from_flow(sourceless_genes(), library=library, fill=partial)
    assert caught.value.position_id == "gene/gene-4"

    # And with nothing supplied at all, the first one is named.
    with pytest.raises(UndecidedPosition) as caught:
        from_flow(sourceless_genes(), library=library)
    assert caught.value.position_id == "gene/gene-1"


def test_a_fill_key_that_matches_nothing_is_refused(library, genes):
    """A typo would otherwise leave the real slot undecided and say nothing."""
    with pytest.raises(KeyError, match="not a position"):
        from_flow(
            document(CDS_LIBRARY),
            library=library,
            fill={**genes, "gene/gene-5": library["FP_MRFP1"]},
        )
    with pytest.raises(KeyError, match="not a position"):
        from_flow(
            document(CDS_LIBRARY),
            library=library,
            fill={**genes, "promotor": library["FP_MRFP1"]},
        )


def test_no_tail_on_the_backbone_shares_one_primer_across_the_library(library, genes):
    """The point of this document, and the thing worth asserting about it.

    ``no_tail_rev`` on the promoter and ``no_tail_fwd`` on the terminator leave
    those two primers as bare footprints with no gene-specific tail, so one
    molecule serves every member and adding a fifth gene does not change them.
    """
    # The document supplies its own four sequences, so nothing is stood in.
    result, notes = plan_flow(
        document(CDS_LIBRARY),
        library=library,
        policy={"constraints": {"primer_len_max": 90}},
        offline=True,
    )
    assert notes == ()
    assert len(result.variants) == 4
    assert all(v.verification.verdict == "verified" for v in result.variants)

    shared = [p for p in result.primers if len(p.uses) == 4]
    assert len(shared) == 2, [p.id for p in result.primers]
    assert {p.part_id for p in shared} == {"PRO_ANID_TEF1", "TER_ANID_TEF1"}
    for primer in shared:
        assert primer.sequence == primer.footprint, "a bare footprint, no tail"

    # Fewer oligos than primer slots, and the price counts each molecule once.
    slots = sum(len(p.uses) for p in result.primers)
    assert slots > len(result.primers)

    # Every CDS seam is pinned by a flag, so pydna is not asked for those.
    by_who = {j.designed_by for j in result.junctions}
    assert by_who == {"forced", "pydna"}
    forced = [j for j in result.junctions if j.designed_by == "forced"]
    assert all(len(j.profile) == 1 for j in forced)
    assert all(
        j.unavoidable == () for j in forced
    ), "one candidate proves nothing, so a pinned junction may not downgrade"


def test_the_polymerase_the_document_names_reaches_the_neb_request(
    library, monkeypatch
):
    """FLOW sends it; the schema says choosing the Tm model is the backend's job.

    It is not cosmetic: pydna's own note is that Q5 takes the lower of the two
    Tms and adds 1 C while Phusion adds 3, so a document asking for Phusion and
    getting Q5's annealing temperature would be 2 C out.  Both NEB paths are
    checked -- the per-sequence walk that designs the footprints and the batch
    that returns the authoritative pair -- because the product code has to
    reach both or the two would disagree.
    """
    import requests

    import teemi.design.combinatorial.tm as tm_module

    spec, _ = from_flow(document(CDS_LIBRARY), library=library)
    assert spec.primer_design.polymerase == "phusion-0"

    walked, batched = [], []

    def fake_tm_neb(seq, conc=0.5, prodcode="q5-0"):
        walked.append(prodcode)
        return 60.0

    class FakeReply:
        status_code = 200

        def __init__(self, rows):
            self._rows = rows

        def raise_for_status(self):
            return None

        def json(self):
            return {"data": self._rows}

    def fake_post(url, json=None, **kwargs):
        batched.append(json.get("prodcode"))
        return FakeReply(
            [{"tm1": 60.0, "tm2": 60.0, "ta": 63.0} for _ in json["seqpairs"]]
        )

    tm_module.clear_tm_caches()
    monkeypatch.setattr(tm_module, "tm_neb", fake_tm_neb)
    monkeypatch.setattr(requests, "post", fake_post)
    try:
        result, _ = plan_flow(
            document(CDS_LIBRARY),
            library=library,
            policy={"constraints": {"primer_len_max": 90}},
            offline=False,
        )
    finally:
        tm_module.clear_tm_caches()

    assert walked and set(walked) == {"phusion-0"}, set(walked)
    assert batched and set(batched) == {"phusion-0"}, set(batched)
    assert result.spec.primer_design.polymerase == "phusion-0"


def test_the_primer_concentration_the_document_names_reaches_every_engine(
    library, monkeypatch
):
    """It was parsed and dropped, and nobody could see where the degree went.

    ``assembly.primer_conc_um`` has been on the mirrored schema since the
    beginning and reached nothing, so a document asking for 0.5 uM was planned
    at pydna's 0.25 and every NEB number came back a degree under NEB's own web
    form, which defaults to 500 nM.  A concentration is a term in the melting
    model, not a formality.

    All three engines are checked, because the number means the same thing in
    each and they would disagree if it reached only one: NEB's ``conc`` in uM,
    pydna's ``dnac1``/``dnac2`` in nM, primer3's ``dna_conc`` in nM.
    """
    import requests

    import teemi.design.combinatorial.tm as tm_module

    spec, _ = from_flow(document(CDS_LIBRARY), library=library)
    assert spec.primer_design.primer_conc_um == 0.5, "the document asks for 0.5"

    walked, batched = [], []

    def fake_tm_neb(seq, conc=0.25, prodcode="q5-0"):
        walked.append(conc)
        return 60.0

    class FakeReply:
        status_code = 200

        def __init__(self, rows):
            self._rows = rows

        def raise_for_status(self):
            return None

        def json(self):
            return {"data": self._rows}

    def fake_post(url, json=None, **kwargs):
        batched.append(json.get("conc"))
        return FakeReply(
            [{"tm1": 60.0, "tm2": 60.0, "ta": 63.0} for _ in json["seqpairs"]]
        )

    tm_module.clear_tm_caches()
    monkeypatch.setattr(tm_module, "tm_neb", fake_tm_neb)
    monkeypatch.setattr(requests, "post", fake_post)
    try:
        result, _ = plan_flow(
            document(CDS_LIBRARY),
            library=library,
            policy={"constraints": {"primer_len_max": 90}},
            offline=False,
        )
    finally:
        tm_module.clear_tm_caches()

    # NEB is asked in micromolar, on both paths: the per-sequence walk that
    # designs the footprints and the batch that returns the authoritative pair.
    assert walked and set(walked) == {0.5}, set(walked)
    assert batched and set(batched) == {0.5}, set(batched)
    assert result.spec.primer_design.primer_conc_um == 0.5
    # And the summary says it, so a reader comparing against NEB's web form can
    # see which concentration the numbers belong to.
    assert "0.5 uM primer" in result.summary()


def test_the_same_concentration_reaches_pydna_and_primer3(library):
    """Offline, the same number has to land in the other two models."""
    from dataclasses import replace

    from teemi.design.combinatorial.tm import CONDITIONS

    spec, _ = from_flow(document(CDS_LIBRARY), library=library)
    conditions = replace(CONDITIONS, primer_nm=spec.primer_design.primer_conc_um * 1000)
    assert conditions.neb_conc_um == 0.5
    assert conditions.pydna_tm_kwargs["dnac1"] == 500.0
    assert conditions.pydna_tm_kwargs["dnac2"] == 500.0
    assert conditions.primer3_kwargs["dna_conc"] == 500.0


def test_a_document_that_names_no_concentration_gets_pydnas_default(library):
    """The default stays pydna's 250 nM, so an offline run still reproduces
    pydna exactly; only a document that asks moves it.

    Every example document happens to ask for 0.5, so this one takes the key
    back out -- the field is optional on the schema and a document is free to
    leave the choice to the backend.
    """
    doc = document(INTEGRATION)
    del doc["assembly"]["primer_conc_um"]
    spec, _ = from_flow(doc, library=library, fill={"pos4": library["FP_MRFP1"]})
    assert spec.primer_design.primer_conc_um == 0.25

    # And the same for a spec written by hand, which is where the default lives.
    from teemi.design.combinatorial.spec import load_spec

    bare = load_spec(
        {
            "design": {"name": "bare", "topology": "linear"},
            "positions": [
                {
                    "id": "a",
                    "parts": [
                        {
                            "id": "p",
                            "source": {"type": "inline", "sequence": "ACGT" * 40},
                        }
                    ],
                },
                {
                    "id": "b",
                    "parts": [
                        {
                            "id": "q",
                            "source": {"type": "inline", "sequence": "ACGT" * 40},
                        }
                    ],
                },
            ],
        }
    )
    assert bare.primer_design.primer_conc_um == 0.25


def test_a_document_that_names_no_polymerase_gets_the_default(library):
    spec, _ = from_flow(
        document(INTEGRATION), library=library, fill={"pos4": library["FP_MRFP1"]}
    )
    assert spec.primer_design.polymerase == "q5-0"


def test_a_hairpin_that_melts_before_the_anneal_is_not_a_breach(library):
    """The bound is relative to where the primer has to work.

    An absolute 45 C cap asked the wrong question: a hairpin melting at 50 C is
    gone by the time a 63 C anneal happens, so flagging it said nothing about
    the reaction.  These are also ΔG -0.6 to -1.9 kcal/mol against a -6.0
    floor, which is the criterion that says whether there is much structure at
    all -- so the cap was firing on structures its own ΔG bound calls trivial.
    """
    result, _ = plan_flow(
        document(CDS_LIBRARY),
        library=library,
        policy={"constraints": {"primer_len_max": 90}},
        offline=True,
    )
    breaches = [d.code for d in result.diagnostics if d.constraint is not None]
    assert "hairpin_tm_vs_anneal" not in breaches, [
        d.message for d in result.diagnostics if d.code == "hairpin_tm_vs_anneal"
    ]

    # The hairpins are still there and still reported; they just do not block.
    hairpins = [p.structures.hairpin_tm for p in result.primers]
    assert max(hairpins) > 45.0, "this design does have hairpins above the old cap"
    assert all(p.structures.hairpin_dg > -6.0 for p in result.primers)


def test_the_margin_moves_the_ceiling_both_ways(library):
    """Zero means "a breach once it survives to the annealing temperature"."""
    import copy

    def breaches(margin):
        raw = copy.deepcopy(document(CDS_LIBRARY))
        result, _ = plan_flow(
            raw,
            library=library,
            policy={
                "constraints": {
                    "primer_len_max": 90,
                    "structure_tm_margin_c": margin,
                }
            },
            offline=True,
        )
        return [d.code for d in result.diagnostics if d.code.endswith("_vs_anneal")]

    assert breaches(0.0) == []
    assert breaches(25.0), "a wide margin pulls the ceiling below the hairpins"
    # Negative pushes the ceiling above the annealing Tm, so nothing can breach.
    assert breaches(-20.0) == []


def test_the_structure_tm_bound_never_crosses_two_engines(library):
    """Both sides of the comparison are primer3's, and the gap is real.

    primer3's Tm for these footprints runs about 2 C above NEB's, so a primer3
    structure Tm checked against the authoritative NEB footprint Tm would be
    the cross-model comparison this package exists to avoid.
    """
    import primer3

    from teemi.design.combinatorial.design import CONDITIONS, anneal_tm

    result, _ = plan_flow(
        document(CDS_LIBRARY),
        library=library,
        policy={"constraints": {"primer_len_max": 90}},
        offline=True,
    )
    gaps = []
    for primer in result.primers:
        own = anneal_tm(primer.footprint, CONDITIONS)
        assert own == pytest.approx(
            primer3.calc_tm(primer.footprint, **CONDITIONS.primer3_kwargs)
        )
        gaps.append(own - primer.footprint_tm.celsius)
    assert (
        max(abs(g) for g in gaps) > 0.5
    ), "if the two engines agreed, keeping them apart would not matter"


# --------------------------------------------------------------------------- #
# A deletion document -> the guides it asks for
#
# On a 300 bp CDS written down here rather than the real assembly: these check
# what the document means, and the genome is injected so no test fetches one.
# `tests/test_fetch_sequences.py` covers the fetching.
# --------------------------------------------------------------------------- #

CDS = (
    "GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCGCTTAAGGGT"
    "TAAGTAAGTGTGATGCATACGCCTTTACTTGCTGTGTCCACCCCATCGGACTGGCATTTTTATTACACT"
    "CAGAAACAGAACTCGGGTAATTTTGACAGGTCACGCAGAGGCGCGCCCTCCTGAAGTGCGTGGACACTC"
    "GCTATGAATCTCTGATTTACCCACTCTGCCAAACTCCAGCGCGGTCAGTTCCATCACCCTAAGTAACCG"
    "AATAATGCGTTCGCTCTATTGACT"
)
FLANK = "A" * 50


def _genome(*cds_by_tag) -> "Dseqrecord":
    """A genome of one contig, with a CDS per locus tag asked for."""
    from Bio.SeqFeature import FeatureLocation, SeqFeature
    from pydna.dseqrecord import Dseqrecord

    sequence, features = FLANK, []
    for tag, cds in cds_by_tag:
        features.append(
            SeqFeature(
                FeatureLocation(len(sequence), len(sequence) + len(cds), strand=1),
                type="CDS",
                qualifiers={"locus_tag": [tag]},
            )
        )
        sequence += cds + FLANK
    genome = Dseqrecord(sequence)
    genome.features = features
    return genome


def _deletion(**target) -> dict:
    """A gene deletion document with one gene, overridable per test."""
    filters = {
        "off_target_upper": 10,
        "off_target_seed": 13,
        "gc_lower": 0,
        "gc_upper": 1,
        "pick": "fewest-off-targets",
    }
    filters.update(target.pop("guide_filter", {}))
    body = {
        "route": "gene",
        "nuclease": "Cas9",
        "genes": [{"locus_tag": "T_0001", "sgrna_count": 2}],
        "repair": {"kind": "none"},
        "guide_filter": filters,
    }
    body.update(target)
    return {
        "flow_schema_version": "1.0",
        "task": "gene-deletion",
        "method": "gd-user",
        "organism": {"key": "a-nidulans"},
        "target": body,
    }


def test_an_expression_document_has_no_guides_to_find():
    with pytest.raises(UnplannedTask):
        guides_for(document(PLASMID), library={})


def test_mad7_is_refused_rather_than_sent_down_the_cas12a_route():
    """TTTV is not TTTN. Scanning a TTTV pattern for a TTTN enzyme drops every
    site whose fourth base is T, and says nothing about having done so."""
    with pytest.raises(UnhonouredSetting) as refused:
        guides_for(_deletion(nuclease="MAD7"), library={}, genome=_genome(("T_0001", CDS)))
    assert refused.value.setting == "nuclease"
    assert "MAD7" in str(refused.value)


def test_an_upstream_window_is_refused_because_nothing_is_scanned_there():
    with pytest.raises(UnhonouredSetting) as refused:
        guides_for(
            _deletion(guide_window={"from": 0, "to": 1, "upstream_bp": 100}),
            library={},
            genome=_genome(("T_0001", CDS)),
        )
    assert refused.value.setting == "guide_window.upstream_bp"


def test_the_diversify_route_needs_no_genome_at_all():
    """A platform site is a curated protospacer, so its id is the answer."""
    guides, notes = guides_for(
        _deletion(route="diversify", site_ids=["PS_SITE_1"], genes=[]),
        library={"PS_SITE_1": "ACGTACGTACGTACGTACGT"},
    )
    assert [(g.spacer, g.source) for g in guides] == [
        ("ACGTACGTACGTACGTACGT", "PS_SITE_1")
    ]
    assert notes == ()


def test_a_published_guide_fills_a_slot_rather_than_adding_one():
    """FLOW's schema says the count is the total: a gene wanting two guides
    where one is published wants one designed."""
    guides, notes = guides_for(
        _deletion(
            genes=[
                {
                    "locus_tag": "T_0001",
                    "sgrna_count": 2,
                    "library_guides": ["PS_PUBLISHED"],
                }
            ]
        ),
        library={"PS_PUBLISHED": "GGGGCCCCGGGGCCCCGGGG"},
        genome=_genome(("T_0001", CDS)),
    )
    assert len(guides) == 2
    assert guides[0].source == "PS_PUBLISHED"
    assert guides[1].source == "designed"
    assert any("came from the library" in note for note in notes)


def test_a_library_guide_carries_only_what_the_library_knows():
    """Not a zero off-target count, which would read as 'none' where the truth
    is 'not counted against this genome'."""
    guides, _ = guides_for(
        _deletion(route="diversify", site_ids=["PS_SITE_1"], genes=[]),
        library={"PS_SITE_1": "ACGTACGTACGTACGTACGT"},
    )
    only = guides[0]
    assert (only.pam, only.location, only.strand, only.off_target_count) == (
        None,
        None,
        None,
        None,
    )
    assert only.gc == 0.5


def test_a_library_guide_that_is_not_in_the_library_fails_loudly():
    with pytest.raises(UnknownPart):
        guides_for(
            _deletion(route="diversify", site_ids=["PS_NOT_THERE"], genes=[]),
            library={},
        )


def test_every_guide_returned_lies_inside_the_window_that_was_asked_for():
    genome = _genome(("T_0001", CDS))
    wide, _ = guides_for(
        _deletion(
            genes=[{"locus_tag": "T_0001", "sgrna_count": 40}],
            guide_window={"from": 0, "to": 1, "upstream_bp": 0},
        ),
        library={},
        genome=genome,
    )
    narrow, _ = guides_for(
        _deletion(
            genes=[{"locus_tag": "T_0001", "sgrna_count": 40}],
            guide_window={"from": 0, "to": 0.25, "upstream_bp": 0},
        ),
        library={},
        genome=genome,
    )
    assert wide, "the fixture found no guides, so this checks nothing"
    assert 0 < len(narrow) < len(wide)
    # The protospacer's START is what the fraction is measured on, and 20 is
    # Cas9's spacer length, so ``location`` one past its end puts the start at
    # ``location - 20``.
    assert max(g.location - 20 for g in narrow) <= 0.25 * len(CDS)


def test_pick_chooses_between_the_guides_that_survived():
    genome = _genome(("T_0001", CDS))
    nearest, _ = guides_for(
        _deletion(guide_filter={"pick": "start-of-gene"}),
        library={},
        genome=genome,
    )
    fewest, _ = guides_for(
        _deletion(guide_filter={"pick": "fewest-off-targets"}),
        library={},
        genome=genome,
    )
    assert [g.location for g in nearest] == sorted(g.location for g in nearest)
    assert nearest[0].location == min(
        g.location
        for g in guides_for(
            _deletion(genes=[{"locus_tag": "T_0001", "sgrna_count": 40}]),
            library={},
            genome=genome,
        )[0]
    )
    assert [g.off_target_count for g in fewest] == sorted(
        g.off_target_count for g in fewest
    )


def test_the_genes_come_back_in_the_order_the_document_lists_them():
    guides, _ = guides_for(
        _deletion(
            genes=[
                {"locus_tag": "T_0002", "sgrna_count": 1},
                {"locus_tag": "T_0001", "sgrna_count": 1},
            ]
        ),
        library={},
        genome=_genome(("T_0001", CDS), ("T_0002", CDS)),
    )
    assert [g.locus_tag for g in guides] == ["T_0002", "T_0001"]


def test_a_gene_that_cannot_fill_its_count_says_so():
    guides, notes = guides_for(
        _deletion(genes=[{"locus_tag": "T_0001", "sgrna_count": 500}]),
        library={},
        genome=_genome(("T_0001", CDS)),
    )
    assert 0 < len(guides) < 500
    assert any("survived the filters" in note for note in notes)


def test_the_filter_numbers_are_the_documents_own():
    """`guide_filter` is four of SgRNAargs' parameters under the same names, so
    a tightened bound has to show up as fewer guides and nothing else."""
    genome = _genome(("T_0001", CDS))
    everything = _deletion(genes=[{"locus_tag": "T_0001", "sgrna_count": 40}])
    loose, _ = guides_for(everything, library={}, genome=genome)

    tight = _deletion(
        genes=[{"locus_tag": "T_0001", "sgrna_count": 40}],
        guide_filter={"gc_lower": 0.55, "gc_upper": 0.8},
    )
    strict, _ = guides_for(tight, library={}, genome=genome)

    assert strict, "no guide passed the tighter bound, so this checks nothing"
    assert len(strict) < len(loose)
    assert all(0.55 <= g.gc <= 0.8 for g in strict)


# --------------------------------------------------------------------------- #
# A deletion document -> what is put back after the cut
#
# ``no_network`` is autouse for this whole module, so every arms test below is
# also the proof that ``offline=True`` asks NEB nothing: a request would fail the
# test rather than slow it down.
# --------------------------------------------------------------------------- #

#: Flanks with sequence in them rather than a run of one base, because an arm
#: and an oligo are both read out of the flanks and a poly-A primer designs to
#: no sensible Tm.
UPSTREAM = (
    "TTGCAGAATCCGAATGCCTAGGTCTAAACGTTGATCCAGTTCGAATCGGACTTAGCCATTGACGTAAC"
    "GGATCTTACCGAGTGCATTGCAAGTCCTAGATCGGATTACCGTAAGCTTGCAAGTCCGATTACGGTAA"
    "CGTTAGCCATGCAATCGGATCTTACCGAGTGCATTGCAAGTCCTAGATCGGCATTACCGTAAGCTTGC"
)
DOWNSTREAM = (
    "ACCGTTAGCATCGGAATCCTAGCAAGTTGCCATTACGGATCCGAATGCATTGCAAGTCCTAGCATCGG"
    "ATTACCGTAAGCTTGCAAGTCCGATTACGGTAACGTTAGCCATGCAATCGGATCTTACCGAGTGCATT"
    "GCAAGTCCTAGATCGGCATTACCGTAAGCTTGCTAGCAATCCGAATGCCTAGGTCTAAACGTTGATCC"
)


def _repair_genome(*tags):
    """A genome with real flanks either side of each CDS."""
    from Bio.SeqFeature import FeatureLocation, SeqFeature
    from pydna.dseqrecord import Dseqrecord

    sequence, features = "", []
    for tag in tags:
        sequence += UPSTREAM
        features.append(
            SeqFeature(
                FeatureLocation(len(sequence), len(sequence) + len(CDS), strand=1),
                type="CDS",
                qualifiers={"locus_tag": [tag]},
            )
        )
        sequence += CDS + DOWNSTREAM
    genome = Dseqrecord(sequence)
    genome.features = features
    return genome


def test_a_repair_of_none_is_reported_and_needs_no_genome():
    """FLOW's schema: "`none` is end joining doing it, which is a choice and not
    an omission" -- so it comes back said rather than left out."""
    repairs, notes = repairs_for(_deletion(repair={"kind": "none"}))
    assert [(r.locus_tag, r.kind) for r in repairs] == [("T_0001", "none")]
    assert (repairs[0].oligo, repairs[0].arms) == (None, None)
    assert any("end joining" in note for note in notes)


def test_an_oligo_is_split_evenly_around_the_join():
    """The two halves are the genome either side of the CDS, which is what
    deleting the whole gene means."""
    repairs, _ = repairs_for(
        _deletion(repair={"kind": "oligo", "oligo_length_nt": 90}),
        genome=_repair_genome("T_0001"),
    )
    oligo = repairs[0].oligo
    assert len(oligo) == 90
    assert oligo[:45] == UPSTREAM[-45:]
    assert oligo[45:] == DOWNSTREAM[:45]
    assert repairs[0].arms is None


def test_an_odd_oligo_length_is_rounded_down_and_said_so():
    repairs, notes = repairs_for(
        _deletion(repair={"kind": "oligo", "oligo_length_nt": 91}),
        genome=_repair_genome("T_0001"),
    )
    assert len(repairs[0].oligo) == 90
    assert any("odd" in note for note in notes)


def test_the_arms_flank_the_gene_rather_than_the_cut():
    """UP ends where the CDS starts and DW begins where it ends, so what
    recombines them together removes the whole of it."""
    genome = _repair_genome("T_0001")
    cds_start, cds_end = len(UPSTREAM), len(UPSTREAM) + len(CDS)
    repairs, _ = repairs_for(
        _deletion(repair={"kind": "arms", "arm_length_bp": 150}), genome=genome
    )
    up, dw = repairs[0].arms
    assert (up.start, up.end) == (cds_start - 150, cds_start)
    assert (dw.start, dw.end) == (cds_end, cds_end + 150)
    assert len(up.amplicon) == len(dw.amplicon) == 150
    assert str(up.amplicon.seq) == UPSTREAM[-150:]
    assert str(dw.amplicon.seq) == DOWNSTREAM[:150]
    assert repairs[0].oligo is None


def test_each_arm_comes_with_the_primers_that_make_it():
    repairs, _ = repairs_for(
        _deletion(repair={"kind": "arms", "arm_length_bp": 150}),
        genome=_repair_genome("T_0001"),
    )
    for arm in repairs[0].arms:
        assert str(arm.forward.seq) and str(arm.reverse.seq)
        # Primers of an amplicon anneal at its two ends.
        assert str(arm.amplicon.seq).startswith(str(arm.forward.seq))
        assert arm.tm_forward > 0 and arm.tm_reverse > 0


def test_the_arm_length_is_the_documents_and_not_a_default():
    genome = _repair_genome("T_0001")
    short, _ = repairs_for(
        _deletion(repair={"kind": "arms", "arm_length_bp": 100}), genome=genome
    )
    longer, _ = repairs_for(
        _deletion(repair={"kind": "arms", "arm_length_bp": 200}), genome=genome
    )
    assert len(short[0].arms[0].amplicon) == 100
    assert len(longer[0].arms[0].amplicon) == 200


@pytest.mark.parametrize(
    "repair,setting",
    [
        ({"kind": "arms"}, "repair.arm_length_bp"),
        ({"kind": "oligo"}, "repair.oligo_length_nt"),
    ],
)
def test_a_repair_with_no_length_cannot_be_built(repair, setting):
    with pytest.raises(UnhonouredSetting) as refused:
        repairs_for(_deletion(repair=repair), genome=_repair_genome("T_0001"))
    assert refused.value.setting == setting


def test_one_repair_per_gene_however_many_guides_it_asks_for():
    """FLOW says of sgrna_count that more guides is more chances and more
    plasmids: three guides against one gene are three attempts at the same
    deletion and share the one template."""
    repairs, _ = repairs_for(
        _deletion(
            genes=[{"locus_tag": "T_0001", "sgrna_count": 3}],
            repair={"kind": "arms", "arm_length_bp": 150},
        ),
        genome=_repair_genome("T_0001"),
    )
    assert len(repairs) == 1


def test_the_genes_are_repaired_in_the_order_the_document_lists_them():
    repairs, _ = repairs_for(
        _deletion(
            genes=[
                {"locus_tag": "T_0002", "sgrna_count": 1},
                {"locus_tag": "T_0001", "sgrna_count": 1},
            ],
            repair={"kind": "oligo", "oligo_length_nt": 60},
        ),
        genome=_repair_genome("T_0001", "T_0002"),
    )
    assert [r.locus_tag for r in repairs] == ["T_0002", "T_0001"]


def test_a_locus_tag_the_genome_does_not_have_is_named_not_skipped_silently():
    repairs, notes = repairs_for(
        _deletion(
            genes=[{"locus_tag": "T_0404", "sgrna_count": 1}],
            repair={"kind": "oligo", "oligo_length_nt": 60},
        ),
        genome=_repair_genome("T_0001"),
    )
    assert repairs == ()
    assert any("T_0404" in note for note in notes)


def test_the_diversify_route_repairs_nothing():
    repairs, notes = repairs_for(
        _deletion(
            route="diversify", site_ids=["PS_SITE_1"], genes=[], repair={"kind": "none"}
        )
    )
    assert repairs == ()
    assert any("deletes nothing" in note for note in notes)


def test_an_expression_document_has_nothing_to_repair():
    with pytest.raises(UnplannedTask):
        repairs_for(document(PLASMID))


# --------------------------------------------------------------------------- #
# A deletion document -> one DesignSpec per guide
# --------------------------------------------------------------------------- #

#: Stand-ins for the five PCR fragments the vector closes from, long enough for a
#: footprint to be found in each. FABRICATED, not the real AMA1 and cas9: what is
#: checked below is that the declared order reaches the spec, which no real
#: sequence would show better than a distinguishable one. The real ones are cut
#: from pAC1935 by FLOW's scripts/build_invivo_fragments.py and run 383 to 5,507 bp.
VECTOR_LIBRARY = {
    "IVA_ESF_AMA1_PART1": (
        "ATCTTCGAATGTGATTCGCCTTCTAAATCCTAGAAATCGGCAGCCTTCTTTTCAATCCCG"
        "TCGCTGAACCAGCTTAGCCTTTAACAACGCTCTTAATCCTCCTCGCAGGCCTCCGTTAGT"
    ),
    "IVA_ESF_AMA1_PART2_SGRNA1": (
        "GAGGTCGCGCCTTCTTGGGTCAATAAGAAAGCCGTGTTCGCCTTCGACTAGCACAGGTAT"
        "TGTTAGTAATACCGCCCGGTCAGCAAAGAGAGTGATACAGAACAGCGCAGTCAAAATCGC"
    ),
    "IVA_ESF_SGRNA2_TTRPC": (
        "ATGAAGTAGCGCCGCGGTAGCCGCCAAGCGACAATGGGCTCGTGGGCGATTGGTCACATA"
        "ATGGTAGGCTATGCCTCCCGTCTGTGCCGCCTTAGTCTGCTATGGCAAGACCGGATACAT"
    ),
    "IVA_ESF_PYRG": (
        "CTGAATGAAGTACACTCTGGTATTGGAAGTTGCGTACGTCCACAGAGCGCAGTTTACAGA"
        "GCGCACCCCGTAAATGAGCGCCGCAAGTATCCCTCTGAGTAGTATGTTCCCGGGTATAAT"
    ),
    "IVA_ESF_CAS9": (
        "CGGTTTACAAGTCGAAAAATCCCGAACACGGACGCGAGATTTGCTGTCGCAAATCGCCCC"
        "GATCAGAGCTCCTTTTATGGTCGCGAAAGACGGGTGAATCTAACTATTGCCTGCTTGTCA"
    ),
}


def _invivo(**target) -> dict:
    """A deletion document on the one method that declares a cassette."""
    raw = _deletion(**target)
    raw["method"] = "gd-invivo"
    raw["assembly"] = {"target_tm_c": 60, "homology_bp": 50, "min_footprint_nt": 15}
    return raw


@pytest.mark.parametrize(
    "method,names",
    [
        ("gd-multiplex", "REP_LBCAS12A"),
    ],
)
def test_a_method_with_no_cassette_says_which_fact_is_missing(method, names):
    """Not merely that one is missing: gd-multiplex has every part in the
    library and no declared order for them.

    gd-user was the second row here and is now a test of its own below. Its
    reason was the hammerhead's length, which stopped being true when FLOW cut
    the whole 37 nt core, and the method is designed rather than refused now.
    """
    raw = _invivo(repair={"kind": "none"})
    raw["method"] = method
    with pytest.raises(UnhonouredSetting) as refused:
        deletion_specs(raw, library=VECTOR_LIBRARY, genome=_repair_genome("T_0001"))
    assert refused.value.setting == "method"
    assert names in str(refused.value)


def test_the_planner_sends_the_cloned_method_to_the_function_that_designs_it():
    """`deletion_specs` still cannot do gd-user, and that is a statement about
    this function rather than about the method.

    The useful fact is who does design it, so the refusal names
    `user_cassettes_for`. "No cassette is declared for 'gd-user'" would be true
    of the planner and would read as nothing being able to build the method.
    """
    raw = _invivo(repair={"kind": "none"})
    raw["method"] = "gd-user"
    with pytest.raises(UnhonouredSetting) as refused:
        deletion_specs(raw, library=VECTOR_LIBRARY, genome=_repair_genome("T_0001"))
    assert refused.value.setting == "method"
    assert "user_cassettes_for" in str(refused.value)
    # And not the blocker it used to carry, which the 37 nt core disproved.
    assert "RIBO_HH_NOD" not in str(refused.value)
    assert "gd-user" not in CASSETTE_BLOCKED_BY_METHOD


def test_the_vector_is_fragments_where_the_cassette_is_parts():
    """Two declarations of two different things, for the one method that has both.

    CASSETTE_BY_METHOD mirrors FLOW's `Method.cassette` and says what the sgRNA
    cassette contains, which is what the app renders. VECTOR_BY_METHOD says what
    goes in the tube. Confusing them is what made this route linear for a fortnight.

    gd-user is in NEITHER, and that is the design rather than a gap: six bases of
    its hammerhead are the reverse complement of the guide's own first six, so no
    list of part ids can write its cassette down, and its vector is whichever
    plasmid the document names rather than a fixed row. `user_cassettes_for`
    builds it from USER_ARM_HEAD and USER_SPACER_HEAD instead.
    """
    assert set(VECTOR_BY_METHOD) == set(CASSETTE_BY_METHOD) == {"gd-invivo"}
    vector = VECTOR_BY_METHOD["gd-invivo"]
    assert vector.count(GUIDE_SLOT) == 1
    fragments = [e for e in vector if e != GUIDE_SLOT]
    assert len(fragments) == 5
    assert all(e.startswith("IVA_ESF_") for e in fragments)
    # And no cassette element has been left in it: a part id here would be an id
    # FLOW resolves out of its parts CSVs, which hold no fragment.
    assert not set(vector) & set(CASSETTE_BY_METHOD["gd-invivo"]) - {GUIDE_SLOT}


def test_the_guide_sits_between_the_two_sgrna_fragments():
    """The 60 bp fusion tag is tRNA-20 . guide . scaffold-20, so the slot belongs
    between the fragment that ends at the tRNA and the one that starts at the
    scaffold -- not at either end of the vector, where it would have one neighbour."""
    vector = VECTOR_BY_METHOD["gd-invivo"]
    at = vector.index(GUIDE_SLOT)
    assert vector[at - 1] == "IVA_ESF_AMA1_PART2_SGRNA1"
    assert vector[at + 1] == "IVA_ESF_SGRNA2_TTRPC"


def test_the_vector_reaches_the_spec_in_the_order_flow_declares():
    plans, _ = deletion_specs(
        _invivo(genes=[{"locus_tag": "T_0001", "sgrna_count": 1}], repair={"kind": "none"}),
        library=VECTOR_LIBRARY,
        genome=_repair_genome("T_0001"),
    )
    assert len(plans) == 1
    ids = [position.id for position in plans[0].spec.positions]
    assert ids == [
        "IVA_ESF_AMA1_PART1",
        "IVA_ESF_AMA1_PART2_SGRNA1",
        "T_0001_1_protospacer",
        "IVA_ESF_SGRNA2_TTRPC",
        "IVA_ESF_PYRG",
        "IVA_ESF_CAS9",
    ]


def test_the_guide_is_what_fills_the_protospacer_slot():
    plans, _ = deletion_specs(
        _invivo(genes=[{"locus_tag": "T_0001", "sgrna_count": 1}], repair={"kind": "none"}),
        library=VECTOR_LIBRARY,
        genome=_repair_genome("T_0001"),
    )
    plan_one = plans[0]
    slot = next(p for p in plan_one.spec.positions if p.id.endswith(GUIDE_SLOT))
    assert slot.parts[0].source.sequence == plan_one.guide.spacer
    # And every other position is the library's own sequence, unaltered.
    for position in plan_one.spec.positions:
        if position.id in VECTOR_LIBRARY:
            assert position.parts[0].source.sequence == VECTOR_LIBRARY[position.id]


def test_the_guide_rides_in_the_tails_rather_than_being_amplified():
    """A spacer is 20 bp. Amplifying it is a critical no_footprint for every
    design, and it is not a fragment in any of these methods: it is built into
    the primers that join the elements either side of it."""
    plans, _ = deletion_specs(
        _invivo(genes=[{"locus_tag": "T_0001", "sgrna_count": 1}], repair={"kind": "none"}),
        library=VECTOR_LIBRARY,
        genome=_repair_genome("T_0001"),
    )
    slot = next(p for p in plans[0].spec.positions if p.id.endswith(GUIDE_SLOT))
    assert slot.in_tail is True
    assert [p.in_tail for p in plans[0].spec.positions].count(True) == 1


def test_the_spec_is_circular_because_it_is_the_vector():
    """It was linear while the spec was only the cassette, which was while
    pAC1935 was missing and a fragment could not be written down. With the
    template in hand the five fragments close, and the junction cas9 makes back
    to AMA1-part1 is a primer tail like the other four."""
    plans, _ = deletion_specs(
        _invivo(genes=[{"locus_tag": "T_0001", "sgrna_count": 1}], repair={"kind": "none"}),
        library=VECTOR_LIBRARY,
        genome=_repair_genome("T_0001"),
    )
    assert plans[0].spec.design.topology == "circular"


def test_every_guide_is_its_own_plasmid_and_they_share_one_repair():
    """More guides is more plasmids, and one gene is one deletion."""
    plans, _ = deletion_specs(
        _invivo(
            genes=[{"locus_tag": "T_0001", "sgrna_count": 3}],
            repair={"kind": "arms", "arm_length_bp": 150},
        ),
        library=VECTOR_LIBRARY,
        genome=_repair_genome("T_0001"),
    )
    assert len(plans) == 3
    assert len({p.spec.design.name for p in plans}) == 3
    assert len({id(p.repair) for p in plans}) == 1
    assert plans[0].repair.kind == "arms"


def test_a_fragment_the_library_lacks_names_the_method():
    short = {k: v for k, v in VECTOR_LIBRARY.items() if k != "IVA_ESF_PYRG"}
    with pytest.raises(UnknownPart) as missing:
        deletion_specs(
            _invivo(genes=[{"locus_tag": "T_0001", "sgrna_count": 1}], repair={"kind": "none"}),
            library=short,
            genome=_repair_genome("T_0001"),
        )
    assert missing.value.part_id == "IVA_ESF_PYRG"
    assert "gd-invivo" in str(missing.value)


def test_the_assembly_settings_reach_the_spec():
    """The same block the expression task sends, translated the same way --
    which is why that translation is one function now."""
    plans, _ = deletion_specs(
        _invivo(genes=[{"locus_tag": "T_0001", "sgrna_count": 1}], repair={"kind": "none"}),
        library=VECTOR_LIBRARY,
        genome=_repair_genome("T_0001"),
    )
    primer_design = plans[0].spec.primer_design
    assert primer_design.target_tm == 60
    assert primer_design.footprint_len_min == 15
    assert primer_design.junction.homology_length == 50


def test_the_diversify_route_still_needs_a_cassette_for_its_site():
    """A platform site is a guide like any other: it rides a plasmid too."""
    plans, _ = deletion_specs(
        _invivo(
            route="diversify",
            site_ids=["PS_SITE_1"],
            genes=[],
            repair={"kind": "none"},
        ),
        library={**VECTOR_LIBRARY, "PS_SITE_1": "ACGTACGTACGTACGTACGT"},
    )
    assert len(plans) == 1
    assert plans[0].guide.source == "PS_SITE_1"
    assert plans[0].repair is None


def test_the_run_wide_order_sheet_prints_a_shared_oligo_once():
    """Two plasmids against one gene differ by the pair whose tails carry the
    guide; everything else is bought once."""
    plans, _ = plan_deletion(
        _invivo(genes=[{"locus_tag": "T_0001", "sgrna_count": 2}],
                repair={"kind": "none"}),
        library=VECTOR_LIBRARY,
        genome=_repair_genome("T_0001"),
        offline=True,
    )
    frame = deletion_primer_dataframe(plans)
    per_plasmid = sum(len(p.result.primers) for p in plans)
    assert len(frame) < per_plasmid
    # Shared first, which is the order it is ordered in.
    assert list(frame["plasmids"]) == sorted(frame["plasmids"], reverse=True)
    assert frame["plasmids"].max() == 2
    shared = frame[frame["plasmids"] == 2]
    own = frame[frame["plasmids"] == 1]
    assert len(shared) + len(own) == len(frame)
    # One pair per plasmid is the guide's own.
    assert len(own) == 2 * len(plans)
    for names in shared["used_by"]:
        assert names == "T_0001 guide 1, T_0001 guide 2"


def test_the_order_sheet_drops_the_columns_that_mean_one_design():
    plans, _ = plan_deletion(
        _invivo(genes=[{"locus_tag": "T_0001", "sgrna_count": 1}],
                repair={"kind": "none"}),
        library=VECTOR_LIBRARY,
        genome=_repair_genome("T_0001"),
        offline=True,
    )
    frame = deletion_primer_dataframe(plans)
    # `primer` and `primer_id` name an oligo within ONE design and `n_uses`
    # counts the junctions it serves there; none of the three survives a merge
    # across designs.
    for column in ("primer", "primer_id", "n_uses"):
        assert column not in frame.columns
    assert "sequence(5'-3')" in frame.columns


def test_an_unplanned_run_has_no_order_sheet():
    specs, _ = deletion_specs(
        _invivo(genes=[{"locus_tag": "T_0001", "sgrna_count": 1}],
                repair={"kind": "none"}),
        library=VECTOR_LIBRARY,
        genome=_repair_genome("T_0001"),
    )
    assert deletion_primer_dataframe(specs).empty


def test_the_guide_sheet_has_one_row_per_selected_guide():
    plans, _ = deletion_specs(
        _invivo(
            genes=[{"locus_tag": "T_0001", "sgrna_count": 2}],
            repair={"kind": "none"},
        ),
        library=VECTOR_LIBRARY,
        genome=_repair_genome("T_0001"),
    )
    frame = guide_dataframe(plans)
    assert len(frame) == len(plans) == 2
    # Numbered WITHIN the gene, which is what tells the two plasmids apart.
    assert list(frame["n"]) == [1, 2]
    assert set(frame["locus_tag"]) == {"T_0001"}
    assert all(len(spacer) == 20 for spacer in frame["spacer"])
    # GC arrives as a fraction and is read as a percentage.
    assert all(0 <= value <= 100 for value in frame["GC (%)"])


def test_a_library_guide_leaves_the_scored_columns_empty():
    """A published spacer was never scored against this genome, so a 0 under
    off_targets would be a claim nobody made."""
    plans, _ = deletion_specs(
        _invivo(route="diversify", site_ids=["PS_SITE_1"], genes=[],
                repair={"kind": "none"}),
        library={**VECTOR_LIBRARY, "PS_SITE_1": "ACGTACGTACGTACGTACGT"},
    )
    row = guide_dataframe(plans).iloc[0]
    assert row["source"] == "PS_SITE_1"
    for column in ("PAM", "strand", "location_bp", "off_targets"):
        assert pd.isna(row[column]), column
    # What a part id and its DNA CAN say is still said.
    assert row["spacer"] == "ACGTACGTACGTACGTACGT"
    assert row["GC (%)"] == 50.0


def test_the_guide_sheet_says_nothing_about_feasibility_until_it_is_planned():
    made = _invivo(genes=[{"locus_tag": "T_0001", "sgrna_count": 1}],
                   repair={"kind": "none"})
    genome = _repair_genome("T_0001")
    specs, _ = deletion_specs(made, library=VECTOR_LIBRARY, genome=genome)
    assert guide_dataframe(specs)["feasible"].isna().all()
    plans, _ = plan_deletion(made, library=VECTOR_LIBRARY, genome=genome, offline=True)
    assert list(guide_dataframe(plans)["feasible"]) == [True]


def test_planning_fills_in_the_result():
    plans, _ = plan_deletion(
        _invivo(genes=[{"locus_tag": "T_0001", "sgrna_count": 1}], repair={"kind": "none"}),
        library=VECTOR_LIBRARY,
        genome=_repair_genome("T_0001"),
        offline=True,
    )
    result = plans[0].result
    assert result is not None
    assert result.spec is plans[0].spec
    # Five amplified parts and the guide in their tails: five PCRs, five pairs.
    assert len(result.pcrs) == 5
    assert len(result.primers) == 10
    assert result.feasible


def test_an_expression_document_is_not_a_deletion_to_specify():
    with pytest.raises(UnplannedTask):
        deletion_specs(document(PLASMID), library=VECTOR_LIBRARY)


# --------------------------------------------------------------------------- #
# A deletion document -> the primers that read the edit afterwards
#
# streptocad's convention, read from `checking_primers` in
# streptocad/primers/primer_generation.py at the commit FLOW pins for its
# polymerase list (8d668bc253791e85cae03c3d2953ac158b628722): flanking_region is
# measured from each CDS boundary outwards and the pair is designed against that
# whole span. Its defaults are kept, 500 bp and 65 C.
# --------------------------------------------------------------------------- #


def _checking(on=True, **settings) -> dict:
    return {"on": on, **settings}


def test_a_pair_brackets_the_gene_and_both_products_are_reported():
    """The difference between the two IS the readout, so both are carried."""
    genome = _repair_genome("T_0001")
    pairs, _ = checking_primers_for(
        _invivo(
            genes=[{"locus_tag": "T_0001", "sgrna_count": 1}],
            repair={"kind": "none"},
            checking_primers=_checking(flanking_bp=200, target_tm_c=65),
        ),
        genome=genome,
    )
    assert len(pairs) == 1
    pair = pairs[0]
    cds_start, cds_end = len(UPSTREAM), len(UPSTREAM) + len(CDS)
    assert (pair.start, pair.end) == (cds_start - 200, cds_end + 200)
    assert pair.product_bp == 400 + len(CDS)
    assert pair.deleted_product_bp == 400
    # Which is the whole point: one reaction, two lengths, one gene apart.
    assert pair.product_bp - pair.deleted_product_bp == len(CDS)


def test_the_primers_sit_at_the_two_ends_of_the_span():
    from Bio.Seq import Seq

    genome = _repair_genome("T_0001")
    pairs, _ = checking_primers_for(
        _invivo(
            genes=[{"locus_tag": "T_0001", "sgrna_count": 1}],
            repair={"kind": "none"},
            checking_primers=_checking(flanking_bp=200),
        ),
        genome=genome,
    )
    pair = pairs[0]
    span = str(genome.seq)[pair.start : pair.end]
    assert span[: len(pair.forward)] == pair.forward
    assert str(Seq(span[-len(pair.reverse) :]).reverse_complement()) == pair.reverse


def test_the_pair_is_named_the_way_streptocad_names_it():
    pairs, _ = checking_primers_for(
        _invivo(
            genes=[{"locus_tag": "T_0001", "sgrna_count": 1}],
            repair={"kind": "none"},
            checking_primers=_checking(flanking_bp=200),
        ),
        genome=_repair_genome("T_0001"),
    )
    assert pairs[0].forward_name == "T_0001_fwd_checking_primer"
    assert pairs[0].reverse_name == "T_0001_rev_checking_primer"


def test_one_pair_per_gene_however_many_guides():
    """A colony check asks whether the gene is gone, which is one question."""
    pairs, _ = checking_primers_for(
        _invivo(
            genes=[{"locus_tag": "T_0001", "sgrna_count": 3}],
            repair={"kind": "none"},
            checking_primers=_checking(flanking_bp=200),
        ),
        genome=_repair_genome("T_0001"),
    )
    assert len(pairs) == 1


def test_the_genes_come_back_in_the_documents_order():
    """The genome hands them over in feature order; a reader matching them
    against the card needs the order the card has."""
    pairs, _ = checking_primers_for(
        _invivo(
            genes=[
                {"locus_tag": "T_0002", "sgrna_count": 1},
                {"locus_tag": "T_0001", "sgrna_count": 1},
            ],
            repair={"kind": "none"},
            checking_primers=_checking(flanking_bp=200),
        ),
        genome=_repair_genome("T_0001", "T_0002"),
    )
    assert [p.locus_tag for p in pairs] == ["T_0002", "T_0001"]


@pytest.mark.parametrize(
    "checking,says",
    [
        (_checking(on=False), "off"),
        (None, "no checking_primers block"),
    ],
)
def test_off_and_absent_are_told_apart(checking, says):
    """The schema allows both and FLOW's serialiser always sends the block, so
    an absent one means the document never considered the question."""
    target = {
        "genes": [{"locus_tag": "T_0001", "sgrna_count": 1}],
        "repair": {"kind": "none"},
    }
    if checking is not None:
        target["checking_primers"] = checking
    pairs, notes = checking_primers_for(
        _invivo(**target), genome=_repair_genome("T_0001")
    )
    assert pairs == ()
    assert any(says in note for note in notes)


def test_the_diversify_route_has_no_length_change_to_read():
    pairs, notes = checking_primers_for(
        _invivo(
            route="diversify",
            site_ids=["PS_SITE_1"],
            genes=[],
            repair={"kind": "none"},
            checking_primers=_checking(flanking_bp=200),
        )
    )
    assert pairs == ()
    assert any("deletes nothing" in note for note in notes)


def test_a_gene_the_genome_lacks_is_named_and_the_others_still_come_back():
    pairs, notes = checking_primers_for(
        _invivo(
            genes=[
                {"locus_tag": "T_0001", "sgrna_count": 1},
                {"locus_tag": "T_0404", "sgrna_count": 1},
            ],
            repair={"kind": "none"},
            checking_primers=_checking(flanking_bp=200),
        ),
        genome=_repair_genome("T_0001"),
    )
    assert [p.locus_tag for p in pairs] == ["T_0001"]
    assert any("T_0404" in note for note in notes)


def test_a_gene_near_a_contig_end_is_clamped_and_said_so():
    """A negative index reads from the far end of the genome, so the flank is
    cut short rather than wrapped -- and the shortened product is reported,
    because that is the length the gel will show."""
    from Bio.SeqFeature import FeatureLocation, SeqFeature
    from pydna.dseqrecord import Dseqrecord

    # The CDS starts 60 bp in, so a 200 bp flank cannot fit upstream.
    genome = Dseqrecord(UPSTREAM[:60] + CDS + DOWNSTREAM)
    genome.features = [
        SeqFeature(
            FeatureLocation(60, 60 + len(CDS), strand=1),
            type="CDS",
            qualifiers={"locus_tag": ["T_0001"]},
        )
    ]
    pairs, notes = checking_primers_for(
        _invivo(
            genes=[{"locus_tag": "T_0001", "sgrna_count": 1}],
            repair={"kind": "none"},
            checking_primers=_checking(flanking_bp=200),
        ),
        genome=genome,
    )
    assert pairs[0].start == 0
    assert pairs[0].product_bp == 60 + len(CDS) + 200
    assert any("nearer a contig end" in note for note in notes)


def test_streptocads_defaults_are_what_an_unspecified_pair_gets():
    """500 bp and 65 C, neither derived from the assembly settings: those are
    the assembly PCRs and these are the colony checks."""
    genome = _repair_genome("T_0001")
    pairs, _ = checking_primers_for(
        _invivo(
            genes=[{"locus_tag": "T_0001", "sgrna_count": 1}],
            repair={"kind": "none"},
            checking_primers=_checking(),
        ),
        genome=genome,
    )
    cds_start = len(UPSTREAM)
    # 500 is longer than the flank this fixture has, so the span clamps to it;
    # what the default governs is that it tried for 500 and not for 200.
    assert pairs[0].start == max(0, cds_start - 500)
    assert pairs[0].tm_forward > 60


def test_the_checking_pair_rides_on_every_design_for_that_gene():
    plans, _ = deletion_specs(
        _invivo(
            genes=[{"locus_tag": "T_0001", "sgrna_count": 2}],
            repair={"kind": "none"},
            checking_primers=_checking(flanking_bp=200),
        ),
        library=VECTOR_LIBRARY,
        genome=_repair_genome("T_0001"),
    )
    assert len(plans) == 2
    assert all(p.checking is not None for p in plans)
    # One gene, one check: the two designs point at the same pair.
    assert len({id(p.checking) for p in plans}) == 1


def test_an_expression_document_has_no_edit_to_check():
    with pytest.raises(UnplannedTask):
        checking_primers_for(document(PLASMID))


# --------------------------------------------------------------------------- #
# A plasmid id -> the nicked vector a USER cassette goes into
#
# The 26 nt PacI/Nt.BbvCI linker below is byte identical in pAC572 and pAC573,
# the two deposited USER vectors with a map in FLOW. It is carried here rather
# than read from one, because teemi's test data holds no plasmid map and a test
# of this library should not reach into another repository for one. The
# geometry still comes from the enzyme: the vector is a circle PacI cuts.
# --------------------------------------------------------------------------- #

USER_LINKER = "GCTGAGGGTTTAATTAAGACCTCAGC"


def _user_vector(sequence: str) -> str:
    """A circular plasmid sequence carrying the linker once."""
    return CDS + USER_LINKER + sequence


def test_a_plasmid_resolves_to_the_two_overhangs_a_user_primer_anneals_to():
    """The 9-mers, by name. GGGTTTAAT and GGTCTTAAT are the uracil tails of
    CSN389 and CSN390 in Nodvig 2015 S1 Table with the terminal U written as T,
    so the vector and the primers anybody orders are the same measurement read
    from two sources."""
    nicked = nicked_vector_for("pAC573", library={"pAC573": _user_vector(FLANK)})

    # `.seq` because the vector comes back as a record now, so that a deposited
    # map's features can ride into the product. Same molecule, read one level in.
    assert nicked.seq.ovhg == 9
    assert nicked.seq.watson[-9:] == "GGGTTTAAT"
    assert nicked.seq.crick[-9:] == "GGTCTTAAT"
    assert nicked.seq.three_prime_end() == ("3'", "gggtttaat")
    assert nicked.seq.five_prime_end() == ("3'", "ggtcttaat")
    # Nothing was given to annotate it with, so it carries nothing.
    assert nicked.features == []


def test_a_plasmid_with_no_map_is_named_with_where_to_fetch_it():
    """The answer points at a fetchable file rather than at a defect, and never
    at another plasmid's backbone.

    pDIV298 and not pFC332: the four pFC plasmids this route can actually use
    have maps now, so the one case left is a plasmid named in a document that
    the app would refuse for its nuclease first. The refusal still has to be
    right, because `nicked_vector_for` is reachable on its own.
    """
    with pytest.raises(UnhonouredSetting) as refused:
        nicked_vector_for("pDIV298", library={"pAC573": _user_vector(FLANK)})

    assert refused.value.setting == "plasmid_id"
    assert "pDIV298" in str(refused.value)
    assert ADDGENE_BY_PLASMID["pDIV298"] in str(refused.value)


def test_a_plasmid_absent_from_the_addgene_table_is_still_refused_by_name():
    """No id is invented for one. pAC1935 is a real map in FLOW and no Addgene
    deposit: the authors supplied it."""
    with pytest.raises(UnhonouredSetting) as refused:
        nicked_vector_for("pAC1935", library={})

    assert "pAC1935" in str(refused.value)
    assert "no Addgene id" in str(refused.value)


def test_a_plasmid_whose_cassette_is_occupied_is_refused_rather_than_nicked():
    """pFC334 is the USER product and has no PacI site, because closing the
    product consumed it. Nicking it anyway would plan a cloning step that cannot
    physically happen, and the plan would verify: what gets verified is the
    molecule that was designed."""
    with pytest.raises(UnhonouredSetting) as refused:
        nicked_vector_for("pFC334", library={"pFC334": CDS + FLANK})

    assert refused.value.setting == "plasmid_id"
    assert "pFC334" in str(refused.value)
    assert "PacI" in str(refused.value)


def test_two_paci_sites_are_not_chosen_between():
    two = _user_vector(FLANK + USER_LINKER + FLANK)
    with pytest.raises(UnhonouredSetting) as refused:
        nicked_vector_for("pTWO", library={"pTWO": two})

    assert "2 PacI sites" in str(refused.value)


def test_a_plasmid_without_the_nicking_linker_is_not_quietly_nicked():
    """PacI linearises plenty that Nt.BbvCI cannot nick, and `Nt_Bbc_CI` is
    what says so."""
    with pytest.raises(ValueError, match="No nicking sequence found"):
        nicked_vector_for("pNOLINKER", library={"pNOLINKER": CDS + "TTAATTAA" + FLANK})

    # And it names the field rather than letting the chemistry's own ValueError
    # out, which would be a 500 at the API boundary for a plasmid the user
    # picked legitimately off a screen.
    with pytest.raises(UnhonouredSetting) as refused:
        nicked_vector_for("pNOLINKER", library={"pNOLINKER": CDS + "TTAATTAA" + FLANK})
    assert refused.value.setting == "plasmid_id"


# --------------------------------------------------------------------------- #
# A gd-user document -> one cloned plasmid per guide
#
# pAC573 IS A CHEMISTRY FIXTURE AND NOT AN OFFERABLE RECIPIENT. It is a real
# deposited vector carrying the identical PacI/Nt.BbvCI linker, which is what
# makes it the only sequence anybody has that this route can actually cut. It is
# also the one plasmid the app will never send: `plasmidsFor` offers only
# plasmids whose `nuclease` matches the one chosen, and pAC573's nuclease column
# is blank. So every test below clones into it on purpose, and none of them says
# anything about what the picker offers. Every plasmid the picker DOES offer for
# `gd-user` is refused for want of a map, which the section above pins.
#
# The template is fabricated too, for the reason `_user_template` gives. The
# round trip against the deposited pFC334 was measured outside the suite: 545 bp
# and 424 bp amplicons, an 11,812 bp closed product, and the same two junctions
# asserted here.
# --------------------------------------------------------------------------- #

#: The 37 nt hammerhead core, read off pFC334 7615..7651. Carried rather than
#: derived from flow.py's two primer heads, which is the whole point: the core
#: comes off a deposited map and the heads out of S1 Table, so asserting one
#: against the other is two sources agreeing rather than the module agreeing
#: with itself.
HH_CORE = "CTGATGAGTCCGTGAGGACGAAACGAGTAAGCTCGTC"

#: pFC334's own cassette, which the fabricated template below carries so that a
#: design using any OTHER guide proves its arm and spacer came from the primers:
#: a product carrying these instead would be a product read off the template.
YA_ARM = "TCCGCC"
YA_GUIDE = "GGCGGAGTATCATAACATCG"


def _rc(dna: str) -> str:
    return dna[::-1].translate(str.maketrans("ACGTU", "TGCAA"))


def _user_template() -> str:
    """A stand-in for pFC334, laid out around the four published footprints.

    FABRICATED BETWEEN THEM, and that is not a weakening. Both inner primers
    anneal OUTSIDE the cassette -- the sgRNA 5' primer in the gpdA intron and
    the sgRNA 3' primer in the scaffold -- so the arm, the ribozyme and the
    protospacer are entirely primer tail and the template contributes none of
    them. A template carrying the four annealing sites in the right order and
    orientation therefore amplifies the same two fragments pFC334 does, without
    the suite reaching into another repository for a 17 kb map.

    It carries pFC334's real cassette between the inner two sites, which is the
    part never amplified: that is what makes template bleed-through visible.
    """
    return (
        CDS
        # CSN389's footprint, where the PgpdA fragment starts.
        + "GCGTAAGCTCCCTAATTGGC"
        + UPSTREAM  # stands in for the rest of PgpdA and its intron
        + _rc(USER_ARM_FOOTPRINT)  # the sgRNA 5' primer anneals here
        + YA_ARM + HH_CORE + YA_GUIDE  # never amplified; see above
        + USER_SPACER_FOOTPRINT  # the sgRNA 3' primer anneals here
        + DOWNSTREAM  # stands in for the rest of the scaffold, the HDV and TtrpC
        + _rc("GAGCCAAGAGCGGATTCCTC")  # CSN390's footprint
        + FLANK
    )


def _user_library() -> dict:
    return {"pAC573": _user_vector(FLANK), USER_TEMPLATE: _user_template()}


def _annotated(sequence: str, label: str, span: str, kind: str):
    """The same DNA with one named feature laid over `span`.

    Positioned by finding the subsequence rather than by writing coordinates
    down, so the fixture cannot drift out of register with its own sequence.
    """
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from pydna.dseqrecord import Dseqrecord

    start = sequence.index(span)
    record = Dseqrecord(sequence, circular=True)
    record.features = [
        SeqFeature(
            SimpleLocation(start, start + len(span)),
            type=kind,
            qualifiers={"label": [label]},
        )
    ]
    return record


def _user_maps() -> dict:
    """`_user_library()` as deposited maps, each carrying one named feature.

    The vector's sits in the CDS, well away from the linker the cassette goes
    in at. The template's is laid over a primer FOOTPRINT, which is inside that
    primer's own amplicon by definition, so it has to ride in on the product.
    """
    return {
        "pAC573": _annotated(_user_vector(FLANK), "backbone marker", CDS[:60], "gene"),
        USER_TEMPLATE: _annotated(
            _user_template(), "gRNA scaffold", USER_SPACER_FOOTPRINT, "misc_RNA"
        ),
    }


def test_the_three_fragments_ligate_only_on_complementary_sticky_ends():
    """What makes this a ligation rather than three pieces pushed together.

    THE JOINS ARE MEASURED IN PYDNA'S OWN TERMS, because pydna's assembler is
    what performs them: `sum_is_sticky` is the function `sticky_end_sub_strings`
    asks, so asking it directly is asking the assembler whether it will join a
    pair, and over what length.

    Three joins, 9 nt at each vector end from the nick and 8 nt between the
    amplicons from inside the hammerhead, every one a 3' overhang -- uracil
    excision takes the 5' tail off the top strand and leaves the bottom strand
    standing, which is the other hand from a restriction overhang.

    THE ORDER MATTERS AND IS PART OF THE CLAIM. `sum_is_sticky` reads one
    molecule's 3' end against the next one's 5' end, so a pair that ligates in
    one direction gives 0 in the other; a cassette that assembled either way
    round would be one whose overhangs are palindromic, and these are not.
    """
    from pydna.assembly2 import sticky_end_sub_strings, sum_is_sticky
    from pydna.dseqrecord import Dseqrecord

    from teemi.design.cloning import USER_enzyme

    maps = _user_maps()
    plans, _ = plan_deletion(
        _user(genes=[{"locus_tag": "T_0001", "sgrna_count": 1}]),
        library=_user_library(),
        maps=maps,
        genome=_genome(("T_0001", CDS)),
    )
    cassette = plans[0].cassette
    vector = Dseqrecord(
        nicked_vector_for(cassette.plasmid_id, library=_user_library(), maps=maps)
    )
    upstream = USER_enzyme(cassette.up)
    downstream = USER_enzyme(cassette.dw)

    # Every end single-stranded on the 3' side, and nothing blunt.
    for fragment in (vector, upstream, downstream):
        assert fragment.seq.five_prime_end()[0] == "3'"
        assert fragment.seq.three_prime_end()[0] == "3'"

    joins = ((vector, upstream, 9), (upstream, downstream, 8), (downstream, vector, 9))
    for first, second, overhang in joins:
        assert (
            sum_is_sticky(
                first.seq.three_prime_end(), second.seq.five_prime_end(), False
            )
            == overhang
        )
        # One join and one length, which is what the assembler acts on; the
        # offset it also returns is only where that length sits.
        overlaps = sticky_end_sub_strings(first, second, False)
        assert [length for _, _, length in overlaps] == [overhang]
        # The other way round is not a join at all.
        assert (
            sum_is_sticky(
                second.seq.three_prime_end(), first.seq.five_prime_end(), False
            )
            == 0
        )
        assert sticky_end_sub_strings(second, first, False) == []

    # And the overhangs are the ones the four primers were ordered with, so a
    # plasmid swap that changed them would fail here and not only downstream.
    assert vector.seq.three_prime_end()[1].upper() == USER_VECTOR_FWD[:9].replace(
        "U", "T"
    )


def test_the_cloned_plasmid_carries_the_annotation_of_what_it_was_made_from():
    """The deliverable of this route is a finished map, so the features have to
    survive the nick, the ligation and the closing.

    EVERY FEATURE IS CHECKED BY THE DNA IT EXTRACTS, not by its coordinates. A
    feature that has been shifted keeps its length and its name and points at
    the wrong bases, which no count of features and no comparison of labels
    would catch -- and a map that labels the wrong bases is worse than one that
    labels none, because it reads as knowledge.

    Nothing is shifted in fact: the nick moves no base, it changes which strand
    covers each end, so the cut record's coordinates are already in register.
    This is the test that says so.
    """
    maps = _user_maps()
    plans, _ = plan_deletion(
        _user(genes=[{"locus_tag": "T_0001", "sgrna_count": 1}]),
        library=_user_library(),
        maps=maps,
        genome=_genome(("T_0001", CDS)),
    )
    product = plans[0].cassette.product

    def dna(record, label):
        for feature in record.features:
            if feature.qualifiers.get("label") == [label]:
                return str(feature.extract(record).seq).upper()
        return None

    # The backbone's, from the plasmid the user picked, and the cassette's, off
    # the template the two amplicons came from.
    assert dna(product, "backbone marker") == dna(maps["pAC573"], "backbone marker")
    assert dna(product, "gRNA scaffold") == dna(maps[USER_TEMPLATE], "gRNA scaffold")

    # `source` is the one annotation that would be false here: it spans the
    # deposited circle, and this is a different plasmid.
    assert "source" not in {feature.type for feature in product.features}

    # Named, because the summary page calls this an annotated map and pydna's
    # own placeholders are `name`, `description` and `id`.
    assert product.name == product.id == "pAC573_T_0001_1"
    assert product.description == "gd-user T_0001 guide 1"

    # A library with no map still designs the same molecule, unannotated: the
    # map is what is known about the DNA, not the DNA.
    bare, _ = plan_deletion(
        _user(genes=[{"locus_tag": "T_0001", "sgrna_count": 1}]),
        library=_user_library(),
        genome=_genome(("T_0001", CDS)),
    )
    assert str(bare[0].cassette.product.seq) == str(product.seq)
    assert dna(bare[0].cassette.product, "backbone marker") is None


def _user(**target) -> dict:
    """A deletion document on the method that clones into a chosen plasmid."""
    body = {"plasmid_id": "pAC573"}
    body.update(target)
    return _deletion(**body)


def test_the_two_primer_heads_are_the_hammerhead_read_from_the_other_end():
    """S1 Table against pFC334, which is the transcription this route rests on.

    `USER_ARM_HEAD` is the reverse complement of the core's first 33 bases and
    `USER_SPACER_HEAD` is its last 12, so the two fragments overlap by the 8 nt
    inside the ribozyme that the USER junction between them is made of. Nodvig
    2015 gives the tails as 39 and 32 nt, which is what each head plus its share
    of the guide comes to.
    """
    assert _rc(USER_ARM_HEAD) == HH_CORE[:33]
    assert USER_SPACER_HEAD.replace("U", "T") == HH_CORE[25:]
    # The shared 8 nt, and the uracil that releases it sits at index 7 of both.
    assert HH_CORE[25:33] == "AGTAAGCT"
    assert USER_ARM_HEAD.index("U") == USER_SPACER_HEAD.index("U") == 7
    # 39 and 32, the paper's own two figures.
    assert len(USER_ARM_HEAD) + 6 == 39
    assert len(USER_SPACER_HEAD) + 20 == 32


def test_a_gd_user_document_designs_instead_of_being_refused():
    """The parity bar, as the planned route meets it: two guides is two
    plasmids over one repair, and both close.

    On the real gene the two routes were run side by side outside the suite --
    ANIA_06635, two guides, 500 bp arms, FLOW's own primer_len_max of 100 and
    offline -- and gave two feasible designs each, the same two spacers and
    byte-identical arms. Here the genome is injected so nothing fetches one.
    """
    plans, notes = plan_deletion(
        _user(
            genes=[{"locus_tag": "T_0001", "sgrna_count": 2}],
            repair={"kind": "arms", "arm_length_bp": 150},
        ),
        library=_user_library(),
        genome=_repair_genome("T_0001"),
    )

    assert len(plans) == 2
    assert all(plan.result.feasible for plan in plans)
    assert all(plan.cassette.feasible for plan in plans)
    assert all(plan.cassette.product.circular for plan in plans)
    # TWO MOLECULES, ONE BACKBONE, ONE REPAIR. More guides is more plasmids,
    # and a plasmid_id is what the user picked once for the document.
    assert len({plan.cassette.plasmid_id for plan in plans}) == 1
    assert len({id(plan.repair) for plan in plans}) == 1
    assert len({str(plan.cassette.product.seq) for plan in plans}) == 2
    assert plans[0].repair.kind == "arms"
    assert any("Nt.BbvCI" in note for note in notes)


def test_the_repair_is_the_one_the_other_method_gets():
    """`repairs_for` is method-agnostic and this is what says so: ONE document
    down both routes puts back the same two arms, primers included.

    One document and not two alike, because the arm primers are designed at the
    assembly block's own Tm -- two documents differing only in that block give
    the same arm DNA off different primers, which would make this test pass for
    the wrong reason or fail for an uninteresting one.
    """
    asked = dict(
        genes=[{"locus_tag": "T_0001", "sgrna_count": 1}],
        repair={"kind": "arms", "arm_length_bp": 150},
    )
    invivo = _invivo(**asked)
    user = copy.deepcopy(invivo)
    user["method"] = "gd-user"
    user["target"]["plasmid_id"] = "pAC573"

    genome = _repair_genome("T_0001")
    user_plans, _ = plan_deletion(user, library=_user_library(), genome=genome)
    invivo_plans, _ = deletion_specs(
        invivo, library=VECTOR_LIBRARY, genome=genome
    )

    def arms(plan):
        return [
            (arm.name, str(arm.amplicon.seq), str(arm.forward.seq), str(arm.reverse.seq))
            for arm in plan.repair.arms
        ]

    assert arms(user_plans[0]) == arms(invivo_plans[0])
    assert [p.guide.spacer for p in user_plans] == [p.guide.spacer for p in invivo_plans]


def test_the_product_rebuilds_the_linker_either_side_of_the_insert():
    """The round trip. pFC334's two measured junctions are `GCTGAGGGTTTAAT`
    into the insert and the insert into `ATTAAGACCTCAGC` -- the 26 nt linker
    with its PacI site consumed -- and a 9 nt tail is what reproduces them. An
    8 nt one leaves a base of the linker behind at each end.
    """
    plans, _ = plan_deletion(
        _user(genes=[{"locus_tag": "T_0001", "sgrna_count": 1}]),
        library=_user_library(),
        genome=_genome(("T_0001", CDS)),
    )
    product = str(plans[0].cassette.product.seq).upper()
    # Read on a doubled sequence, because a circle has no first base and either
    # junction may sit across the origin the record was written down from.
    doubled = product + product

    assert "GCTGAGGGTTTAAT" + "GCGTAAGCTCCC" in doubled
    assert "GAGGAATCCGCTCTTGGCTC" + "ATTAAGACCTCAGC" in doubled
    # The site itself is gone: closing the product consumed it, which is why
    # pFC334 cannot be a recipient.
    assert "TTAATTAA" not in doubled


def test_the_arm_in_the_product_belongs_to_the_guide_in_front_of_it():
    """THE INVARIANT, and the only check that catches an arm from another guide.

    Six bases of the hammerhead are the reverse complement of the guide's own
    first six -- Nodvig 2015's "6 bp inverted repeat of the 5'-end of the
    protospacer, which needs to be present in the HH sequence, where it serves
    to complete the HH cleavage site". Get it from a different guide and the
    ribozyme does not cleave at this guide's 5' end, the plasmid still closes,
    and nothing else in the output says so.
    """
    plans, _ = plan_deletion(
        _user(
            genes=[{"locus_tag": "T_0001", "sgrna_count": 3}],
            repair={"kind": "none"},
        ),
        library=_user_library(),
        genome=_genome(("T_0001", CDS)),
    )
    assert len(plans) == 3
    assert len({plan.guide.spacer for plan in plans}) == 3

    for plan in plans:
        product = str(plan.cassette.product.seq).upper()
        doubled = product + product
        assert doubled.count(HH_CORE) == 2, "one ribozyme, or the layout moved"
        at = doubled.index(HH_CORE)
        assert doubled[at - 6 : at] == _rc(plan.guide.spacer[:6])
        assert doubled[at + len(HH_CORE) : at + len(HH_CORE) + 20] == plan.guide.spacer
        # And none of it was read off the template, which carries pFC334's own
        # arm and protospacer between the two inner footprints.
        assert YA_GUIDE not in doubled
        assert doubled[at - 6 : at] != YA_ARM


def test_the_two_vector_facing_primers_are_bought_once_for_the_whole_run():
    """Four oligos a guide, two of which touch no guide: the order sheet is two
    universal rows over a pair per plasmid."""
    plans, _ = plan_deletion(
        _user(genes=[{"locus_tag": "T_0001", "sgrna_count": 2}]),
        library=_user_library(),
        genome=_genome(("T_0001", CDS)),
    )
    sheet = deletion_primer_dataframe(plans)
    assert len(sheet) == 6
    universal = sheet[sheet["plasmids"] == 2]
    assert set(universal["sequence(5'-3')"]) == {USER_VECTOR_FWD, USER_VECTOR_RV}
    assert list(sheet["plasmids"]) == [2, 2, 1, 1, 1, 1]
    # The uracil survives onto the sheet, because it is what gets ordered.
    assert all("U" in oligo for oligo in sheet["sequence(5'-3')"])
    # And the four per design are the four, named so a bench can tell them apart.
    assert len(set(sheet["primer_name"])) == 6


def test_each_designed_primer_is_the_published_one_with_its_own_guide_in_it():
    """CSN414 and CSN416's shape, with the guide's bases where the paper puts
    them: six in the 5' primer and all twenty in the 3' one."""
    plans, _ = plan_deletion(
        _user(genes=[{"locus_tag": "T_0001", "sgrna_count": 1}]),
        library=_user_library(),
        genome=_genome(("T_0001", CDS)),
    )
    cassette = plans[0].cassette
    spacer = plans[0].guide.spacer
    assert str(cassette.up.reverse_primer.seq) == (
        USER_ARM_HEAD + spacer[:6] + USER_ARM_FOOTPRINT
    )
    assert str(cassette.dw.forward_primer.seq) == (
        USER_SPACER_HEAD + spacer + USER_SPACER_FOOTPRINT
    )
    assert str(cassette.up.forward_primer.seq) == USER_VECTOR_FWD
    assert str(cassette.dw.reverse_primer.seq) == USER_VECTOR_RV
    assert [str(primer.seq) for primer in cassette.primers] == [
        USER_VECTOR_FWD,
        USER_ARM_HEAD + spacer[:6] + USER_ARM_FOOTPRINT,
        USER_SPACER_HEAD + spacer + USER_SPACER_FOOTPRINT,
        USER_VECTOR_RV,
    ]


def test_the_three_overhangs_are_the_ones_the_enzymes_leave():
    """`USER_enzyme` builds its Dseq without stating an ovhg and lets pydna
    infer one. It infers correctly today; this is what says so the day the
    inference moves, rather than the chemistry going quietly wrong."""
    from teemi.design.cloning import USER_enzyme

    plans, _ = plan_deletion(
        _user(genes=[{"locus_tag": "T_0001", "sgrna_count": 1}]),
        library=_user_library(),
        genome=_genome(("T_0001", CDS)),
    )
    cassette = plans[0].cassette
    up, dw = USER_enzyme(cassette.up), USER_enzyme(cassette.dw)

    # Against the vector: the complements of GGGTTTAAT and GGTCTTAAT.
    assert up.seq.five_prime_end() == ("3'", "attaaaccc")
    assert dw.seq.three_prime_end() == ("3'", "attaagacc")
    # And between the two amplicons: the 8 nt inside the ribozyme, complementary.
    assert up.seq.three_prime_end() == ("3'", "agtaagct")
    assert dw.seq.five_prime_end() == ("3'", "agcttact")


def test_a_document_that_has_not_picked_a_plasmid_yet_is_refused_by_field():
    """FLOW's schema on `plasmid_id`: "Null is a real answer: the plasmid is
    chosen late and a document may legitimately not carry one". So this is a
    design in progress rather than a malformed document, and the answer names
    the field the app can light up instead of a path into the body."""
    with pytest.raises(UnhonouredSetting) as refused:
        plan_deletion(
            _deletion(genes=[{"locus_tag": "T_0001", "sgrna_count": 1}]),
            library=_user_library(),
            genome=_genome(("T_0001", CDS)),
        )
    assert refused.value.setting == "plasmid_id"
    assert "gd-user" in str(refused.value)


def test_the_cassette_is_not_built_around_a_guide_its_scaffold_cannot_serve():
    """The 3' primer's footprint is 28 nt of the SpCas9 scaffold, so a Cas12a
    spacer in front of it is a working Cas9 scaffold behind a guide that cannot
    use it -- and the plasmid closes, because what closes is what was designed.
    It runs before the map is resolved, so it is the refusal every Cpf1 and
    MAD7 `gd-user` document gets today, not one waiting for a map to land."""
    with pytest.raises(UnhonouredSetting) as refused:
        plan_deletion(
            _user(nuclease="Cpf1/Cas12a", genes=[{"locus_tag": "T_0001", "sgrna_count": 1}]),
            library=_user_library(),
            genome=_genome(("T_0001", CDS)),
        )
    assert refused.value.setting == "nuclease"
    assert "Cpf1/Cas12a" in str(refused.value)


def test_a_cas12a_site_does_not_slip_past_a_check_that_reads_the_nuclease():
    """The refusal above reads `target.nuclease`, and `diversify` does not take
    its guide from the nuclease: it reads one out of the library by `site_ids`.
    So a document declaring Cas9 and naming `PS_CAS12A_A1`, which FLOW curates
    at 23 nt off Dahlmann 2025, used to build a closed plasmid carrying that
    spacer in front of the 28 nt SpCas9 scaffold, feasible and undiagnosed.
    Most of the Cas12a and MAD7 protospacers FLOW curates are 21 to 23 nt, so
    the length is checked rather than the field the length came from."""
    with pytest.raises(UnhonouredSetting) as refused:
        plan_deletion(
            _user(route="diversify", site_ids=["PS_CAS12A_A1"], genes=[]),
            library={
                **_user_library(),
                "PS_CAS12A_A1": "AGCAGCTGCTGGACCATCACAAC",
            },
        )
    # The site, not the nuclease: Cas9 is what the user correctly declared.
    assert refused.value.setting == "site_ids"
    assert "PS_CAS12A_A1" in str(refused.value)
    assert "23 nt" in str(refused.value)


def test_the_template_the_fragments_come_from_is_named_when_it_is_missing():
    """Both fragments are amplified from pFC334, in the paper's own words, so
    its absence is a missing part rather than a missing setting."""
    with pytest.raises(UnknownPart) as missing:
        plan_deletion(
            _user(genes=[{"locus_tag": "T_0001", "sgrna_count": 1}]),
            library={"pAC573": _user_vector(FLANK)},
            genome=_genome(("T_0001", CDS)),
        )
    assert missing.value.part_id == USER_TEMPLATE
    assert "gd-user" in str(missing.value)


def test_a_cloned_plasmid_carries_no_spec_and_says_so_by_being_empty():
    """`gd-invivo` has junctions to plan and carries a DesignSpec; `gd-user`
    clones at overhangs the enzyme fixes and has nothing for `plan` to decide.
    An empty `spec` is that fact, not an oversight, and so are the other three
    fields a planner fills by searching -- and `guide_dataframe` still fills
    its `feasible` column, because the result in `result` answers it.

    THE MOLECULES ARE IN `cassette` AND THE PAPERWORK IN `result`. A backend
    asks a result for `to_dict`, `designs`, `summary` and `spec`, so `result`
    carries the class that has them; the UserCassette the measurements were
    taken on is beside it, and is not a DesignResult and does not imitate one.
    """
    plans, _ = plan_deletion(
        _user(genes=[{"locus_tag": "T_0001", "sgrna_count": 1}]),
        library=_user_library(),
        genome=_genome(("T_0001", CDS)),
    )
    assert plans[0].spec is None
    assert isinstance(plans[0].cassette, UserCassette)
    result = plans[0].result
    assert not isinstance(result, UserCassette)
    assert result.spec is None
    assert (result.footprints, result.junctions, result.diagnostics) == ((), (), ())
    assert result.ordered == ()
    sheet = guide_dataframe(plans)
    assert list(sheet["feasible"]) == [True]
    assert list(sheet["spacer"]) == [plans[0].guide.spacer]


def test_the_cloned_result_measures_its_oligos_and_searches_for_nothing():
    """Every number on a `gd-user` row is read off a sequence, and the four
    fields a planner fills by searching are empty.

    The annealing temperature is the one a bench sets, so it has to come from
    the FOOTPRINTS and not from the tailed oligos, which run 13 to 17 C hotter
    -- `worklist_by_ta.csv` is the file somebody follows. The footprints
    themselves were not chosen: each is where that oligo anneals on pFC334.
    """
    from teemi.design.combinatorial.design import oligo_structures
    from teemi.design.combinatorial.tm import CONDITIONS, local_ta

    plans, _ = plan_deletion(
        _user(genes=[{"locus_tag": "T_0001", "sgrna_count": 1}]),
        library=_user_library(),
        genome=_genome(("T_0001", CDS)),
    )
    result = plans[0].result
    by_sequence = {primer.sequence: primer for primer in result.primers}
    assert len(by_sequence) == 4

    # The footprint of each: the 20 nt 3' of the uracil for the two universal
    # oligos, and the named constant for the two that carry the guide, whose
    # uracil sits inside the head and would cut them in the wrong place.
    cassette = plans[0].cassette
    spacer = plans[0].guide.spacer
    assert {primer.sequence: primer.footprint for primer in result.primers} == {
        USER_VECTOR_FWD: "GCGTAAGCTCCCTAATTGGC",
        USER_VECTOR_RV: "GAGCCAAGAGCGGATTCCTC",
        USER_ARM_HEAD + spacer[:6] + USER_ARM_FOOTPRINT: USER_ARM_FOOTPRINT,
        USER_SPACER_HEAD + spacer + USER_SPACER_FOOTPRINT: USER_SPACER_FOOTPRINT,
    }
    # Each footprint is really the molecule's own 3' end, which is what makes it
    # the annealing region rather than a label.
    for primer in result.primers:
        assert primer.sequence.endswith(primer.footprint)
        assert "U" in primer.sequence, "the uracil is what gets ordered"
        assert "U" not in primer.footprint

    # Ta off the FOOTPRINT pair, and the tailed oligos' own Tm never what it
    # was taken from: the tails add 9 to 33 nt and run the oligo hotter.
    by_id = {primer.id: primer for primer in result.primers}
    for pcr in result.pcrs:
        forward, reverse = by_id[pcr.forward_id], by_id[pcr.reverse_id]
        assert pcr.temperatures.ta_from_footprints == local_ta(
            forward.footprint, reverse.footprint
        )
        assert pcr.temperatures.footprint_tm_forward.celsius < (
            pcr.temperatures.oligo_tm_forward.celsius
        )
        assert pcr.footprint_len_forward == len(forward.footprint)
        assert pcr.primer_len_forward == len(forward.sequence)

    # PRIMER3 CANNOT READ A URACIL: it answers for `...AAU...` exactly as it
    # answers for `...AAN...`, a structure for a molecule with a hole in it. So
    # the structures are the thymine-written molecule's, which is the one that
    # anneals, and NOT the uracil-written one primer3 would misread.
    fwd = by_sequence[USER_VECTOR_FWD]
    assert fwd.structures == oligo_structures(
        USER_VECTOR_FWD.replace("U", "T"), CONDITIONS
    )
    assert fwd.structures != oligo_structures(USER_VECTOR_FWD, CONDITIONS)

    # THE ROW AND THE REACTION HAVE TO AGREE ABOUT THE SAME OLIGO. Both the
    # primer's `anneal_ta` and the percentage folded at it are read at the
    # temperature `worklist_by_ta.csv` sends to the block, so a row scored at
    # its own Tm instead would put two different answers for one tube in two
    # files of the same build folder, and neither would be wrong on its face.
    for pcr in result.pcrs:
        pair = (by_id[pcr.forward_id], by_id[pcr.reverse_id])
        ta = pcr.temperatures.ta_from_footprints.celsius
        assert [primer.anneal_ta for primer in pair] == [ta, ta]

        # Both of these are the WORSE of the pair, which is what their names
        # promise and what makes a flag read as the reaction rather than as one
        # of its two tubes. Stated as a bound and a membership, because `min`
        # and `max` here would only be the code again.
        dgs = [primer.structures.homodimer_dg for primer in pair]
        assert pcr.homodimer_dg_worst in dgs
        assert all(pcr.homodimer_dg_worst <= dg for dg in dgs)
        folded = [primer.structures.folded_at(ta) for primer in pair]
        assert pcr.hairpin_folded_at_ta in folded
        assert all(pcr.hairpin_folded_at_ta >= each for each in folded)

    # Four oligos, four labels. A label is how the order sheet and both plate
    # workbooks name a tube, so two rows sharing one is four wells called p001.
    assert len({primer.label for primer in result.primers}) == 4

    # Nothing was searched, tuned or scored, and the emptiness says so.
    assert (result.spec, result.footprints, result.junctions) == (None, (), ())
    assert result.ordered == result.diagnostics == ()
    assert all(primer.violations == () for primer in result.primers)
    assert all(pcr.violations == () for pcr in result.pcrs)
    assert not result.summary().startswith("no design")
    assert len(cassette.primers) == 4


def test_the_closed_plasmid_is_checked_against_the_pieces_it_was_made_of():
    """`looped` refuses a join that does not fit, so what is left to check is
    that nothing was lost or doubled in the joins it accepted.

    Three molecules of known length at three overhangs of known length come to
    one number; the product measures another. The two agreeing is the only
    expectation on this route that is not read off the product itself, which is
    why `expected_bp` is arithmetic on the pieces and not a copy of
    `observed_bp`.
    """
    from teemi.design.cloning import USER_enzyme

    plans, _ = plan_deletion(
        _user(genes=[{"locus_tag": "T_0001", "sgrna_count": 1}]),
        library=_user_library(),
        genome=_genome(("T_0001", CDS)),
    )
    cassette = plans[0].cassette
    nicked = nicked_vector_for("pAC573", library=_user_library())
    up, dw = USER_enzyme(cassette.up), USER_enzyme(cassette.dw)

    (variant,) = plans[0].result.variants
    # 9, 8 and 9: the two Nt.BbvCI overhangs and the one inside the ribozyme.
    assert variant.verification.expected_bp == (
        len(nicked) + len(up) + len(dw) - (9 + 8 + 9)
    )
    assert variant.verification.observed_bp == len(cassette.product)
    assert variant.verification.verdict == "verified"
    assert variant.verification.n_products == 1
    assert variant.length_bp == len(cassette.product)
    # The construct is kept, which is what makes a build writable: `designs`
    # returns only the variants whose construct is there.
    assert len(plans[0].result.designs) == 1
    assert variant.construct is cassette.product


def test_a_cloned_build_writes_the_whole_folder_and_promises_no_spec(tmp_path):
    """The deliverable. `write_bundle` is written against a planned result, and
    this is what says a cloned one comes out of it whole.

    `07_spec.json` is absent because there is no spec, which is the same thing
    `test_a_bundle_without_a_spec_does_not_promise_one` pins for a refused
    design. What is NOT the same is the summary: that one stopped before
    anything existed and its page says so, while this one closed and verified,
    so "no design" would be false on it.
    """
    from teemi.design.combinatorial.export import BUNDLE_PATHS, write_bundle

    plans, _ = plan_deletion(
        _user(genes=[{"locus_tag": "T_0001", "sgrna_count": 1}]),
        library=_user_library(),
        genome=_genome(("T_0001", CDS)),
    )
    folder = write_bundle(plans[0].result, tmp_path / "build")

    assert not (folder / BUNDLE_PATHS["spec"]).exists()
    summary = (folder / BUNDLE_PATHS["summary"]).read_text()
    assert not summary.startswith("no design")
    assert "4 distinct oligos" in summary
    # No `Objective`, so the bases are given and no price is: a figure would be
    # an oligo price nobody set.
    assert "bases\n" in summary and "DKK" not in summary

    primers = (folder / BUNDLE_PATHS["primers"] / "primers.csv").read_text()
    assert primers.count("\n") == 5, "a header and the four oligos"
    # The file a bench follows, with the temperature it is followed at.
    worklist = (folder / BUNDLE_PATHS["pcrs"] / "worklist_by_ta.csv").read_text()
    assert worklist.count("\n") == 3
    assert "primer specific" not in worklist
    # AN ASSEMBLY FIGURE, because the ligation goes through pydna's assembler:
    # `Dseqrecord.figure` reads off the `source` an `Assembly` sets, so the file
    # is written and the layout names it, as it does for `gd-invivo`.
    assert [
        path.name for path in sorted((folder / BUNDLE_PATHS["constructs"]).iterdir())
    ] == [
        "00_all_constructs.gb",
        "assemblies.txt",
        "c001_T_0001_1.gb",
        "constructs.csv",
    ]
    assert "assemblies.txt" in (folder / BUNDLE_PATHS["layout"]).read_text()
    # AND IT IS A FIGURE RATHER THAN THE SEQUENCE. The fallback `figure` prints
    # the whole molecule, so the three fragment names and the two overhang
    # lengths between them are what say an assembler wrote this.
    figure = (folder / BUNDLE_PATHS["constructs"] / "assemblies.txt").read_text()
    assert "937 bp  circular" in figure
    assert "PgpdA side" in figure and "sgRNA side" in figure
    assert len(figure) < 937, "a figure, not a dump of the sequence"
    # The construct table is NOT empty beside the map it describes: the four
    # columns that are the variant's own survive without a spec to head the
    # per-position ones.
    constructs = (folder / BUNDLE_PATHS["constructs"] / "constructs.csv").read_text()
    assert constructs.splitlines()[0] == "construct,variant_id,length_bp,assembly"
    assert constructs.splitlines()[1].startswith("c001,T_0001_1,937,verified")
