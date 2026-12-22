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

"""Combinatorial DNA assembly library planning.

A JSON design spec in, a verified primer and PCR plan out::

    import teemi.design.combinatorial as cb
    from teemi.design.combinatorial.sources import SourceResolver

    result = cb.plan(spec, sources=SourceResolver(base_dir=repo), offline=True,
                     include_designs=True)
    result.raise_for_status()
    cb.primer_dataframe(result)
    cb.write_genbank_files(result.designs, out_dir)

The biology, in the order it happens:

1. **Footprints** come from one ``pydna.design.primer_design`` call per part,
   with NEB as the Tm function and the local model as pydna's cheap first
   estimate.  They are immutable afterwards.
2. **Overhangs** are split, not resized: at a junction with homology ``L`` the
   downstream forward primer carries the upstream part's last ``t_f`` bases and
   the upstream reverse primer the reverse complement of the downstream part's
   first ``t_r``, with ``t_f + t_r = L`` exactly.  Only the split is searched.
3. **Secondary structure** comes from primer3 and only from primer3, on the
   complete tailed oligo, never for a Tm.
4. **Temperatures** come from the local pydna models during the search and from
   one batched NEB request for the authoritative numbers.  The annealing
   temperature is always derived from the **footprint** pair.
5. **Verification** reconstructs the amplicons, assembles them with pydna and
   compares strand- and rotation-invariantly against the intended construct.

One number from one engine is never checked against a limit calibrated for
another: a temperature is a
:class:`~teemi.design.combinatorial.tm.Tm` carrying its engine and having no
arithmetic, and a recorded breach has to name the single source behind both
sides.

The legacy :class:`teemi.design.combinatorial_design.DesignAssembly` is
untouched and still available.

Module map::

    flow.py       FLOW's design document as the input boundary
    spec.py       the backend's own spec: the policy FLOW never sends
    sources.py    part sources -> Dseqrecord; the untrusted-input boundary
    tm.py         Tm and Ta, each tagged with the engine behind it
    design.py     footprints, the split sweep, variants, PCR checks
    simulate.py   assemble it and compare with the intended construct
    report.py     plan(), the result, the three tables
    export.py     the file-writing edge: the bundle, GenBank, figures
    idt.py        the order sheet as a vendor's form: IDT tubes and plates
"""

from teemi.design.combinatorial.design import Diagnostic, Violation
from teemi.design.combinatorial.flow import (
    FlowDocument,
    UndecidedPosition,
    UnhonouredSetting,
    UnknownPart,
    UnplannedTask,
    checking_primers_for,
    deletion_primer_dataframe,
    deletion_specs,
    guide_dataframe,
    from_flow,
    guides_for,
    plan_deletion,
    plan_flow,
    repairs_for,
)
from teemi.design.combinatorial.export import (
    ALL_CONSTRUCTS,
    bundle_layout,
    BUNDLE_PATHS,
    build_summary,
    construct_maps,
    constructs_genbank,
    spec_json,
    write_assembly_figures,
    write_bundle,
    write_bundle_zip,
    write_genbank_files,
)
from teemi.design.combinatorial.idt import (
    plate_frames,
    primers_fasta,
    tube_frame,
)
from teemi.design.combinatorial.report import (
    DesignResult,
    InfeasibleDesignError,
    pcr_dataframe,
    pcr_worklist_dataframe,
    plan,
    primer_dataframe,
    primer_uses_dataframe,
    synthetic_fragment_dataframe,
    synthetic_fragments_fasta,
    variant_overview_dataframe,
)
from teemi.design.combinatorial.simulate import Verification
from teemi.design.combinatorial.sources import SourceError, SourceResolver
from teemi.design.combinatorial.spec import DesignSpec, json_schema, load_spec

__all__ = [
    "plan",
    "DesignResult",
    "InfeasibleDesignError",
    "variant_overview_dataframe",
    "primer_dataframe",
    "primer_uses_dataframe",
    "pcr_dataframe",
    "pcr_worklist_dataframe",
    # The second order: what to BUY as dsDNA rather than amplify.  Beside the
    # oligo tables and not inside them, because it is a different purchase.
    "synthetic_fragment_dataframe",
    "synthetic_fragments_fasta",
    "tube_frame",
    "plate_frames",
    "primers_fasta",
    "constructs_genbank",
    "construct_maps",
    "ALL_CONSTRUCTS",
    "write_genbank_files",
    "write_assembly_figures",
    "write_bundle",
    "write_bundle_zip",
    "build_summary",
    "BUNDLE_PATHS",
    "bundle_layout",
    "spec_json",
    "DesignSpec",
    "load_spec",
    "json_schema",
    "SourceResolver",
    "SourceError",
    "Diagnostic",
    "Violation",
    "Verification",
    "FlowDocument",
    "from_flow",
    "plan_flow",
    "UndecidedPosition",
    "UnknownPart",
    # The gene deletion half: guides and repair separately, both together as
    # specs, and the planned designs. `plan_deletion` is a second entry point
    # rather than a branch of `plan_flow` because one deletion document gives
    # one design per guide, and `plan_flow` promises one result.
    "checking_primers_for",
    "deletion_primer_dataframe",
    "deletion_specs",
    "guide_dataframe",
    "guides_for",
    "plan_deletion",
    "repairs_for",
    "UnhonouredSetting",
    "UnplannedTask",
]
