History
-------

1.5.0 (2026-12-30)
~~~~~~~~~~~~~~~~~~

- ``plan_deletion`` now designs the ``gd-user`` method beside ``gd-invivo``: a
  gene deletion cloned by uracil excision, the way Nodvig 2015 does it. Each
  guide becomes one plasmid rather than one assembly -- a PacI linearised,
  Nt.BbvCI nicked recipient out of pFC330 to pFC333, and two amplicons off
  pFC334 whose uracil tails anneal to the overhangs the nick leaves. Four
  oligos per design, two of them the universal CSN389 and CSN390 and two
  carrying the guide. ``DeletionPlan`` gained a ``cassette`` field, appended
  last so positional construction of the six older fields is untouched.
- THE RGR CASSETTE IS COMPUTED PER GUIDE AND CANNOT BE A PART. Six bases of the
  hammerhead ribozyme are the reverse complement of the guide's own first six,
  so the ribozyme that cleaves at a guide's 5' end is a different molecule for
  every guide; no fixed part list can express it, which is why this route
  builds the element rather than looking one up. The two amplicons overlap by
  ``AGTAAGCT``, eight bases inside the hammerhead, which is where the paper
  splits them.
- ``nicked_vector_for`` resolves a plasmid id to the vector a USER cassette
  goes into, taking the deposited map where the caller has one and the bare
  sequence otherwise. Given a map it hands back an annotated ``Dseqrecord``, so
  the finished plasmid carries the recipient's own features and not only the
  cassette's: the nick moves no base, it changes which strand covers each end,
  so the cut record's coordinates are already in register and nothing is
  shifted. ``source`` is dropped, since it spans the deposited circle and the
  product is no longer that circle.
- A PLASMID WITH NO SEQUENCE IS REFUSED BY NAMING THE DEPOSIT TO FETCH.
  ``ADDGENE_BY_PLASMID`` is what the refusal reads, because an id a reader can
  act on is a better answer than a defect, and no id is invented for a plasmid
  the table does not carry.
- The three fragments are ligated by ``pydna.assembly2.Assembly`` with
  ``algorithm=sticky_end_sub_strings``, not concatenated with ``+``. Both give
  the same molecule; only the assembler records itself as the record's
  ``source``, which is what ``Dseqrecord.figure`` reads, so going through it is
  what puts a figure of the three pieces in the build folder instead of a dump
  of the whole sequence. ``limit=False`` refuses a partial annealing and
  ``use_all_fragments=True`` refuses a path that leaves a fragment out. The
  homology search ``gd-invivo`` uses is still no good here -- it looks for a
  shared stretch anywhere in either molecule and does not terminate in 120 s on
  a 15 kb vector -- but that is the algorithm and not the class: comparing the
  two overhangs costs 31 ms.
- ``Nt_Bbc_CI`` now CHECKS the seven bases it strips, where it checked six.
  Checking six and stripping seven accepted a linker one base off in either
  half and nicked it anyway: ``TAAACC`` and ``TTTAAT`` both still hold on
  ``GCTGAAGGTTTAATTAAGACCTCAGC``, and the vector came back carrying
  ``AGGTTTAAT`` where the ordered primers carry ``GGGTTTAAT``. The bases that
  are verified and the bases that are stripped are now the same bases, and
  crick's 5' end is the far end of the molecule, so the two released 7-mers pin
  both ends of the linker.
- ``USER_enzyme`` RAISES for a primer carrying no uracil, naming the primer.
  ``str.find`` answers -1 for one without, which sliced from index 0 and handed
  back the amplicon undigested, blunt and unflagged -- a wrong molecule that
  reads as a right one, since nothing downstream can tell a blunt end that was
  meant to be blunt from one that lost its overhang there.
- A spacer this cassette cannot carry is refused on the field that chose it. The
  scaffold is SpCas9's, so a Cas12a or MAD7 document is refused on ``nuclease``,
  and a guide whose own length or PAM belongs to another enzyme is refused on the
  guide rather than quietly assembled -- including one arriving through
  ``diversify``, which the nuclease field cannot see.
- The route returns a ``DesignResult``, the same class ``plan`` returns, with
  the fields nothing searched or scored left empty: four ``PrimerRecord``s, two
  ``PcrRecord``s and one ``VariantPlan`` carrying the closed plasmid, and no
  spec, footprints, junctions or ordered parts. A cloned plasmid that cannot be
  put on a wire or into a build folder is a design nobody can order, so it is
  handed back in the shape every consumer already reads.

1.4.1 (2026-12-22)
~~~~~~~~~~~~~~~~~~

- The IDT order sheet now writes each oligo's synthesis scale from its own
  length, instead of ``25nm`` on every row. IDT's 25 nmol scale synthesises
  15-60 bases, so every oligo longer than 60 nt was going out on a row IDT
  cannot fill -- a tailed junction primer passes 60 nt routinely, and such an
  order comes back as a question days later rather than failing where it was
  built. ``idt.IDT_SCALES`` is the ladder it chooses from, read off IDT's own
  order page on 2026-11-25 and cited there with the URL: ``25nm`` 15-60 bases,
  ``100nm`` 10-90, ``250nm`` 5-100. The first range that CONTAINS the length
  wins rather than the first whose cap clears it, because a minimum is as much
  part of a range as a maximum: a 12-mer is not orderable at 25 nmol, which
  starts at 15, so a short oligo moves UP to ``100nm``. No shipped fixture has
  an oligo over 59 nt, which is why one hard-coded code was right for every
  design in the test suite and wrong for the first long one anybody ordered; a
  test now asserts the fixtures stay inside the smallest scale, so it fails if
  that stops being true. Nothing is priced differently --
  ``objective.price_per_base`` and ``DesignResult.price`` are untouched, and a
  scale says what IDT will make, not what the design is charged for.
- An oligo past 100 nt now RAISES rather than going out at a scale that cannot
  hold it, so a bundle containing one is not written at all. 100 nt is the
  longest any standard scale takes (``idt.IDT_STANDARD_MAX``); past it an
  oligo needs an Ultramer, a different product this sheet cannot order. An
  oligo under 5 nt raises for the same reason at the other end of the ladder.
  The message names the oligo, because a length on its own does not say which
  tube to go and look at in a sixteen-oligo order.
- ``write_bundle``, ``write_bundle_zip`` and ``build_summary`` take ``scale=``,
  IDT's code for one scale to put on every row, for a caller who needs more
  DNA than a PCR does or the purification only the larger scales offer -- IDT
  offers none at all at 25 nmol. Omitted, each oligo's length chooses, which
  is the behaviour above. Given a code the ladder lists, it is CHECKED against
  the order's lengths and refused if any oligo falls outside it, because a
  caller can write the same unfillable cell a hard-coded default did. A code
  the ladder does not list -- an Ultramer scale, a modified oligo's -- goes
  through unchecked, since refusing every code this module has not been taught
  would be the worse failure. ``01_SUMMARY.txt``'s "as tubes" line now reports
  the mix it actually wrote, ``13 at 25nm, 3 at 100nm``, where it used to name
  a single code; an order that really is all one scale reads as it did.
  ``idt.DEFAULT_SCALE`` is now read off the foot of the ladder rather than
  written out again, and means the smallest scale rather than the scale every
  row gets.
- A hairpin whose stem closes over a primer's 3' end is now REPORTED, as a
  ``warning`` diagnostic with code ``hairpin_blocks_3prime``. The tables have
  carried a ``hairpin_blocks_3prime`` column since the structure numbers
  landed, but no bound reads it, so a primer whose 3' end sits inside a stem
  was marked in the primer and PCR tables and silent in the diagnostics --
  while ``01_SUMMARY.txt`` named every one of them under "worth a second look"
  with no threshold at all. The two surfaces disagreed about the same primer.
  It is gated on the share of molecules holding the stem at the Ta that oligo
  will actually see, which is ``PrimerRecord.anneal_ta``, the coolest of its
  uses and so the most folded it ever gets. Ungated it fires on stems melting
  thirty degrees under Ta, which is real geometry over a population that is not
  there. The column still marks every one of them, gate or no gate.
- ``design.FOLDED_SHARE_WORTH_SAYING`` is that gate, a quarter, which
  ``export.py``'s folded listing was already using as a literal and now shares.
  It is NOT a bound: nothing is rejected for it and no spec can set it, which
  is why it sits beside ``folded_fraction`` rather than in ``Constraints``.
  Nothing a design produces changes -- no sequence, no number, no verdict --
  only the diagnostics list gains entries. It is deliberately not nested with
  ``hairpin_tm_vs_anneal``: that bound compares the stem against the primer's
  OWN footprint, while the folded share is read at the pair's Ta, which the
  cooler footprint sets, so a stem melting below its own primer can still hold
  a third of the molecules at the temperature the reaction runs at.

1.4.0 (2026-12-22)
~~~~~~~~~~~~~~~~~~

.. warning::

   **Three defaults change results, and nothing raises to say so.** A design
   planned with 1.3.0 or earlier does not match what this release produces from
   the same inputs, in three ways, and one of them reaches the oligos you would
   order. The homodimer and heterodimer ΔG floors moved from -6.0 to -9.0, so a
   primer flagged for a self-dimer before may come back unflagged: measured on
   ``tests/files_for_testing/combinatorial_spec_optimized_overhang.json`` the
   two terminal homodimers are -8.07 and -6.31 kcal/mol, so both were flagged
   and neither is now, and no primer sequence in that library changed. The GC
   band widened from 0.25-0.75 to 0.2-0.8, and this one DOES change sequences,
   because a bound the split sweep evaluates decides which split it accepts:
   on the same library, four of the sixteen primers come back with different
   tails. And a part from an inline source is named by the record it was
   uploaded as rather than by the slot it sits in, so part ids change in the
   primer and PCR tables of any document that uploads a sequence. A spec that
   sets either bound explicitly is unaffected by the first two; if you have
   ordered from a design and plan to order more of it, re-plan and compare
   before you do.

- Read FLOW's gene deletion document, the second kind it writes. A deletion
  carries a ``target`` of genes where an expression design carries a
  ``construct``, and the two share only the header, the organism and the
  assembly settings, so ``task`` is what tells them apart and both halves are
  optional with a validator saying which one the task requires. Sixteen
  documents check the mirror against FLOW's schema, the same sweep the
  expression document goes through.
- ``guides_for(document, library=..., genome=None)`` designs what to cut.
  ``guide_filter`` passes through whole -- its four numbers are four of
  ``SgRNAargs``' own under the same names -- and ``guide_window`` is honoured as
  the fractions it is, measured on the protospacer's start along the spliced
  CDS. A published spacer from ``library_guides`` fills a slot rather than
  adding one, and carries ``pam``, ``location``, ``strand`` and
  ``off_target_count`` as ``None``, because a zero would read as "no
  off-targets" where the truth is "not counted against this genome". Every
  locus tag goes into one ``SgRNAargs``, so ten genes are one off-target scan
  rather than ten.
- Two settings are refused by name through ``UnhonouredSetting`` rather than
  quietly ignored. ``guide_window.upstream_bp``, because the finder scans
  inside the CDS and nothing upstream is ever a candidate; and MAD7, because
  ``cas12a`` scans ``TTTV`` while the library records MAD7's PAM as ``TTTN``
  from Mortensen, so that route would drop every site whose fourth base is T.
  Giving teemi a MAD7 of its own changes parameters every caller shares and
  wants its own source read.
- ``repairs_for(document, genome=None)`` builds the repair, one per GENE and not
  per guide: more guides is more chances at the same deletion, so they share
  the template. Both conventions are the schema's own -- an oligo is
  ``oligo_length_nt`` split evenly around the join, an arm is ``arm_length_bp``
  of genome -- and what is removed is the whole CDS, so the arms flank the gene
  and not the cut. ``none`` comes back said rather than left out, since end
  joining is a choice and not an omission. A kind with no length is refused; an
  odd oligo length is rounded down a base and noted.
- ``deletion_specs`` and ``plan_deletion`` build the cassette, returning MANY
  where ``from_flow`` returns one: each guide is its own plasmid. The spacer
  rides in the primer tails as ``in_tail`` and is not a fragment -- planned as a
  position of its own a 20 bp spacer is a critical ``no_footprint`` on every
  design, which is pydna being right. The spec is the CASSETTE and is linear,
  because two of the ESF-CRISPR plasmid's four fragments can only come from
  pAC1935, which was never deposited. Of the three methods only ``gd-invivo``
  has a cassette; ``gd-user`` and ``gd-multiplex`` are refused with the fact
  that is missing, each deletable the day its blocker clears.
- ``checking_primers_for`` designs the primers that read the edit afterwards,
  one pair per gene, by streptocad's own convention read from
  ``streptocad/primers/primer_generation.py`` at ``8d668bc253791e85``: the
  flanking region is measured from each CDS boundary outwards and the pair is
  designed against that whole span. Its defaults are kept, 500 bp and 65 C, and
  the 65 is deliberately not the 60 the assembly settings use. Both product
  lengths are carried, because the difference between them is the readout.
- ``genome_for(accession)`` fetches the genome a document names, returning one
  annotated ``Dseqrecord`` with every chromosome end to end and the features
  shifted. NCBI's Datasets API rather than E-utilities, which cannot be handed
  an assembly accession and asks callers for a contact email; GBFF rather than
  FASTA, because the guide finder reads locus tags off features. Two caches:
  the zip on disk under ``TEEMI_GENOME_CACHE``, written to a ``.part`` file so
  an error page cannot become a permanent cache entry, and the parsed record
  for one accession in the process. On ``GCF_000011425.1``: 6.8 s to fetch,
  1.7 s to parse, 3.6 s to join 31,879 features into 29,828,291 bp, 609 MB
  peak. Concatenation invents 7 junctions across those 30 million bases, where
  a seed lying over one is an artefact rather than a hit.
- ``plan_deletion``, ``deletion_specs``, ``UnhonouredSetting`` and
  ``UnplannedTask`` are exported from ``teemi.design.combinatorial``: a backend
  that catches ``UnknownPart`` by name should be able to catch the others by
  name too, rather than reaching into the submodule.
- Two frames for ordering a deletion run. The selected guides get one of their
  own, since ``plan_deletion`` returns a plan per guide and choosing between
  spacers is exactly the comparison a per-plan view cannot show; ``n`` numbers
  the guides WITHIN a gene, because that is what tells the plasmids apart. And
  ``deletion_primer_dataframe`` prints each oligo once for the whole run with
  ``plasmids`` and ``used_by``, rather than once per plasmid: on the worked
  example, 14 distinct oligos against 30 rows, the 8 shared first and the 2 per
  guide after.
- The homodimer and heterodimer ΔG floors are IDT's published figure rather
  than a tighter number with nothing behind it: "the ΔG value be more than -9
  for self-dimers and hetero-dimers", from the OligoAnalyzer page. This
  package's own reasoning already said as much, since ``BLOCKING_BOUNDS`` keeps
  these as flags because a PCR carrying a -7 kcal/mol homodimer frequently
  works. ``hairpin_dg_min`` stays at -6.0: that page gives hairpins a Tm rule
  and no ΔG number, which ``structure_tm_margin_c`` is the bound for.
- The GC band is primer3's own, 0.2 to 0.8, rather than the tighter 0.25 to
  0.75 it was. ``pr_set_default_global_args`` in ``libprimer3.c`` sets
  ``min_gc`` 20.0 and ``max_gc`` 80.0, and every structure number in
  ``Constraints`` is primer3's, so a narrower band flagged primers the engine
  measuring them calls acceptable. Unlike the ΔG floors this one reaches the
  oligos, since the split sweep evaluates GC when it decides which split to
  accept.
- The order sheet shows ``GC_fraction (0-1)`` beside the length. It is the
  whole tailed molecule, which is what the band above is read on, and it comes
  from the same ``gc_fraction`` the check calls, so the column and the flag
  cannot disagree about one sequence. Three decimals, because a count is not a
  prediction but a 60-mer's GC still steps by 1/60.
- The bundle writes the order for 384-well plates too, as
  ``02_primers/oligo_order_idt_plate384.xlsx`` beside the 96-well workbook: the
  same oligos in the same order, filled down sixteen rows instead of eight.
  ``idt.PLATE_384`` is the shape, for ``plate_frames``, ``plate_count`` and
  ``well_positions``. ``build_summary`` states IDT's floor of 96 oligos for it.
- An uploaded part is called by the name on its record. ``_sequence`` threw the
  record id away, so a part uploaded as ``KP2612_004875`` was called
  ``pos3_part`` in every primer and PCR row. ``_uploaded_id`` vets it, because a
  part id has to be a ``Slug``, cannot contain ``ID_SEPARATOR`` and has to be
  unique across the spec; an id failing any of those falls back to the
  slot-derived name with a note saying which test it failed. Library ids are
  collected before the walk starts, or an upload named after a library part
  further along would take the id first.
- Fixed two defects in ``find_up_dw_repair_templates``, both found while
  wiring the repair. Its arm length was hardcoded at 1000 while its own
  comments said 500, so ``arm_length_bp`` had no way in; and its slices were
  unclamped, so a gene within an arm's length of the start read from a negative
  index -- the far end of the genome -- and returned somebody else's sequence
  without failing. Default behaviour is unchanged. A stray ``""`` in its dict
  literal is gone too: adjacent string literals concatenate, so it was becoming
  part of the next key.
- ``UnknownPart`` takes the phrase for what wanted the part rather than a
  position id. A deletion names parts for a gene and for a platform site, and
  calling either a position made the message wrong for both.
- ``calculate_required_thermal_cyclers`` groups on annealing temperatures
  rounded to whole degrees. NEB's Tm API now reports Ta to a tenth of a degree,
  and grouping on that would have put reactions at 59.0 and 59.4 on separate
  machines. ``primer_ta_neb`` and the PCR program still show NEB's own number.
- Two PCR tests no longer call the live NEB API, whose change in precision
  broke the weekly run.
- Accept FLOW's multi-copy integration method. ``FlowDocument.method`` takes
  ``he-roci`` alongside the two it already took, ``ConstructPart.type`` takes
  ``plasmid_backbone``, and ``TOPOLOGY_BY_METHOD`` pins ``he-roci`` to ``circular``.
  The accepted input set grows and nothing already accepted changes meaning, so
  this is a minor release; a document that was valid before is still valid, and
  one a caller could not send before now designs.
- The topology entry is not cosmetic and is the reason the other two are not
  enough on their own. A RoCi document is two positions -- a preformed circle
  with its reporter cut out, and the gene that goes where the reporter was --
  and on a linear design the first fragment's forward primer and the last
  fragment's reverse primer carry no tail, which here leaves the plasmid backbone's
  outer ends with no homology to anneal to and nothing to close on. Circular
  tails all four primers and sends the plan through
  ``Assembly.assemble_circular()``, which with two blocks gives the two
  overlaps the route needs: the arm into the gene, and the gene back onto the
  arm. Without the ``TOPOLOGY_BY_METHOD`` entry the two vocabulary changes
  alone make ``_topology_matches_method`` raise a bare ``KeyError``, which is
  an unhandled error rather than a refusal.
- ``tests/files_for_testing/flow_example_roci.json`` is the new document, with
  the backbone sequence in ``flow_parts_used.json`` copied from FLOW's
  ``data/external/fungal/plasmid_backbones.csv``. It joins the mirror-against-schema
  sweep, and ``test_roci_is_two_pcrs_and_a_closed_circle`` designs it: two
  PCRs, four primers, two junctions and a verified assembly.

1.3.0 (2026-11-27)
~~~~~~~~~~~~~~~~~~

.. note::

   Written up after the fact, from the three commits the tag contains.

.. warning::

   **Three names changed and one field was withdrawn.** All four fail loudly
   rather than silently: ``rides_in_tail`` became the three-valued
   ``SlotMode``, ``Layout.fragments`` became ``Layout.amplified``,
   ``Junction.budget`` became ``Junction.tail_total``, and ``notes`` on
   ``ConstructPart`` and ``OligoPart`` is gone -- since ``_Frozen`` is
   ``extra="forbid"``, a document still carrying one is now a validation error
   naming the field. Designs change too: a fold the primer budget could not
   honour used to be demoted to a purchase and now raises, and
   ``in_tail_max_bp`` has the derived bound applied on top of it.

- A third way for a part to reach the product: ``ordered``, bought as a
  synthetic double-stranded fragment and assembled as it arrives, with no PCR
  and no primers of its own. The demotion it replaces could not work, because a
  part short enough to be asked into the tails is usually too short to design a
  primer pair onto -- a 54 bp signal peptide at 30 bp homology came back from
  ``pcr`` as ``No PCR product!`` and took the whole library infeasible with it.
  Each neighbour carries a full ``homology_length`` tail taken from the
  fragment, which is pydna's own geometry for an ``Amplicon`` beside a
  ``Dseqrecord`` it is told not to absorb, and the tails are asserted base for
  base against ``assembly_fragments`` rather than imitated. 54, 93 and 276 bp
  all design, verify and assemble at the same longest oligo.
- The mode is three-valued, ``amplified`` / ``in_tail`` / ``ordered``, because
  the old boolean's false branch meant "amplified" and that is the one answer
  these parts cannot be given. A run of non-amplified slots is made
  homogeneous: any run holding an ordered slot is bought as ONE fragment, since
  two synthetic pieces side by side share no sequence and cannot be joined, and
  the report says so. An ordered fragment appears in ``DesignResult.ordered``,
  ``VariantPlan.ordered_ids``, ``04_parts/synthetic_fragments.{csv,fasta}`` and
  its own category under ``01_SUMMARY.txt``, and deliberately in none of the
  primer or PCR tables and at no price: an oligo price per base is not a
  fragment quote. ``parts.csv`` gains ``obtained_by``, since zero reactions is
  also what a part that failed to design looks like.
- The homology is no longer read as a budget, which is what refused to fold a
  signal peptide into the tails at all. ``Junction.budget`` was
  ``homology_length - interposed`` and a fold driving it negative was refused;
  the negative number was the tell, because once the part is longer than the
  homology the homology sits inside THE PART -- both amplicons carry the part in
  full and share ``homology_length`` bases of it, and neither neighbour
  contributes a base of the overlap. ``tail_total`` is
  ``homology_length + interposed`` and is never negative, so a 54 bp peptide at
  30 bp of homology folds into a 60 nt longest oligo. Measured over 108
  combinations of part, homology and footprints: no split's longest oligo beat
  ``ceil((P + L + f_fwd + f_rev) / 2)``.
- Nothing is bought on the caller's behalf. A fold past what the oligos can
  carry is an error naming the three remedies -- a larger ``primer_len_max``
  with the number that works, a shorter ``homology_length``, or ``ordered`` on
  the slot -- and the slot stays folded so the over-length primer is reported
  too. ``in_tail_over_homology`` is gone with the demotion.
- ``DesignSpec.in_tail_limit()`` derives the fold bound rather than taking a
  constant:
  ``part <= 2 * primer_len_max - homology_length - f_fwd - f_rev``,
  from the fact that the two tailed primers span the part once and the homology
  once whatever the split, so the longer cannot come in under half the total.
  The old default of 40 was wrong in both directions: at ``homology_length`` 50
  with ``primer_len_max`` 60 the real bound is 34, so 40 let a 38 bp part fold
  into a primer that then breached ``primer_len_max``; at 45 and 100 the bound
  is 45, so 40 refused a 42 bp part that fits in 64 nt. ``in_tail_max_bp`` keeps
  that default so an existing spec plans the same way, but it is now an EXTRA
  cap with the derived bound on top, and ``null`` asks for the derived bound
  alone. The bound is necessary and not sufficient, and says so: the layout is
  decided before the footprints are designed, so it substitutes
  ``footprint_len_min`` for both.
- Fixed two defects found while deriving it, each with a test that fails
  without the fix. ``maxlink`` was read off the spec's fold limit and
  ``assembly_fragments`` absorbs every fragment with ``len(f) <= maxlink``
  whatever its type, so at a 40 bp homology and ``primer_len_max`` 90 the
  derived limit of 104 swallowed a real 60 bp linker part in FLOW's integration
  document and lost the construct; it is now read off the middle fragment
  alone. And when no split was feasible the least-violating candidate was
  ranked by a ``total_overshoot`` in mixed units, so a 2 nt breach of
  ``primer_len_max`` looked smaller than a 12 kcal/mol dimer and the sweep
  preferred a 102 nt oligo no vendor will make to a 60 nt one that merely
  dimerises. Orderability is read first.
- ``in_tail_too_long`` names which ceiling it hit, since an explicit cap and the
  derived bound have different remedies in the spec. The layout also checks the
  homology before the tail budget, so a part past the whole homology is no
  longer reported against a budget it was never going to reach.
- Withdrew ``notes`` from ``ConstructPart`` and ``OligoPart``. Nothing
  downstream ever read either one: it reached ``FlowDocument``, passed
  validation and went no further, not into the spec, not into a part's row in
  the bundle, not into a diagnostic. A field a model accepts is a promise that
  something will happen to it, and a note that is stored and ignored is worse
  than one refused, because the caller has no way to find out. The schema moved
  first and the mirror followed; the three flow fixtures dropped the notes they
  carried.
- ``colab_notebooks/combinatorial_quickstart.ipynb`` is the module's first
  openable example: a 2x2x2 library from a JSON spec to the oligos you would
  order, with the junction splits searched, the assembly simulated and
  annotated GenBank written, and then a 24 bp spacer folded into the tails. The
  point it makes is not that the fold is free but that a constant part between
  two variable ones makes the upstream tail stop caring what follows it, so
  twelve PCRs cover four positions where fourteen covered three; the cost is in
  the same cell, as longer tails and six warnings against the base case's two.
  Its spec is derived from ``combinatorial_spec_optimized_overhang.json`` rather
  than copied, since 30 bases of homology and a 58 C target are what leave the
  fold any room, and both numbers are asserted because nothing re-runs a
  notebook that ships with its outputs stored.

1.2.0 (2026-11-19)
~~~~~~~~~~~~~~~~~~

.. warning::

   **Upgrading changes CRISPR results, and nothing raises to say so.**
   Guide tables, off-target counts and base-edit calls produced with 1.1.0
   or earlier do not match what this release produces from the same inputs.
   Regenerate anything you mean to order, publish or build on. The changes
   that move results silently are: every base edit on a minus-strand gene,
   which was placed on the wrong residue; the default C-to-T editing window,
   from 3-10 to 4-10; Cas9 and CRISPRi ``off_target_count`` wherever a guide
   has off-targets at all, the seed having been read one base out of step;
   Cas12a spacers, from 20 nt to 23 nt on a 4 nt ``TTTV`` PAM; Cas12a and
   Cas3 ``sgrna_loc``, by up to 3 nt; ``editing_context``, and so which rows
   survive ``editing_context=True``, for a window starting at position 1,
   which used to read the guide's LAST base as the context for its first; and
   guide tables for genes with a compound
   location, which shrink, because a guide spanning one of its gaps is no
   longer reported. Base editing a Cas12a or Cas3 guide table raises
   instead, where it used to return invented amino-acid changes.

- Fixed CRISPR base editing on minus-strand genes. ``process_base_editing``
  read ``sgrna_strand`` on its own, but it and ``gene_strand`` are both
  genome-relative, so a guide reads along the CDS only when the two agree.
  Every minus-strand edit was placed on the wrong residue.
- ``process_base_editing`` now refuses a guide table that has not been through
  ``filter_sgrnas_for_base_editing``, instead of failing on it. The column
  guard's message named the finders and ``identify_base_editing_sites`` but not
  that filter, which is not optional: ``identify_base_editing_sites`` leaves
  ``editable_cytosines`` empty for a guide with no cytosine in the window --
  319 of the 7,651 cas9 guides over the first 50 single-part CDSs of the
  *S. coelicolor* validation chromosome, SCO0001 to SCO0058, which is 4.2% of
  them and reaches 45 of the 50 genes -- and following the message literally
  reached ``int('')``
  and raised pandas' ``invalid literal for int() with base 10: ''``, naming
  neither the column nor the step that had been left out. The message now names
  all three steps, and an empty ``editable_cytosines`` is refused by name and
  count.
- Fixed the Cas9 off-target seed register. ``find_off_target_hits`` took the
  seed as the bases ending at the PAM match, but the ``(?=GG)`` pattern matches
  at the first G of NGG, so the seed included the PAM's N and dropped the
  protospacer's last base, one base out of step with the slice the finders look
  the count up by. Cas9 and CRISPRi off-target counts therefore change, and the
  ``off_target_upper`` filter admits a different set of guides.
- Changed the default C-to-T editing window in ``identify_base_editing_sites``
  from 3-10 to 4-10, the window measured for CRISPR-cBEST. Position 3 has no
  reported conversion; pass ``editing_window_start=3`` for the old behaviour.
- ``process_base_editing`` now requires the ``gene_strand`` and ``sgrna``
  columns, and raises instead of printing a warning when a protospacer is not
  at its stated offset or an edited position is not a cytosine.
- ``find_off_target_hits`` accepts ``dcas9`` as an alias for ``cas9`` and names
  an unknown ``cas_type`` instead of raising ``KeyError``; ``SgRNAargs``
  rejects an ``off_target_seed`` outside ``1..protospacer_len``; and
  ``filter_guides`` builds its GC and off-target masks from the frame being
  filtered, fixing an ``IndexError`` on a multi-contig guide table.
- Added ``tests/test_crispr_validation.py``, which checks guide finding and
  base editing against CRISPy-web output and a hand curation of a minus-strand
  gene.
- Stopped the sgRNA finders reporting guides that the molecule does not carry.
  ``feature.extract()`` concatenates the parts of a compound location, so a
  window spanning two of them read a protospacer and PAM assembled across the
  gap -- across an intron on a spliced eukaryotic gene, or across the 10 bp
  overlap in ``SCO0022``, the one compound CDS in the *S. coelicolor*
  chromosome teemi validates against, which alone yielded 10 cas9 and 2 cas3
  guides occurring nowhere in the genome on either strand. Such guides also
  scored ``off_target_count`` 0, ranking them above real ones. The finders now
  skip windows that span a genomic discontinuity; parts that are *adjacent* on
  the DNA, such as a CDS crossing the origin of a circular record, are
  unaffected. Guide counts drop for spliced genes (2.95% to 0% phantoms on
  *A. oryzae* chromosome 1); one-part CDSs, which is every CDS in a bacterial
  genome bar the above, are untouched.
- Collapsed the three sgRNA finders into one scan. ``find_sgrna_hits_cas9``,
  ``find_sgrna_hits_cas12a`` and ``find_sgrna_hits_cas3`` were near-copies of
  one another -- the cas12a and cas3 bodies were 96% byte-identical, differing
  only in two constants and whether a ``print`` was commented out -- so a fix
  had to be made three times and in practice was not: a mutation audit found
  that 6 of 8 deliberate defects in the cas12a copy went undetected by the test
  suite, against 1 of 6 in cas3, which has golden-row tests. The three now
  delegate to one implementation driven by a ``_Nuclease`` record of everything
  that differs: PAM pattern and length, protospacer length, which side of the
  protospacer the PAM sits on, the strand sign, and the diagnostic messages.
  Their names, signatures and argument order are unchanged, since ``crispri``
  and the tests call them positionally.
- No change in what the finders return. Verified byte-identical over 43,663
  guide rows in 14 configurations: the *S. coelicolor* chromosome across 134
  loci for all three nucleases, two cas12a protospacer lengths, the ``filter``
  step, and synthetic circular, spliced and opposite-strand records. Preserved
  deliberately, because this change is not the place to alter them: the printed
  messages, including which nucleases stay silent; the cas12a and cas3
  ``sgrna_loc``, which the position formula misplaces (fixed separately,
  below); and the ``TypeError`` raised on a CDS whose parts lie on opposite
  strands, which Biopython gives ``strand=None``.
- A differential search over 2.95 million inputs -- truncated windows and
  each guard path, every compound-location arrangement, degenerate sequence
  content, parameter extremes, printed output, and every CDS of the
  *S. coelicolor* and *A. oryzae* genomes -- found three edge paths where the
  collapse had shifted behaviour, all since restored: an empty protospacer
  prints cas9's out-of-border message again, that nuclease having had no
  empty branch of its own; the window arithmetic stays inside the match loop,
  so a ``protospacer_len`` it cannot add still fails at the first match
  rather than at the call; and the strand multiplication stays ahead of the
  seed slice, which decides which ``TypeError`` a strandless CDS raises.
- One deliberate difference: ``find_sgrna_hits_cas9`` calls its ``revcomp``
  argument once per candidate window rather than twice, taking the guide and
  its PAM from one reverse complement instead of two. Any pure ``revcomp``,
  the module's own included, yields the same rows; only one that counts, logs
  or caches its calls can tell the difference.
- Dropped, in the course of that collapse: ``gene_counter`` and
  ``sgrna_counter``, incremented in three functions and never read; three
  commented-out ``print`` statements; and a docstring documenting a ``filepath``
  parameter the function did not take. The scan-flag branch was an ``if``/``elif``
  with no ``else``, leaving three names reachable-unbound, and is now an
  ``if``/``else``. Measured against the 1.1.0 tag, the collapse takes
  ``crispr_cas.py`` from 216 ``ast`` statements to 190, while the file grows
  from 824 lines to 856 -- the sourcing work further down this list is longer
  than the code it documents, and the two numbers move opposite ways for that
  reason rather than by accident.
- ``process_base_editing`` and ``identify_base_editing_sites`` now refuse a
  guide table from any nuclease but Cas9. CRISPR-BEST is an SpCas9 system:
  its editors are rAPOBEC1 (cBEST) and ecTadA (aBEST) fused to a
  *Streptomyces* codon-optimised SpCas9 D10A nickase, and the default 4-10
  editing window is the one measured for cBEST on that 20 nt geometry (Tong
  et al. 2019, doi:10.1073/pnas.1913493116). A guide table carries no
  nuclease label -- the finders' frame is eleven columns and ``cas_type`` is
  not one of them -- so the decision is made on the ``pam`` column, which
  must end in ``GG``. Every SpCas9 PAM does, and neither other nuclease can
  produce one that does: Cas12a's pattern is ``TTT[ACG]`` and Cas3's is
  ``TTC``. ``process_base_editing`` therefore now also requires the ``pam``
  column, and ``editing_context`` when the flag of that name is left True.
  The check is strict there, where an amino-acid change gets asserted, and
  advisory in ``identify_base_editing_sites``, which only reports where the
  cytosines in a spacer are and so checks the PAMs when present without
  demanding them. Two limits are deliberate: a ``pam`` cell is an ordinary
  string, so a caller who overwrites one is believed, and the PAM fixes the
  nuclease but not the geometry -- a table found with ``cas_type="cas9"``
  and ``protospacer_len`` overridden carries real NGG PAMs and still has the
  4-10 window read off a spacer that window was never measured on. An empty
  guide table carries no PAM to judge and is allowed through; it now comes
  back empty rather than raising the bare pandas ``ValueError`` described
  below.
- Fixed ``sgrna_loc`` for Cas12a and Cas3. The column is one past the
  protospacer's end, in coordinates of the CDS as extracted 5'->3'. It is
  how ``crispr_best.process_base_editing`` finds a guide, by slicing
  ``[sgrna_loc - len(sgrna) : sgrna_loc]``, so a value out by one base edits
  the wrong residue. Two errors with separate causes were both inert for
  Cas9 and so went unseen. The forward scan added a literal 3 to
  ``match.end()``, which for a 5' PAM already covers the PAM -- Cas9's PAM
  pattern is a zero-width lookahead, so there the 3 supplies the PAM length
  rather than duplicating it -- and the reverse scan subtracted that same
  literal 3 where the nuclease's own ``pam_len`` belonged. Cas12a positions
  were therefore 3 nt out on the forward scan and 1 nt out on the reverse,
  and Cas3's 3 nt out on the forward scan only, its PAM being 3 nt. Base
  editing a Cas3 guide table raised ``RuntimeError`` in consequence -- the
  offset guard in ``process_base_editing`` catching the protospacer not
  being where the table said -- and ran to completion once the positions
  were right. That was a regression this change introduced, recorded here
  because the ``RuntimeError`` had accidentally been the only thing stopping
  a scope error: with the positions correct a Cas3 table returned base edits
  instead of refusing. On SCO5087 all 31 of its guides were reported as
  carrying an editable cytosine, and ``process_base_editing`` returned five
  rows of invented amino-acid changes at its default arguments -- 28 with
  ``editing_context=False`` -- every row carrying a 34 nt spacer and a
  ``TTC`` PAM, the C-to-T window having been read off positions 4 to 10 of a
  34-mer. All of it was fiction, and the nuclease guard above now refuses
  it. A Cas12a table failed instead of lying, for a reason this change does
  not touch and which is not about base editing at all: SCO5087 yields no
  Cas12a **guides**. Its 1,404 nt CDS is 72.1% GC and carries not one
  ``TTT`` on either strand, so there is no TTTV site to find, and none would
  appear if the PAM were widened to TTTN. What reached
  ``process_base_editing`` was an empty frame, and the pandas assignment
  raised a bare ``ValueError`` reading "Cannot set a DataFrame with multiple
  columns to the single column mutated_sequence" -- not the module's own
  column guard above it, so the message named nothing a caller could act
  on. The entry above returns an empty frame instead.
- Checked by reading the slice back out of the CDS over the whole
  *S. coelicolor* chromosome: all 1,725,388 Cas9 guides already sat where they
  claimed, against none of the 8,124 Cas12a guides and none of the 75,555
  forward-scan Cas3 guides. Every guide of all three now does, and Cas9's eleven
  columns are unchanged across those 1,725,388 rows, so only the Cas12a and Cas3
  ``sgrna_loc`` moves. ``tests/test_crispr_validation.py`` asserts this per
  nuclease and requires both scan directions to occur, so that neither position
  formula can go unexercised.
- The same two expressions are in StreptoCAD, which teemi's guide finders were
  ported from, and the forward-scan error was live there too. StreptoCAD has
  since dropped the ``+ 3`` from its Cas3 finder, so the two now agree on every
  Cas3 ``sgrna_loc`` -- on SCO5087, 31 guides each, same spacers and PAMs,
  positions equal on all 31. Its reverse scan still subtracts a literal 3, and
  still cannot be wrong there, because every nuclease it supports has a 3 nt
  PAM. That is the half teemi had to fix: teemi keeps the 4 nt ``TTTV`` Cas12a
  that both projects inherited from the same pre-split finder and that
  StreptoCAD has since deleted.
- Pinned each nuclease's PAM and spacer length to the enzyme it was measured
  for. The three parameter sets were bare literals, so nothing in the module
  recorded which enzyme ``cas_type="cas3"`` meant, or where a 34 nt spacer and a
  ``TTC`` PAM had come from. Each entry now names its enzyme and cites a source
  that states both of its constants: ``cas9`` is SpCas9 (Jinek et al. 2012),
  ``cas12a`` is As/LbCas12a (Toth et al. 2018), and ``cas3`` is the minimal
  Type I-C CASCADE-Cas3 of pCRISPR-Cas3 (Whitford et al. 2025), which is this
  group's own system rather than a guess at one. All six constants were checked
  against the primary literature and none of them changed.
- Two things that surfaced in doing so, both worth recording. Cas3's subtype is
  I-C, and that does not follow from its PAM: Type I-B uses ``TTC`` as well, so
  the subtype comes from the system being modelled, while canonical Type I-E
  takes ``AAG`` instead. And Type I-C cuts bi-directionally from the target
  site, so the extent of a Cas3 deletion cannot be predicted to run one way.
- Fixed Cas12a guides coming back 20 nt long from ``extract_sgRNAs``. Each
  parameter set carries the spacer length its enzyme was measured for, but
  ``SgRNAargs.protospacer_len`` defaulted to 20 and was forwarded to the cas12a
  finder alone, so the default path overrode the As/LbCas12a 23 with a Cas9
  number while cas9 and cas3 kept their own. ``protospacer_len`` now defaults to
  ``None``, meaning whatever the chosen ``cas_type`` was measured for, and an
  explicit value applies to whichever nuclease is in use rather than to cas12a
  only. Over 40 *S. coelicolor* CDSs this moves Cas12a from 89 guides of 20 nt
  to 88 of 23 nt, which is what calling the finder directly already returned.
  Notebook 10 had been passing ``protospacer_len=23`` by hand to get it.
- Fixed the ``off_target_seed`` ceiling refusing legal values. It was checked
  against ``protospacer_len``, which was 20 whatever the nuclease, so
  ``cas_type="cas3", off_target_seed=25`` was rejected although Cas3's
  protospacer is 34 nt long and the seed is sliced out of it. The ceiling is now
  the protospacer length the ``cas_type`` resolves to, and the message names the
  nuclease that set it.
- Replaced the three substring guards in ``extract_sgRNAs`` with one lookup in
  the parameter table. ``if "cas9" in args.cas_type`` is what had made ``dcas9``
  work, it matched a nuclease named anywhere in the string, and a ``cas_type``
  none of the three recognised fell through all of them and left ``sgrna_df``
  unbound. An unknown ``cas_type`` is now rejected when ``SgRNAargs`` is
  constructed, since resolving the protospacer length is what validates it.
- Moved the off-target scan's PAM patterns into that same table as
  ``off_target_pam_pattern``. They were a second dictionary holding Cas9's PAM
  in the opposite orientation -- ``(?=GG)`` against ``(?=CC)`` -- with nothing
  recording that the two scans read their seed off different strands and so need
  the PAM in different senses. Both scans read both strands, so the seeds
  collected were always the same; the counters are unchanged, verified identical
  across four ``cas_type`` values and four seed lengths over both strands of the
  chromosome and a set of degenerate short inputs.
- Settled ``off_target_seed`` by leaving all three nucleases on 13. It is not a
  stray Cas9 constant: it is CRISPy-web's own window, and Blin et al. 2020 sort
  candidates by off-target hits "with 0, 1, or 2 mismatches in the 13 bp seed
  region right upstream of the PAM". CRISPy-web holds that 13 fixed and varies
  only the PAM between nucleases, so one seed length for all three is upstream's
  design rather than something overlooked here. Whitford et al. 2025's Cas3
  figure is real and ``off_target_seed=8`` reproduces it exactly, but as a
  default it costs more than it buys: over the first 500 CDSs of NC_003888.3,
  Cas3 at 13 keeps all 8712 candidate guides under the default
  ``off_target_upper=10`` with a median count of 0, while at 8 it keeps 54.2%,
  the median count is 9, the 90th percentile is 32 and three genes are left with
  no guide at all. The seed and that cutoff are a coupled pair, and Whitford's
  script applies no numeric cutoff, so moving one of the two alone does not
  reproduce their method. The parameter stays overridable and its provenance is
  now recorded beside the table.
- Recorded the gap that matters more than the seed length. ``off_target_count``
  counts exact matches, where CRISPy-web counts near-misses in the same window.
  This repository's own fixture carries both: guide CY00000196 of SCO5087 has 0
  off-targets at 0 mismatches, 30 at one and 591 at two, and teemi reproduces
  the first of those three columns only. So ``off_target_upper`` rejects almost
  nothing at the shipped defaults -- 0.2% of Cas9 candidates over those 500
  CDSs -- and a guide reported as unique may have hundreds of near-misses.
  Nothing in the test suite guards the default either, since every call site
  passes ``off_target_seed`` explicitly.
- Corrected the ``off_target_upper`` docstring, which called it a "maximum
  number of seed nucleotides" where ``filter_guides`` compares it against a
  guide's count of off-target sites.
- Added the first external reference for Cas12a. The nuclease had none: the
  CRISPy-web export validates Cas9, and SCO5087, the gene it covers, carries no
  TTTV site on either strand of this GC-rich chromosome. Two *S. cerevisiae*
  genes designed with LbCas12a in GenScript's tool fill the gap -- CAN1
  (YEL063C, minus strand) and LYP1 (YNL268W, plus strand), 55 guides between
  them -- with each gene's own slice of its chromosome taken from RefSeq so the
  comparison runs offline. teemi finds every one of those guides, with the same
  PAM, at the same chromosome coordinate. This checks what no test written
  against teemi's own parameter table can: GenScript encodes the TTTV PAM and
  the 23 nt spacer itself, so agreeing with it tests the two constants rather
  than only the code that reads them.
- Recorded that excluding TTTT from the Cas12a PAM is load-bearing twice over.
  It is the measured As/LbCas12a consensus, and it is also what keeps the
  non-overlapping ``re.finditer`` scan complete: no two TTTV sites can start
  within 4 nt of each other, so none is skipped. TTTN has no such property --
  over this repository's chromosome it finds 7,996 sites where an overlapping
  scan finds 9,338, and over the two yeast genes it loses 14 of the guides
  GenScript reports.
- Added the first external reference for Cas3. No design service offers
  Type I-C: GenScript has no Type I system, and CRISPy-web 3.0 added CRISPRi
  and TnpB but is still Cas9-only among the cutters. The authors of
  pCRISPR-Cas3 hit the same wall -- "the majority of existing computational
  tools do not support type I/type I-C CRISPR systems" -- and published the
  notebook they picked their own spacers with, `NBChub/Type1_Protospacers
  <https://github.com/NBChub/Type1_Protospacers>`_. That makes it the
  reference implementation of the system modelled here, and the same source
  ``TTC`` and ``34`` are taken from. Over SCO5087 (plus strand) and SCO7048
  (minus strand) it reports 31 spacers each and teemi reports exactly the same
  sets -- same sequence, same chromosome coordinate and same strand, guide for
  guide, with equality rather than containment because the notebook ranks but
  does not truncate. Over the first 400 single-part CDSs of NC_003888.3 all
  6,924 guides agree on both. It is the same laboratory as teemi and as
  CRISPy-web, so it does not make the biology independent; what it pins
  independently is the mechanics, which side of the protospacer the PAM sits
  on, how far the spacer runs, how the reverse strand is reached and where the
  result lands -- the four things that were wrong for cas12a and cas3 before.
- Confirmed the ``off_target_seed=8`` claim against that notebook rather than
  against its paper's prose. teemi's ``off_target_count`` at 8 is the
  notebook's seed count minus one for every guide of both genes, up to counts
  of 53. The offset is the on-target site, which teemi subtracts and the
  notebook leaves in, as its README says: "a match count of 1 indicates that
  no off-target sites were found". A count that reached only one strand, or
  anchored the seed a base out, would diverge by more than a constant.
- Added the spacers pCRISPR-Cas3 was actually cloned with, which is the only
  CRISPR reference here made of guides known to cut rather than guides a scan
  proposed. The paper's data record (DTU Data, doi:10.11583/DTU.22786157)
  lists ten protospacers targeting this chromosome; seven lie inside a
  single-part CDS and so are reachable by a locus tag, and teemi reports every
  one of them at the coordinate and strand the record gives, across six genes
  from 92 kb to 7.4 Mb, four on the minus strand and three on the plus. The
  other three are intergenic, which ``extract_sgRNAs`` cannot reach because it
  takes locus tags and nothing else -- Cas3 deletes processively, so the paper
  also aims it between genes. This cannot validate ``TTC`` or ``34``, since
  those spacers were chosen by searching for that PAM at that length, and the
  test says so; what it validates is the scanner, over far more of the
  chromosome than two genes reach.
- Recorded a source for the Cas3 PAM from outside teemi's own authors, which
  the parameter table had been missing. Leon et al. 2021 (NAR 49:2114,
  doi:10.1093/nar/gkab006) determined it in the system's native host and by
  the laboratory that built this compact I-C system rather than the one that
  ported it: "Alignments of 3163 protospacers with upstream and downstream
  regions revealed the consensus PAM ... to be 5'-TTC-3'". The same paper puts
  34 nt inside a measured range instead of at an optimum -- "Because Type I-C
  spacer length ranges from 32-37 nt, contrary to Type I-F spacers
  consistently measuring 32 nt" -- so 34 is the pCRISPR-Cas3 cloning
  convention chosen within a functional window. The notebook credits Csorgo
  et al. 2020 for its defaults; that paper introduced the system, and the PAM
  determination for it is Leon.
- Noted one published number that does not reproduce, so that it is not
  mistaken for an oracle later. Whitford et al. report "158 341 5'-TTC-3' PAM
  sequences" in *S. coelicolor*, "averaging one PAM for every 54.7 bp", where
  scanning NC_003888.3 on both strands finds 162,382 and collapsing identical
  spacers gives 159,792. Neither is their figure and the 2.5% gap is
  undocumented.
- Re-executed the two *Aspergillus oryzae* CRISPR notebooks, 09 (Cas9) and 10
  (Cas12a), whose committed output predated all of the above. Both ran against
  the eight local RIB40 chromosomes, 37,848,727 bp and 60,033 features. Two of
  the changes here move them: the splice fix replaced one of
  ``AO090009000002``'s two chosen Cas9 guides, ``GTATTAGATGGGTATTTGGA`` at
  ``sgrna_loc`` 3596 giving way to ``CGATTATCATTCAACCAGAT`` at 3504, and the
  Cas12a 20 -> 23 nt correction reaches notebook 10's whole guide table.
- Notebook 10's committed output had never been produced by notebook 10. All
  twelve of its code cells' outputs were byte-identical to notebook 09's, the
  two whose source differs included, so it reported 20 nt spacers under the
  label ``sgRNA spacer`` although its own code passes ``protospacer_len=23``
  and sets ``item_type='Cas12a crRNA spacer'``; both notebooks also carried the
  same execution counts, 17 to 28, which is the tell. It now carries its own
  output: 23 nt spacers on ``TTTA``, ``TTTC`` and ``TTTG`` PAMs. This was a
  pre-existing defect rather than one the fixes above caused.
- Fixed an ``in_tail`` part taking the whole library down with it. Such a
  part has two independent limits: ``in_tail_max_bp``, what a primer tail
  will physically carry, which is pydna's ``maxlink``; and
  ``homology_length``, what the overlap has to *spend*, because an
  ``in_tail`` part sits inside the homology rather than being added to it.
  Only the first was checked, and the two defaults sit close together -- 40
  against a ``homology_length`` of 35 -- so a part between 36 and 40 bp was
  admitted by ``plan_layout`` and then refused by ``design_junction``,
  which raised ``JunctionError`` and returned no variants, no PCRs and
  nothing designed. ``plan_layout`` now demotes such a part to its own
  fragment, as it already did for the physical cap: one more PCR rather
  than no library. The two ``JunctionError`` cases are reported apart now,
  because their remedies differ -- a part longer than the whole homology is
  a number in the spec, whereas two parts too short to supply the budget is
  the choice of parts, and printing the part lengths against a negative
  budget pointed at the parts for a failure that was neither of theirs.
- A refused plan no longer returns its stop alone. ``_stopped`` built exactly
  one ``Diagnostic``, so a ``no_footprint`` or ``impossible_junction`` result
  had a one-element ``diagnostics`` and ``diagnostics[0]`` was the stop; the
  warnings already settled before it were dropped, which reported a part that
  could not be used and said nothing about the ones that had already been
  demoted. Both stops now carry what was established first, so the critical
  entry is LAST rather than only. A consumer that keyed on "a refused design
  has one diagnostic, and it is the stop" has to read the last one instead.
- ``plan_layout``'s ``in_tail`` fix above emits a second diagnostic code,
  ``in_tail_over_homology``, beside the existing ``in_tail_too_long``. The
  string is named here because ``Diagnostic.code`` crosses the boundary through
  ``DesignResult.to_dict``, so anything filtering or grouping on codes meets a
  value it has not seen.
- ``filter_guides`` refuses a pattern filter on a column the finders do not
  produce -- ``ValueError`` naming the column, where it used to reach
  ``frame[column]`` and raise ``KeyError``. ``downstream_remove`` and
  ``upstream_remove`` have always been such columns: ``_HIT_COLUMNS`` is
  eleven and neither is among them.
- ``SgRNAargs.protospacer_len`` is resolved on construction, not just
  defaulted. The entry above says it "defaults to ``None``", which describes
  the parameter; the ATTRIBUTE is the nuclease's own length by the time
  anything reads it, so ``SgRNAargs(..., cas_type="cas3").protospacer_len`` is
  34 and cas12a's is 23, where 1.1.0 gave 20 for both. Anything that read it
  to slice, label or report reads a different number.
- The ``Development Status`` classifier goes from ``2 - Pre-Alpha`` to
  ``5 - Production/Stable``. It is metadata rather than behaviour, but it is
  what PyPI shows, and this is the release that moves it.
- ``teemi.design.combinatorial.flow`` imported ``Annotated`` from
  ``typing_extensions``, which teemi does not declare and had only because
  pydantic depends on it. It comes from ``typing`` now, where it has been
  since Python 3.9, against a floor of 3.11, so nothing need be declared.
- Added ``teemi.design.combinatorial.idt``: the primer order in the two shapes
  IDT takes it in. ``tube_frame`` is its bulk tube form, ``plate_frames`` one
  frame per 96-well plate with the wells filled **down the columns** -- an
  8-channel pipette spans exactly one column, so a part-full plate's oligos
  sit in whole columns instead of being smeared across every row -- and
  ``primers_fasta`` the same oligos for whatever reads no CSV. Both frames
  read ``result.primers`` in order, so the plate is a re-shaping of the order
  sheet and the two cannot disagree about what is in the order. The module is
  pure; ``export.py`` remains the only file-writing edge of the package.
- ``oligo_name`` puts the primer's label before its id, which is what makes
  the length cap safe: a label is unique within one plan by construction, so
  two long ids that truncate alike still give two distinct names. It does not
  collapse runs of underscores: ``ID_SEPARATOR`` is ``__``, so collapsing
  doubles WOULD make ``A__B`` and ``A_B`` the same oligo. Conditional because
  no release had it -- a sanitiser ported from elsewhere collapsed them, and
  the module's own parametrised test caught it before any of this shipped.
- The bundle gained six files and a provenance stamp:
  ``02_primers/oligo_order_idt.csv``, ``02_primers/oligo_order_idt_plate.xlsx``
  and ``02_primers/primers.fasta``; ``03_pcrs/worklist_by_ta.csv``;
  ``05_constructs/constructs.csv``, which is ``variant_overview_dataframe`` --
  built on every plan and, until now, never written, so the archive carried a
  map per construct and no table of what was being built; and
  ``05_constructs/00_all_constructs.gb``. The xlsx is the only new binary and
  needs no new dependency, ``openpyxl`` already being one.
- ``write_bundle``, ``write_bundle_zip`` and ``build_summary`` take ``run=``, a
  mapping the caller supplies, written out as ``09_run.json`` beside the seven
  things teemi can see for itself: ``teemi``, ``pydna``, ``primer3``,
  ``pandas`` and ``Bio``, plus ``python`` and ``platform``. Same argument
  ``part_info`` already makes: provenance this package cannot know. The keyword
  is defaulted and the file conditional, so every EXISTING caller is
  unaffected, and ``00_LAYOUT.txt``, which is built from what was actually
  written, cannot promise a file that is not there.
- Two things a NEW caller of ``run=`` has to know, since the keyword is not as
  opaque as it looks. Those seven names are reserved: ``run_json`` raises
  ``ValueError`` on a key that collides with one, because a bundle naming a
  teemi version its own code did not produce cannot be checked, and the clash
  is likelier a mistake than an intention. And ``build_summary`` reads one key
  by name -- ``built_at``, which it prints under the rule at the top of
  ``01_SUMMARY.txt`` -- so a caller spelling it ``timestamp`` or ``date`` gets
  no line and no complaint. Nothing here reads the clock: the timestamp is the
  caller's, because it is the one fact that has to agree with their own
  filenames and log lines.
- ``bundle_layout``'s description column starts at 40 characters instead of
  30, because the plate workbook's path is 37 and the old gutter wrapped it
  into the text. Every line of ``00_LAYOUT.txt`` therefore moves, which is
  worth saying out loud because that file is the one in the bundle meant to be
  read rather than parsed. It also gained a keyword-only ``omit``, which drops
  individual lines from an entry that was written -- additive, and public,
  ``bundle_layout`` being in the package surface.
- ``build_summary`` states how many plates the oligos fill, or -- under 24 of
  them, where there is no plate file to fill -- that the order is below IDT's
  floor for a 96-well plate. One line or the other, never both. The observed
  count against the limit, the way a ``Violation`` reads, rather than advice.
  The floor is tested against the whole order, so a long order whose LAST
  plate holds fewer than 24 oligos is not warned about; whether IDT applies
  that floor per plate or per order is not something this release can cite.
- Added ``pcr_worklist_dataframe``, the reactions grouped by the temperature
  they anneal at. It groups on the **whole degree with ties going down**, which
  is the rule ``pcrs.csv`` already prints Ta by, now extracted as
  ``report.whole_ties_down`` so both readers share one owner: grouping on the
  raw float would turn 61.2 and 61.4 into two blocks of one reaction each,
  since an offline plan gets its Tm from pydna in tenths, and could label a
  block a degree away from the Ta printed for that same reaction. It reports no
  thermocycler count, because a gradient block covers a range.
- ``constructs_genbank`` is new in this release, so the next two entries are
  defects that never shipped -- recorded because both are easy to reintroduce.
  A first cut joined the formatted records directly, and pydna ends one at
  ``//`` with no trailing newline, so the file WOULD have carried ``//LOCUS``
  on one line and held a single record as far as any parser is concerned.
  Counting ``LOCUS`` lines is what missed it; the test parses the file back.
- LOCUS names would have collided in that same file. ``simulate`` names a product
  from ``variant.id[:16]``, which is not distinct across variants -- 8 designs
  gave 4 distinct names, 12 gave 8 -- so the combined file re-stamps each
  record from its label and id on a copy, leaving the caller's records alone.
- Added ``construct_maps(folder)``, and this is the one thing in the bundle
  work that an existing caller has to know about: ``glob("*.gb")`` over
  ``05_constructs`` now matches the combined file too, which is a ``.gb`` that
  is not a construct map. Anything counting those files counts one too many,
  and anything handing each to ``SeqIO.read`` gets a multi-record file --
  which is exactly what four of teemi's own tests did. Use
  ``construct_maps(folder)`` rather than the glob.

1.1.0 (2026-10-30)
~~~~~~~~~~~~~~~~~~

- Added the ``teemi.design.combinatorial`` subpackage, the JSON-spec driven
  combinatorial design backend, in `#47
  <https://github.com/hiyama341/teemi/pull/47>`_.
- Extended support to Python 3.12, 3.13 and 3.14.
- Repaired and modernized the documentation with a Sphinx + PyData Sphinx Theme setup.
- Added a cleaner front page, quickstart example, workflow gallery refresh, and improved Colab notebook links.
- Fixed the source distribution, which could not be built or installed because
  ``setup.py`` reads ``requirements.txt`` and ``MANIFEST.in`` did not ship it.
- Registered the ``dev``, ``docs`` and new ``learn`` extras. ``extras_require``
  was never passed to ``setup()``, so ``pip install teemi[dev]`` silently
  installed nothing; the 0.5.0 entry claiming this was fixed has been removed.
- Removed the ``teemi`` console script. It pointed at ``teemi.cli:main``, a
  module that has never existed, so the command only ever raised
  ``ModuleNotFoundError``.
- Declared ``requests``, ``seaborn`` and ``scipy``, which the package imports
  but never declared, and dropped the docs-only ``nbsphinx`` pin and the
  test-only ``pytest-cov`` pin from the runtime requirements.
- Corrected dependency floors that could not be satisfied together: ``pydna``
  requires ``numpy>1.26``, and ``pandas`` requires ``openpyxl>=3.1.0``.

1.0.5 (2026-03-15)
~~~~~~~~~~~~~~~~~~

- Added the Aspergillus CRISPR workflow notebook.
- Introduced the ``teemi.legacy.build`` namespace to preserve older build helpers while simplifying the main build modules.
- Added tests around CRISPR guide logic and sequence fetching.

1.0.4 (2026-03-14)
~~~~~~~~~~~~~~~~~~

- Updated the PyPI publishing workflow.

1.0.3 (2026-03-14)
~~~~~~~~~~~~~~~~~~

- Added roadmap and release documentation to support project planning and maintenance.

1.0.2 (2025-11-14)
~~~~~~~~~~~~~~~~~~

- Fixed a small packaging/versioning issue in the release process.

1.0.1 (2025-02-15)
~~~~~~~~~~~~~~~~~~

- Fixed a PyPI packaging syntax issue in the README metadata used during release.

1.0.0 (2025-02-15)
~~~~~~~~~~~~~~~~~~

- Updated CI/test configuration around supported Python versions for the 1.0 release line.

0.5.1 (2024-10-01)
~~~~~~~~~~~~~~~~~~

- Updated packaging so project dependencies are included directly in the PyPI package.

0.5.0 (2023-11-08)
~~~~~~~~~~~~~~~~~~

- Expanded the README with more examples.

0.4.0 (2023-01-08)
~~~~~~~~~~~~~~~~~~

- Refactored the ``DesignAssembly`` class.
- Simplified redundant methods.
- Added support for multiple pads when constructing assemblies.

0.3.1 (2023-07-31)
~~~~~~~~~~~~~~~~~~

- Release attempt affected by a README bug.

0.3.0 (2023-06-22)
~~~~~~~~~~~~~~~~~~

- Added the ``gibson_cloning`` submodule for simple Gibson cloning workflows.

0.2.0 (2023-05-31)
~~~~~~~~~~~~~~~~~~

- Added the ``CRISPRsequencecutter`` and ``sequence_finder`` submodules.

0.1.0 (2023-02-01)
~~~~~~~~~~~~~~~~~~

- First release on PyPI.
