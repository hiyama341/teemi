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

""" This part of the design module is used fetching sequences"""

import functools
import io
import os
import pathlib
import re
import time
import zipfile
from Bio import SeqIO
from Bio import Entrez
import requests as r
from io import StringIO

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature
from pydna.dseqrecord import Dseqrecord


def concatenate_genbank_records(
    records: list, record_id: str = "combined_record", record_name: str = "combined_record"
):
    """Concatenate multiple GenBank records into one sequence record.

    Parameters
    ----------
    records : list of Bio.SeqRecord.SeqRecord
        Ordered list of chromosome or contig records.
    record_id : str, optional
        Identifier for the concatenated record.
    record_name : str, optional
        Name for the concatenated record.

    Returns
    -------
    Bio.SeqRecord.SeqRecord
        A new record with concatenated sequence and shifted feature locations.
    """
    concatenated_sequence = Seq("")
    concatenated_features = []
    sequence_offset = 0

    for record in records:
        concatenated_sequence += record.seq

        for feature in record.features:
            shifted_feature = SeqFeature(
                location=feature.location._shift(sequence_offset),
                type=feature.type,
                id=feature.id,
                qualifiers=feature.qualifiers.copy(),
            )
            concatenated_features.append(shifted_feature)

        sequence_offset += len(record.seq)

    concatenated_record = SeqRecord(
        concatenated_sequence,
        id=record_id,
        name=record_name,
        description=f"Concatenated record built from {len(records)} GenBank records",
        features=concatenated_features,
    )

    return concatenated_record


def retrieve_sequences_from_ncbi(
    list_of_acc_numbers: list, out_file: str, db="protein"
):
    """Retrieves sequences from ncbi.
    Parameters
    ----------
    list_of_acc_numbers: list
        list_of_acc_numbers such as: ['Q05001', 'Q1PQK4','Q9SB48' ,'AFX82679']

    Returns
    -------
    A fasta file with your sequences
    """
    try:
        email = "youremail@gmail.com"

        with open(out_file, "w") as out_handle:
            for i in range(0, len(list_of_acc_numbers)):
                Entrez.email = email
                handle = Entrez.efetch(
                    db=db, id=list_of_acc_numbers[i], rettype="fasta", retmode="text"
                )
                out_handle.write(handle.read())

    except Exception:
        print(
            "An exception occurred, please double-check your accession numbers or connection"
        )


def read_fasta_files(path):
    """Reads FASTA files.
    Parameters
    ----------
    path: str
        path to the fasta file you want to read.

    Returns
    -------
    list of Bio.SeqRecord.SeqRecord
    """

    ncbi_hits = []
    for seq_record in SeqIO.parse(path, format="fasta"):
        ncbi_hits.append(seq_record)

    return ncbi_hits


def read_genbank_files(path):
    """Reads single Genbank files.
    Parameters
    ----------
    path: str
        path to the genbank file you want to read.

    Returns
    -------
    list of Bio.SeqRecord.SeqRecord
    """

    ncbi_hits = []
    for seq_record in SeqIO.parse(path, format="gb"):
        ncbi_hits.append(seq_record)

    return ncbi_hits


def retrieve_sequences_from_PDB(query: list):
    """Retrieves sequences from PDB.
    Parameters
    ----------
    query: list
        list of accession numbers in the form of strings

    Returns
    -------
    list of Bio.SeqRecord.SeqRecord
    """
    list_of_protein_seqs = []

    for q in query:
        cID = q

        baseUrl = "https://rest.uniprot.org/uniprotkb/"
        currentUrl = baseUrl + cID + ".fasta"
        response = r.get(currentUrl, timeout=30)
        response.raise_for_status()
        cData = "".join(response.text)

        Seq = StringIO(cData)
        Protein_sequence = list(SeqIO.parse(Seq, "fasta"))
        list_of_protein_seqs.append(Protein_sequence)

    return list_of_protein_seqs


ENSEMBL_REST_URL = "https://rest.ensembl.org"


def _ensembl_get(path: str, retries: int = 5):
    """GET a JSON resource from the Ensembl REST API, backing off when rate limited."""
    for attempt in range(retries):
        response = r.get(
            ENSEMBL_REST_URL + path,
            headers={"Content-Type": "application/json"},
            timeout=30,
        )
        if response.status_code != 429 and response.status_code < 500:
            break
        time.sleep(float(response.headers.get("Retry-After", 2**attempt)))
    return response


def fetch_promoter(promoter_name: str):
    """Retrieves a yeast promoter sequence, defined as the 1 kb upstream of the gene.

    The sequence used to come from YeastMine, which SGD retired in July 2024.
    It is now fetched from the Ensembl REST API (S. cerevisiae S288C), which
    returns the same 1 kb upstream flanking region.

    Parameters
    ----------
    promoter_name: str
        standard (e.g. ``"CYC1"``) or systematic (e.g. ``"YJR048W"``) gene name

    Returns
    -------
    promoter sequence : str
        empty if the gene is not found
    """
    gene = _ensembl_get(f"/lookup/symbol/saccharomyces_cerevisiae/{promoter_name}")
    if not gene.ok:
        # systematic names are Ensembl stable IDs
        gene = _ensembl_get(f"/lookup/id/{promoter_name}")
    if not gene.ok:
        return ""
    gene = gene.json()

    if gene["strand"] == 1:
        start, end = max(gene["start"] - 1000, 1), gene["start"] - 1
    else:
        start, end = gene["end"] + 1, gene["end"] + 1000
    region = f"{gene['seq_region_name']}:{start}..{end}:{gene['strand']}"

    sequence = _ensembl_get(f"/sequence/region/saccharomyces_cerevisiae/{region}")
    sequence.raise_for_status()
    return sequence.json()["seq"]


def fetch_multiple_promoters(List_of_promoter_names: list):
    """Retrieves yeast promoter sequences (1 kb upstream), see fetch_promoter.
    Parameters
    ----------
    List_of_promoter_names: list
        list of strings of promoter names fx : ['YAR035C-A', 'YGR067C', 'JEN1', 'YNR034W-A', 'ACH1']

    Returns
    -------
    list of Bio.SeqRecord.SeqRecord

    """
    # #initializing
    LIST_OF_BIOrecord_objects = []

    for i in range(0, len(List_of_promoter_names)):
        # fetching the seqs
        promoters_seq = SeqRecord(Seq(fetch_promoter(List_of_promoter_names[i])))
        promoters_seq.name = str(List_of_promoter_names[i]) + " Promoter"
        promoters_seq.id = str(List_of_promoter_names[i])
        promoters_seq.description = "Defined as being 1kb upstream of the TSS and fetched through the Ensembl REST API"

        # Append to list
        LIST_OF_BIOrecord_objects.append(promoters_seq)

    return LIST_OF_BIOrecord_objects


# --------------------------------------------------------------------------- #
# A whole genome, from the accession a FLOW document carries
#
# FLOW sends `organism.genome.accession` and never a sequence -- its schema says
# the block is "A REFERENCE, never the sequence" -- so something has to turn one
# into the other before a guide can be designed, and that something is here.
# --------------------------------------------------------------------------- #

#: NCBI's Datasets API. E-utilities cannot be given an assembly accession:
#: reaching a GCF_ through them is esearch, then elink, then efetch, three round
#: trips and the contact email NCBI asks of E-utilities callers. Datasets is one
#: request and asks for neither that nor a key.
DATASETS_API = "https://api.ncbi.nlm.nih.gov/datasets/v2alpha"

#: Where a downloaded genome is kept: one zip per accession, byte for byte as
#: NCBI served it, so what is cached is the download and not a re-rendering of
#: it that a later biopython would read differently.
GENOME_CACHE = pathlib.Path(
    os.environ.get(
        "TEEMI_GENOME_CACHE", pathlib.Path.home() / ".cache" / "teemi" / "genomes"
    )
)

#: The same pattern FLOW's schema puts on the field, so a typo is refused here
#: rather than becoming a 404 from NCBI.
_ASSEMBLY_ACCESSION = re.compile(r"^GC[AF]_[0-9]{9}\.[0-9]+$")


def download_genome(
    accession: str, cache_dir=None, timeout: int = 300
) -> pathlib.Path:
    """Fetch one assembly's annotated records, or return what is already cached.

    Parameters
    ----------
    accession : str
        An assembly accession, as in ``GCF_000011425.1``.
    cache_dir : path-like, optional
        Where to keep the zip. Defaults to :data:`GENOME_CACHE`.
    timeout : int, optional
        Seconds to wait for NCBI (default 300). A fungal genome is tens of
        megabytes, so the default is generous rather than polite.

    Returns
    -------
    pathlib.Path
        The zip NCBI served, cached.

    Notes
    -----
    The download lands in a ``.part`` file and is moved into place only once it
    is a readable zip, so an interrupted fetch cannot leave a short file that a
    later call mistakes for a complete cache entry.
    """
    if not _ASSEMBLY_ACCESSION.match(accession):
        raise ValueError(
            f"{accession!r} is not an assembly accession; it should look like "
            "GCF_000011425.1"
        )
    directory = pathlib.Path(cache_dir) if cache_dir is not None else GENOME_CACHE
    zipped = directory / f"{accession}.zip"
    if zipped.exists():
        return zipped

    directory.mkdir(parents=True, exist_ok=True)
    response = r.get(
        f"{DATASETS_API}/genome/accession/{accession}/download",
        params={"include_annotation_type": "GENOME_GBFF"},
        stream=True,
        timeout=timeout,
    )
    response.raise_for_status()

    partial = zipped.with_name(f"{accession}.zip.part")
    with partial.open("wb") as handle:
        for chunk in response.iter_content(1 << 20):
            handle.write(chunk)
    if not zipfile.is_zipfile(partial):
        partial.unlink()
        raise ValueError(
            f"NCBI returned no zip for {accession}; it may have no annotation"
        )
    partial.replace(zipped)
    return zipped


def genome_records(accession: str, cache_dir=None, timeout: int = 300) -> list:
    """Every annotated record of one assembly, chromosome or contig.

    Returns
    -------
    list of Bio.SeqRecord.SeqRecord
        Sorted by the name of the file they came from, which is the only order
        the download defines.
    """
    zipped = download_genome(accession, cache_dir=cache_dir, timeout=timeout)
    records: list = []
    with zipfile.ZipFile(zipped) as archive:
        members = sorted(n for n in archive.namelist() if n.endswith(".gbff"))
        if not members:
            raise ValueError(f"the download for {accession} holds no .gbff")
        for member in members:
            with archive.open(member) as handle:
                records.extend(
                    SeqIO.parse(io.TextIOWrapper(handle, encoding="utf-8"), "genbank")
                )
    if not records:
        raise ValueError(f"the download for {accession} parsed to no records")
    return records


@functools.lru_cache(maxsize=1)
def genome_for(accession: str, cache_dir=None) -> Dseqrecord:
    """One assembly as the single annotated record ``SgRNAargs`` asks for.

    Parameters
    ----------
    accession : str
        An assembly accession, as in ``GCF_000011425.1``.
    cache_dir : path-like, optional
        Passed to :func:`download_genome`.

    Returns
    -------
    pydna.dseqrecord.Dseqrecord
        Every chromosome or contig end to end, features shifted to match.

    Notes
    -----
    CONCATENATED, WHICH INVENTS JUNCTIONS. ``SgRNAargs`` takes one record and a
    fungal assembly is tens of them, so they are joined by
    :func:`concatenate_genbank_records`. Every join is a sequence that exists in
    no chromosome, so a guide or an off-target seed lying across one is an
    artefact of the joining. With a 13 nt seed and 82 contigs that is 81 places
    out of thirty million, which is why this is a note rather than a filter --
    but a hit reported at a junction is not a hit in the genome.

    Cached for ONE accession, because a parsed fungal genome is hundreds of
    megabytes of Python objects and a design run asks about one organism. Asking
    for a second evicts the first, and asking for the first again reparses it
    from the cached zip rather than refetching.
    """
    records = genome_records(accession, cache_dir=cache_dir)
    combined = concatenate_genbank_records(
        records, record_id=accession, record_name=accession
    )
    return Dseqrecord(combined)
