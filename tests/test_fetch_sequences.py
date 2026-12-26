#!/usr/bin/env python

# Test fetch_sequences module
from teemi.design.fetch_sequences import *
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, FeatureLocation
from Bio.SeqRecord import SeqRecord

def test_retrieve_sequences_from_ncbi():
    # random acc_number
    acc_numbers = ['Q05001']
    # call the function: 
    assert retrieve_sequences_from_ncbi(acc_numbers, '../tests/files_for_testing/test_fetch.fasta') == None

    # check if it is the correct sequences
    Q05001_seq = SeqIO.read('../teemi/tests/files_for_testing/test_fetch.fasta', 'fasta')
    assert str(Q05001_seq.seq[:10]) == 'MDSSSEKLSP'
    assert Q05001_seq.id == 'sp|Q05001.1|NCPR_CATRO'
 
def test_read_fasta_files(): 
    sequences = read_fasta_files('../teemi/tests/files_for_testing/test_fetch.fasta')
    assert sequences[0].seq[:10] == 'MDSSSEKLSP'
    assert sequences[0].id == 'sp|Q05001.1|NCPR_CATRO'

def test_retrieve_sequences_from_PDB(): 
    acc_numbers = ['Q1PQK4']
    sequences = retrieve_sequences_from_PDB(acc_numbers)
    assert str(sequences[0][0].seq[:10]) == 'MQSTTSVKLS'
    assert str(sequences[0][0].id) == 'sp|A0A2U1LIM9|NCPR1_ARTAN'


def test_read_genbank_files():
    test_gb = read_genbank_files('../teemi/tests/files_for_testing/MIA-HA-1.gb')
    assert str(test_gb[0].seq[20:30]) == 'AGTTATATAG'
    assert test_gb[0].name == 'MIA-HA-1'


def test_concatenate_genbank_records():
    feature_a = SeqFeature(FeatureLocation(5, 10, strand=1), type='CDS')
    feature_a.qualifiers['locus_tag'] = ['GENE_A']
    feature_b = SeqFeature(FeatureLocation(2, 6, strand=-1), type='CDS')
    feature_b.qualifiers['locus_tag'] = ['GENE_B']

    record_a = SeqRecord(Seq('A' * 20), id='chrom1', name='chrom1', features=[feature_a])
    record_b = SeqRecord(Seq('T' * 15), id='chrom2', name='chrom2', features=[feature_b])

    combined_record = concatenate_genbank_records(
        [record_a, record_b],
        record_id='aspergillus_combined',
        record_name='aspergillus_combined',
    )

    assert len(combined_record.seq) == 35
    assert combined_record.id == 'aspergillus_combined'
    assert combined_record.name == 'aspergillus_combined'
    assert len(combined_record.features) == 2
    assert int(combined_record.features[0].location.start) == 5
    assert int(combined_record.features[0].location.end) == 10
    assert int(combined_record.features[1].location.start) == 22
    assert int(combined_record.features[1].location.end) == 26
    assert combined_record.features[1].qualifiers['locus_tag'] == ['GENE_B']


# ---------------------------------------------------------------------------
# Additional tests - all network access is mocked
# ---------------------------------------------------------------------------
import teemi.design.fetch_sequences as fetch_sequences


class _FakeEntrezHandle:
    def __init__(self, text):
        self._text = text

    def read(self):
        return self._text


def test_retrieve_sequences_from_ncbi_writes_fasta(tmp_path, monkeypatch):
    fasta_records = {
        'ACC_1': '>ACC_1 first protein\nMDSSSEKLSP\n',
        'ACC_2': '>ACC_2 second protein\nMQSTTSVKLS\n',
    }
    calls = []

    def fake_efetch(db, id, rettype, retmode):
        calls.append({'db': db, 'id': id, 'rettype': rettype, 'retmode': retmode})
        return _FakeEntrezHandle(fasta_records[id])

    monkeypatch.setattr(fetch_sequences.Entrez, 'efetch', fake_efetch)
    out_file = tmp_path / 'ncbi_hits.fasta'

    assert retrieve_sequences_from_ncbi(['ACC_1', 'ACC_2'], str(out_file)) is None

    # one efetch call per accession number, all of them from the protein db
    assert [call['id'] for call in calls] == ['ACC_1', 'ACC_2']
    assert {call['db'] for call in calls} == {'protein'}
    assert {call['rettype'] for call in calls} == {'fasta'}
    assert {call['retmode'] for call in calls} == {'text'}
    assert fetch_sequences.Entrez.email == 'youremail@gmail.com'

    # the responses are concatenated into one fasta file
    assert out_file.read_text() == fasta_records['ACC_1'] + fasta_records['ACC_2']
    written = read_fasta_files(str(out_file))
    assert [record.id for record in written] == ['ACC_1', 'ACC_2']
    assert str(written[0].seq) == 'MDSSSEKLSP'
    assert str(written[1].seq) == 'MQSTTSVKLS'


def test_retrieve_sequences_from_ncbi_db_argument(tmp_path, monkeypatch):
    used_db = []

    def fake_efetch(db, id, rettype, retmode):
        used_db.append(db)
        return _FakeEntrezHandle('>%s\nACGT\n' % id)

    monkeypatch.setattr(fetch_sequences.Entrez, 'efetch', fake_efetch)
    out_file = tmp_path / 'nuc.fasta'

    retrieve_sequences_from_ncbi(['X1'], str(out_file), db='nucleotide')

    assert used_db == ['nucleotide']
    assert out_file.read_text() == '>X1\nACGT\n'


def test_retrieve_sequences_from_ncbi_handles_failure(tmp_path, monkeypatch, capsys):
    def fake_efetch(**kwargs):
        raise OSError('no connection')

    monkeypatch.setattr(fetch_sequences.Entrez, 'efetch', fake_efetch)
    out_file = tmp_path / 'broken.fasta'

    assert retrieve_sequences_from_ncbi(['BAD_ACC'], str(out_file)) is None
    assert 'An exception occurred' in capsys.readouterr().out
    assert out_file.read_text() == ''


def test_retrieve_sequences_from_PDB(monkeypatch):
    fasta = {
        'Q1PQK4': '>sp|Q1PQK4|TEST_PROT test protein\nMQSTTSVKLS\n',
        'Q05001': '>sp|Q05001|OTHER_PROT other protein\nMDSSSEKLSP\n',
    }
    requested_urls = []

    class _FakeResponse:
        def __init__(self, text):
            self.text = text

        def raise_for_status(self):
            pass

    def fake_get(url, timeout):
        requested_urls.append(url)
        accession = url.rsplit('/', 1)[-1].replace('.fasta', '')
        return _FakeResponse(fasta[accession])

    monkeypatch.setattr(fetch_sequences.r, 'get', fake_get)

    sequences = retrieve_sequences_from_PDB(['Q1PQK4', 'Q05001'])

    assert requested_urls == [
        'https://rest.uniprot.org/uniprotkb/Q1PQK4.fasta',
        'https://rest.uniprot.org/uniprotkb/Q05001.fasta',
    ]
    assert len(sequences) == 2
    assert str(sequences[0][0].seq) == 'MQSTTSVKLS'
    assert sequences[0][0].id == 'sp|Q1PQK4|TEST_PROT'
    assert str(sequences[1][0].seq) == 'MDSSSEKLSP'


class _FakeResponse:
    def __init__(self, status_code, payload=None, headers=None):
        self.status_code = status_code
        self.ok = status_code < 400
        self._payload = payload
        self.headers = headers or {}

    def json(self):
        return self._payload

    def raise_for_status(self):
        if not self.ok:
            raise RuntimeError(self.status_code)


def _fake_ensembl(monkeypatch, routes):
    """Serve Ensembl REST paths from ``routes`` ({path: [responses]}); record calls."""
    calls = []

    def fake_get(url, headers=None, timeout=None):
        path = url[len(fetch_sequences.ENSEMBL_REST_URL):]
        calls.append(path)
        assert headers == {"Content-Type": "application/json"}
        assert timeout == 30
        responses = routes.get(path, [_FakeResponse(400)])
        return responses.pop(0) if len(responses) > 1 else responses[0]

    monkeypatch.setattr(fetch_sequences.r, "get", fake_get)
    monkeypatch.setattr(fetch_sequences.time, "sleep", lambda seconds: None)
    return calls


def test_fetch_promoter_plus_strand_gene(monkeypatch):
    calls = _fake_ensembl(monkeypatch, {
        "/lookup/symbol/saccharomyces_cerevisiae/CYC1": [
            _FakeResponse(200, {"seq_region_name": "X", "start": 5000, "end": 5330, "strand": 1}),
        ],
        "/sequence/region/saccharomyces_cerevisiae/X:4000..4999:1": [
            _FakeResponse(200, {"seq": "GAGGCACCAGCGTCAGCATT"}),
        ],
    })

    assert fetch_promoter("CYC1") == "GAGGCACCAGCGTCAGCATT"
    assert calls == [
        "/lookup/symbol/saccharomyces_cerevisiae/CYC1",
        "/sequence/region/saccharomyces_cerevisiae/X:4000..4999:1",
    ]


def test_fetch_promoter_minus_strand_systematic_name(monkeypatch):
    # systematic names are not symbols, so the lookup falls back to the stable ID
    calls = _fake_ensembl(monkeypatch, {
        "/lookup/id/YGR067C": [
            _FakeResponse(200, {"seq_region_name": "VII", "start": 100, "end": 2000, "strand": -1}),
        ],
        "/sequence/region/saccharomyces_cerevisiae/VII:2001..3000:-1": [
            _FakeResponse(200, {"seq": "AGACAACCTA"}),
        ],
    })

    assert fetch_promoter("YGR067C") == "AGACAACCTA"
    assert calls[:2] == [
        "/lookup/symbol/saccharomyces_cerevisiae/YGR067C",
        "/lookup/id/YGR067C",
    ]


def test_fetch_promoter_clamps_at_chromosome_start_and_retries(monkeypatch):
    calls = _fake_ensembl(monkeypatch, {
        "/lookup/symbol/saccharomyces_cerevisiae/TEL1": [
            _FakeResponse(429, headers={"Retry-After": "0"}),
            _FakeResponse(200, {"seq_region_name": "I", "start": 300, "end": 900, "strand": 1}),
        ],
        "/sequence/region/saccharomyces_cerevisiae/I:1..299:1": [
            _FakeResponse(503),
            _FakeResponse(200, {"seq": "ACGT"}),
        ],
    })

    assert fetch_promoter("TEL1") == "ACGT"
    assert calls == [
        "/lookup/symbol/saccharomyces_cerevisiae/TEL1",
        "/lookup/symbol/saccharomyces_cerevisiae/TEL1",
        "/sequence/region/saccharomyces_cerevisiae/I:1..299:1",
        "/sequence/region/saccharomyces_cerevisiae/I:1..299:1",
    ]


def test_fetch_promoter_without_hits(monkeypatch):
    _fake_ensembl(monkeypatch, {})

    assert fetch_promoter('NOT_A_GENE') == ''


def test_fetch_multiple_promoters(monkeypatch):
    promoters = {'YAR035C-A': 'CCCTGGTGGC', 'YGR067C': 'AGACAACCTA'}
    monkeypatch.setattr(
        fetch_sequences, 'fetch_promoter', lambda name: promoters[name]
    )

    records = fetch_multiple_promoters(['YAR035C-A', 'YGR067C'])

    assert len(records) == 2
    assert str(records[0].seq) == 'CCCTGGTGGC'
    assert str(records[1].seq) == 'AGACAACCTA'
    assert records[0].id == 'YAR035C-A'
    assert records[1].id == 'YGR067C'
    assert records[0].name == 'YAR035C-A Promoter'
    assert records[1].name == 'YGR067C Promoter'
    assert records[0].description == (
        'Defined as being 1kb upstream of the TSS and fetched through the Ensembl REST API'
    )


# --------------------------------------------------------------------------- #
# A whole genome from an assembly accession
#
# No test here reaches NCBI. Two of them write the zip into the cache directory
# first, which is the whole point of the cache: the fetch is skipped, so the
# parsing and the joining are exercised on a genome small enough to read.
# --------------------------------------------------------------------------- #

import io
import zipfile

import pytest
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq


def _contig(name: str, sequence: str, locus_tag: str) -> SeqRecord:
    """One annotated contig, with a single gene feature on it."""
    record = SeqRecord(Seq(sequence), id=name, name=name, description=name)
    record.annotations = {"molecule_type": "DNA"}
    record.features = [
        SeqFeature(
            FeatureLocation(2, len(sequence) - 2),
            type="gene",
            qualifiers={"locus_tag": [locus_tag]},
        )
    ]
    return record


def _cached_zip(directory, accession: str, records) -> None:
    """Put a download in the cache, so no fetch is attempted."""
    directory.mkdir(parents=True, exist_ok=True)
    text = io.StringIO()
    SeqIO.write(records, text, "genbank")
    with zipfile.ZipFile(directory / f"{accession}.zip", "w") as archive:
        archive.writestr(
            f"ncbi_dataset/data/{accession}/genomic.gbff", text.getvalue()
        )


@pytest.mark.parametrize(
    "bad", ["", "nonsense", "GCF_123", "GCF_000011425", "GCX_000011425.1"]
)
def test_an_accession_that_is_not_one_is_refused_before_any_request(bad, tmp_path):
    with pytest.raises(ValueError, match="assembly accession"):
        fetch_sequences.download_genome(bad, cache_dir=tmp_path)


def test_a_cached_download_is_not_fetched_again(tmp_path, monkeypatch):
    def forbidden(*args, **kwargs):
        raise AssertionError("a cached accession was fetched again")

    monkeypatch.setattr(fetch_sequences.r, "get", forbidden)
    _cached_zip(tmp_path, "GCF_000011425.1", [_contig("c1", "ACGT" * 10, "T_0001")])
    assert fetch_sequences.download_genome(
        "GCF_000011425.1", cache_dir=tmp_path
    ) == tmp_path / "GCF_000011425.1.zip"


def test_every_contig_in_the_download_is_read(tmp_path):
    _cached_zip(
        tmp_path,
        "GCA_000011425.1",
        [_contig("c1", "ACGT" * 10, "T_0001"), _contig("c2", "TTGC" * 5, "T_0002")],
    )
    records = fetch_sequences.genome_records("GCA_000011425.1", cache_dir=tmp_path)
    assert [x.id for x in records] == ["c1", "c2"]


def test_the_genome_is_one_record_with_the_features_shifted(tmp_path):
    """What `SgRNAargs` is given: one record, every contig's features on it at
    the offset the joining put them, so a locus tag still names its own bases."""
    first, second = _contig("c1", "ACGT" * 10, "T_0001"), _contig("c2", "TTGC" * 5, "T_0002")
    _cached_zip(tmp_path, "GCF_000011425.1", [first, second])
    fetch_sequences.genome_for.cache_clear()

    genome = fetch_sequences.genome_for("GCF_000011425.1", tmp_path)

    assert len(genome.seq) == len(first.seq) + len(second.seq)
    assert len(genome.features) == 2
    moved = genome.features[1]
    assert moved.qualifiers["locus_tag"] == ["T_0002"]
    assert int(moved.location.start) == len(first.seq) + 2
    assert str(genome.seq[moved.location.start : moved.location.end]) == str(
        second.seq[2 : len(second.seq) - 2]
    )


def test_the_genome_is_parsed_once_per_accession(tmp_path):
    """The cache that matters at runtime: parsing a fungal genome is the slow
    step, and a design run asks about one organism."""
    _cached_zip(tmp_path, "GCF_000011425.1", [_contig("c1", "ACGT" * 10, "T_0001")])
    fetch_sequences.genome_for.cache_clear()

    once = fetch_sequences.genome_for("GCF_000011425.1", tmp_path)
    again = fetch_sequences.genome_for("GCF_000011425.1", tmp_path)
    assert once is again
    assert fetch_sequences.genome_for.cache_info().hits == 1


def test_a_download_that_is_not_a_zip_is_refused_and_not_cached(tmp_path, monkeypatch):
    """An error page saved as a cache entry would be served forever."""

    class NotAZip:
        def raise_for_status(self):
            return None

        def iter_content(self, size):
            yield b"<html>no such assembly</html>"

    monkeypatch.setattr(fetch_sequences.r, "get", lambda *a, **k: NotAZip())
    with pytest.raises(ValueError, match="no zip"):
        fetch_sequences.download_genome("GCF_999999999.1", cache_dir=tmp_path)
    assert list(tmp_path.iterdir()) == []


def test_the_request_asks_ncbi_for_the_annotated_records(tmp_path, monkeypatch):
    """GBFF and not FASTA: the guide finder reads locus tags off features, so a
    download without annotation would parse and then find no genes."""
    seen = {}

    class Zipped:
        def raise_for_status(self):
            return None

        def iter_content(self, size):
            buffer = io.BytesIO()
            with zipfile.ZipFile(buffer, "w") as archive:
                archive.writestr("ncbi_dataset/data/genomic.gbff", "")
            yield buffer.getvalue()

    def capture(url, params=None, stream=None, timeout=None):
        seen.update(url=url, params=params)
        return Zipped()

    monkeypatch.setattr(fetch_sequences.r, "get", capture)
    fetch_sequences.download_genome("GCF_000011425.1", cache_dir=tmp_path)
    assert seen["url"].endswith("/genome/accession/GCF_000011425.1/download")
    assert seen["params"] == {"include_annotation_type": "GENOME_GBFF"}
