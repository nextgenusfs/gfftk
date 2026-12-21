"""
Unit tests for Batch 2 core fixes in gfftk.consensus.
"""

from unittest.mock import patch

from gfftk.consensus import (
    add_evidence,
    generate_consensus,
    get_loci,
    getAED,
    gff_writer,
    score_evidence,
)


def _write_competing_loci(tmp_path):
    """Create synthetic FASTA and GFF3 with two clean competing models: srcA and srcB."""
    seq = ["C"] * 500
    # Shared exon 1: [100, 159] (60 bp = 20 aa)
    seq[99:159] = list("ATG" + "GCT" * 19)
    # srcA exon 2: [201, 260] (60 bp = 20 aa)
    seq[200:260] = list("GAA" * 19 + "TAA")
    # srcB exon 2: [301, 360] (60 bp = 20 aa)
    seq[300:360] = list("AAA" * 19 + "TAA")

    fasta = tmp_path / "genome.fa"
    fasta.write_text(f">contig1\n{''.join(seq)}\n")

    gff = tmp_path / "models.gff3"
    gff.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "contig1\tsrcA\tgene\t100\t260\t.\t+\t.\tID=gA",
                "contig1\tsrcA\tmRNA\t100\t260\t.\t+\t.\tID=mA;Parent=gA",
                "contig1\tsrcA\texon\t100\t159\t.\t+\t.\tID=eA1;Parent=mA",
                "contig1\tsrcA\texon\t201\t260\t.\t+\t.\tID=eA2;Parent=mA",
                "contig1\tsrcA\tCDS\t100\t159\t.\t+\t0\tID=cA1;Parent=mA",
                "contig1\tsrcA\tCDS\t201\t260\t.\t+\t0\tID=cA2;Parent=mA",
                "contig1\tsrcB\tgene\t100\t360\t.\t+\t.\tID=gB",
                "contig1\tsrcB\tmRNA\t100\t360\t.\t+\t.\tID=mB;Parent=gB",
                "contig1\tsrcB\texon\t100\t159\t.\t+\t.\tID=eB1;Parent=mB",
                "contig1\tsrcB\texon\t301\t360\t.\t+\t.\tID=eB2;Parent=mB",
                "contig1\tsrcB\tCDS\t100\t159\t.\t+\t0\tID=cB1;Parent=mB",
                "contig1\tsrcB\tCDS\t301\t360\t.\t+\t0\tID=cB2;Parent=mB",
            ]
        )
        + "\n"
    )
    return str(fasta), str(gff)


def _extract_gene_spans(gff_path):
    spans = []
    for line in gff_path.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        cols = line.split("\t")
        if cols[2] == "gene":
            spans.append((int(cols[3]), int(cols[4])))
    return spans


class TestConsensusBatch2:
    """Tests for Batch 2 consensus correctness and memory fixes."""

    def test_generate_consensus_respects_weights_and_avoids_unused_fasta_loading(self, tmp_path):
        fasta, gff = _write_competing_loci(tmp_path)

        with patch(
            "gfftk.consensus.FASTA",
            side_effect=AssertionError("unused FASTA should not be loaded"),
        ):
            out_b = tmp_path / "prefer_b.gff3"
            generate_consensus(
                fasta,
                [gff],
                False,
                False,
                ["srcA:0", "srcB:2"],
                str(out_b),
                minscore=1,
                utrs=False,
                num_processes=1,
                log=lambda _msg: None,
            )
            assert _extract_gene_spans(out_b) == [(100, 360)]

            out_a = tmp_path / "prefer_a.gff3"
            generate_consensus(
                fasta,
                [gff],
                False,
                False,
                ["srcA:2", "srcB:0"],
                str(out_a),
                minscore=1,
                utrs=False,
                num_processes=1,
                log=lambda _msg: None,
            )
            assert _extract_gene_spans(out_a) == [(100, 260)]

    def test_add_evidence_minus_strand_independent_of_plus_hits(self):
        # Case A: contig has NO plus-strand loci and one minus-strand locus
        loci_no_plus = {
            "c1": {
                "+": [],
                "-": [
                    {
                        "locus": (100, 500),
                        "genes": [],
                        "proteins": [],
                        "transcripts": [],
                        "repeats": [],
                    }
                ],
            }
        }
        evidence_a = {
            "e1": {
                "contig": "c1",
                "strand": "-",
                "location": (100, 500),
                "source": "miniprot",
                "coords": [(100, 500)],
            }
        }
        add_evidence(loci_no_plus, evidence_a, source="proteins")
        assert len(loci_no_plus["c1"]["-"][0]["proteins"]) == 1
        assert loci_no_plus["c1"]["-"][0]["proteins"][0][0] == "e1"

        # Case B: last plus-strand locus has 0 hits; minus-strand locus has a hit
        loci_last_plus_empty = {
            "c1": {
                "+": [
                    {
                        "locus": (100, 200),
                        "genes": [],
                        "proteins": [],
                        "transcripts": [],
                        "repeats": [],
                    },
                    {
                        "locus": (800, 900),
                        "genes": [],
                        "proteins": [],
                        "transcripts": [],
                        "repeats": [],
                    },
                ],
                "-": [
                    {
                        "locus": (300, 600),
                        "genes": [],
                        "proteins": [],
                        "transcripts": [],
                        "repeats": [],
                    }
                ],
            }
        }
        evidence_b = {
            "ep": {
                "contig": "c1",
                "strand": "+",
                "location": (100, 200),
                "source": "miniprot",
                "coords": [(100, 200)],
            },
            "em": {
                "contig": "c1",
                "strand": "-",
                "location": (300, 600),
                "source": "miniprot",
                "coords": [(300, 600)],
            },
        }
        add_evidence(loci_last_plus_empty, evidence_b, source="proteins")
        assert len(loci_last_plus_empty["c1"]["+"][0]["proteins"]) == 1
        assert len(loci_last_plus_empty["c1"]["+"][1]["proteins"]) == 0
        assert len(loci_last_plus_empty["c1"]["-"][0]["proteins"]) == 1
        assert loci_last_plus_empty["c1"]["-"][0]["proteins"][0][0] == "em"

    def test_score_evidence_minus_strand_descending_coords_and_empty(self):
        g_desc = [(500, 600), (300, 400), (100, 200)]
        g_asc = [(100, 200), (300, 400), (500, 600)]
        e_exact = [(100, 200), (300, 400), (500, 600)]

        assert score_evidence(g_desc, e_exact) == 20
        assert score_evidence(g_desc, e_exact) == score_evidence(g_asc, e_exact)

        # Partial overlap sharing both intron junctions (200-300 and 400-500)
        e_partial = [(120, 200), (300, 400), (500, 580)]
        desc_score = score_evidence(g_desc, e_partial)
        asc_score = score_evidence(g_asc, e_partial)
        assert desc_score == asc_score
        assert desc_score > 10

        # Empty coordinate lists must return 0 instead of raising IndexError
        assert score_evidence([], [(100, 200)]) == 0
        assert score_evidence([(100, 200)], []) == 0

    def test_getAED_multi_exon_overlap_and_zero_length_bounds(self):
        # Intron retention: single spanning exon vs 3 exons
        # rLen = 200 + 200 + 300 = 700, qLen = 900, TPbases = 700
        # SN = 1.0, SP = 700/900, AED = 1 - (1 + 700/900) / 2 = 1/9 ~= 0.111111
        expected_aed = 1.0 - (1.0 + 700.0 / 900.0) / 2.0
        aed_fwd = getAED([(100, 1000)], [(100, 300), (400, 600), (700, 1000)])
        aed_rev = getAED([(100, 300), (400, 600), (700, 1000)], [(100, 1000)])

        assert 0.0 <= aed_fwd <= 1.0
        assert abs(aed_fwd - expected_aed) < 1e-6
        assert abs(aed_rev - expected_aed) < 1e-6

        # Empty and 1-bp non-identical exons must not raise ZeroDivisionError
        assert getAED([], [(100, 200)]) == 1.0
        assert getAED([(100, 200)], []) == 1.0
        assert getAED([(100, 100)], [(200, 200)]) == 1.0

        # Identical exons in opposite order must yield 0.0
        assert getAED([(300, 400), (100, 200)], [(100, 200), (300, 400)]) == 0.0

    def test_gff_writer_unique_utr3p_ids(self, tmp_path):
        out_gff = tmp_path / "utr.gff3"
        consensus = {
            "g1": {
                "contig": "contig1",
                "strand": "+",
                "locus": "locus_1",
                "codon_start": 1,
                "coords": [(100, 450)],
                "cds": [(150, 400)],
                "location": (100, 450),
                "score": 20,
                "source": "augustus",
                "has_utrs": True,
                "five_prime_utr": [(100, 149)],
                "three_prime_utr": [(401, 450)],
            }
        }
        gff_writer(consensus, str(out_gff))

        ids = []
        utr5_ids = []
        utr3_ids = []
        for line in out_gff.read_text().splitlines():
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            attrs = dict(
                field.split("=", 1) for field in cols[8].strip(";").split(";") if "=" in field
            )
            if "ID" in attrs:
                ids.append(attrs["ID"])
            if cols[2] == "five_prime_UTR":
                utr5_ids.append(attrs["ID"])
            elif cols[2] == "three_prime_UTR":
                utr3_ids.append(attrs["ID"])

        assert utr5_ids == ["CGM_000001.utr5p.1"]
        assert utr3_ids == ["CGM_000001.utr3p.1"]
        assert len(ids) == len(set(ids))

    def test_get_loci_skips_non_coding_and_cds_less_genes(self):
        annot = {
            "g_coding": {
                "contig": "contig1",
                "location": (100, 400),
                "strand": "+",
                "source": "augustus",
                "CDS": [[(100, 400)]],
                "codon_start": [1],
                "protein": ["MAAA*"],
                "pseudo": False,
                "5UTR": [[]],
                "3UTR": [[]],
            },
            "g_trna": {
                "contig": "contig1",
                "location": (500, 580),
                "strand": "+",
                "source": "trnascan",
                "CDS": [[]],
                "codon_start": [None],
                "protein": [None],
                "pseudo": False,
                "5UTR": [[]],
                "3UTR": [[]],
            },
            "g_nocds": {
                "contig": "contig1",
                "location": (700, 900),
                "strand": "+",
                "source": "augustus",
                "CDS": [[]],
                "codon_start": [None],
                "protein": [None],
                "pseudo": False,
                "5UTR": [[]],
                "3UTR": [[]],
            },
        }
        loci, n_loci, _ = get_loci(annot)
        assert n_loci == 1
        assert len(loci["contig1"]["+"]) == 1
        assert loci["contig1"]["+"][0]["genes"][0][0] == "g_coding"
