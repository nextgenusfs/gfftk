"""
Batch 5 unit tests for gfftk.gff: GTF parsers/round-trips, percent-decoding,
in-memory streams, feature allowlists, ##FASTA stopping, deferred CDS/intron
helpers, dict2gff3, and _longest_orf.
"""

import io
import logging

from gfftk.fasta import RevComp, translate
from gfftk.gff import (
    _detect_format,
    _detect_gtf_format,
    _gff_alignment_parser,
    _gff_default_parser,
    _gff_miniprot_parser,
    _gff_ncbi_parser,
    _gtf_default_parser,
    _gtf_genemark_parser,
    _gtf_jgi_parser,
    _handle_mrna_without_exons,
    _longest_orf,
    _process_deferred_cds,
    _process_introns_to_exons,
    _subtract_introns_from_region,
    dict2gff3,
    dict2gtf,
    gff2dict,
    gtf2dict,
    is_combined_gff_fasta,
    split_combined_gff_fasta,
)


def _fasta_file(tmp_path, seq_dict):
    fp = tmp_path / "genome.fa"
    lines = []
    for k, v in seq_dict.items():
        lines.append(f">{k}\n{v}\n")
    fp.write_text("".join(lines))
    return str(fp)


def _make_seq(length=1000, fill="A"):
    return fill * length


class TestBatch5GTF:
    def test_gtf2dict_formats_debug_logger_and_quoted_spaces(self, tmp_path):
        # Complete + strand CDS: ATG + 10*GCT + TAA = 36 bp (1-36)
        cds = "ATG" + "GCT" * 10 + "TAA"
        seq = "C" * 99 + cds + "C" * 200
        fasta = _fasta_file(tmp_path, {"chr1": seq})
        gtf = tmp_path / "test.gtf"
        gtf.write_text(
            'chr1\tsrc\tgene\t100\t135\t.\t+\t.\tgene_id "g1"; gene_name "protein kinase A" ;\n'
            'chr1\tsrc\ttranscript\t100\t135\t.\t+\t.\tgene_id "g1"; transcript_id "t1"; transcript_biotype "protein_coding";\n'
            'chr1\tsrc\texon\t100\t135\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
            'chr1\tsrc\tCDS\t100\t132\t.\t+\t0\tgene_id "g1"; transcript_id "t1";\n'
            'chr1\tsrc\tstop_codon\t133\t135\t.\t+\t0\tgene_id "g1"; transcript_id "t1";\n'
            'chrMissing\tsrc\tCDS\t1\t9\t.\t+\t0\tgene_id "g2"; transcript_id "t2";\n'
        )
        # Should detect default (not JGI), handle debug=True with <10 errors and logging.Logger
        parser, fmt = _detect_gtf_format(str(gtf))
        assert fmt == "default"
        assert parser is _gtf_default_parser

        logger = logging.getLogger("test_batch5_gtf")
        parsed = gtf2dict(str(gtf), fasta, gtf_format="default", debug=True, logger=logger)
        assert "g1" in parsed
        assert parsed["g1"]["name"] == "protein kinase A"
        assert parsed["g1"]["CDS"][0] == [(100, 135)]
        assert parsed["g1"]["protein"][0].endswith("*")

        # Also test explicit gtf_format="jgi" does not raise UnboundLocalError
        jgi_gtf = tmp_path / "jgi.gtf"
        jgi_gtf.write_text(
            'chr1\tJGI\texon\t100\t135\t.\t+\t.\tname "jg1"; transcriptId 1;\n'
            'chr1\tJGI\tCDS\t100\t135\t.\t+\t0\tname "jg1"; proteinId 1;\n'
        )
        parsed_jgi = gtf2dict(str(jgi_gtf), fasta, gtf_format="jgi")
        assert "jg1" in parsed_jgi

    def test_gtf_default_exon_without_transcript_no_typeerror(self, tmp_path):
        seq = _make_seq(400)
        fasta = _fasta_file(tmp_path, {"chr1": seq})
        gtf = tmp_path / "orphan_exon.gtf"
        gtf.write_text('chr1\tsrc\texon\t10\t100\t.\t+\t.\ttranscript_id "t1"; name "g_orphan";\n')
        raw, _ = _gtf_default_parser(str(gtf), fasta, {})
        assert "g_orphan" in raw

    def test_detect_gtf_format_geneless_standard_vs_jgi(self, tmp_path):
        # Standard gene-less GTF with gene_id/transcript_id must NOT be detected as JGI
        std = io.StringIO(
            "\n# comment\n"
            'chr1\tsrc\texon\t10\t50\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
            'chr1\tsrc\tCDS\t10\t50\t.\t+\t0\tgene_id "g1"; transcript_id "t1";\n'
        )
        _, fmt = _detect_gtf_format(std)
        assert fmt == "default"

        jgi = io.StringIO(
            'chr1\tJGI\texon\t10\t50\t.\t+\t.\tname "jg1"; transcriptId 1;\n'
            'chr1\tJGI\tCDS\t10\t50\t.\t+\t0\tname "jg1"; proteinId 1;\n'
        )
        _, fmt_jgi = _detect_gtf_format(jgi)
        assert fmt_jgi == "jgi"

        gm = io.StringIO(
            'chr1\tGeneMark.hmm3\tCDS\t10\t50\t.\t+\t0\tgene_id "g1"; transcript_id "t1";\n'
        )
        _, fmt_gm = _detect_gtf_format(gm)
        assert fmt_gm == "genemark"

    def test_dict2gtf_roundtrip_plus_and_minus_reconciles_stop_codon(self, tmp_path):
        # Plus gene: 2 exons (100-120 = 21bp, 150-170 = 21bp -> 42bp)
        plus_cds = "ATG" + "GCT" * 12 + "TAA"
        # Minus gene: 2 exons (300-320, 350-370 -> 42bp)
        minus_cds_fwd = "ATG" + "AAA" * 12 + "TGA"
        minus_cds_genomic = RevComp(minus_cds_fwd)

        seq = list("C" * 500)
        seq[99:120] = list(plus_cds[:21])
        seq[149:170] = list(plus_cds[21:])
        seq[349:370] = list(minus_cds_genomic[21:])
        seq[299:320] = list(minus_cds_genomic[:21])
        fasta = _fasta_file(tmp_path, {"chr1": "".join(seq)})

        gff_in = tmp_path / "in.gff3"
        gff_in.write_text(
            "##gff-version 3\n"
            "chr1\tsrc\tgene\t100\t170\t.\t+\t.\tID=gp\n"
            "chr1\tsrc\tmRNA\t100\t170\t.\t+\t.\tID=gp-T1;Parent=gp\n"
            "chr1\tsrc\texon\t100\t120\t.\t+\t.\tID=gp.e1;Parent=gp-T1\n"
            "chr1\tsrc\texon\t150\t170\t.\t+\t.\tID=gp.e2;Parent=gp-T1\n"
            "chr1\tsrc\tCDS\t100\t120\t.\t+\t0\tID=gp.c1;Parent=gp-T1\n"
            "chr1\tsrc\tCDS\t150\t170\t.\t+\t0\tID=gp.c2;Parent=gp-T1\n"
            "chr1\tsrc\tgene\t300\t370\t.\t-\t.\tID=gm\n"
            "chr1\tsrc\tmRNA\t300\t370\t.\t-\t.\tID=gm-T1;Parent=gm\n"
            "chr1\tsrc\texon\t350\t370\t.\t-\t.\tID=gm.e1;Parent=gm-T1\n"
            "chr1\tsrc\texon\t300\t320\t.\t-\t.\tID=gm.e2;Parent=gm-T1\n"
            "chr1\tsrc\tCDS\t350\t370\t.\t-\t0\tID=gm.c1;Parent=gm-T1\n"
            "chr1\tsrc\tCDS\t300\t320\t.\t-\t0\tID=gm.c2;Parent=gm-T1\n"
        )
        orig = gff2dict(str(gff_in), fasta)
        gtf_out = tmp_path / "roundtrip.gtf"
        dict2gtf(orig, output=str(gtf_out))

        rt = gtf2dict(str(gtf_out), fasta)
        assert rt["gp"]["CDS"][0] == orig["gp"]["CDS"][0]
        assert rt["gp"]["protein"][0] == orig["gp"]["protein"][0]
        assert rt["gp"]["protein"][0].endswith("*")
        assert rt["gm"]["CDS"][0] == orig["gm"]["CDS"][0]
        assert rt["gm"]["protein"][0] == orig["gm"]["protein"][0]
        assert rt["gm"]["protein"][0].endswith("*")

    def test_gtf_genemark_parser_fixes(self, tmp_path):
        fasta = _fasta_file(tmp_path, {"chr1": _make_seq(400)})
        gm = tmp_path / "gm.gtf"
        gm.write_text(
            'chr1\tGeneMark.hmm3\ttranscript\t10\t100\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
            'chr1\tGeneMark.hmm3\tCDS\t10\t100\t.\t+\t.\ttranscript_id "t1";\n'
            'chr1\tGeneMark.hmm3\tCDS\t200\t250\t.\t+\t0\tgene_id "g2";\n'
            'chr1\tGeneMark.hmm3\ttranscript\t10\t120\t.\t+\t.\tgene_id "g1"; transcript_id "t2";\n'
        )
        raw, _ = _gtf_genemark_parser(str(gm), fasta, {})
        assert raw["g1"]["db_xref"] == [[], []]
        assert raw["g1"]["go_terms"] == [[], []]
        assert raw["g1"]["EC_number"] == [[], []]
        assert raw["g1"]["note"] == [[], []]
        assert raw["g1"]["type"] == ["mRNA", "mRNA"]
        assert raw["g1"]["phase"][0] == ["?"]

    def test_gtf_jgi_parser_isoforms_ncrna_and_cds_first(self, tmp_path):
        fasta = _fasta_file(tmp_path, {"chr1": _make_seq(600)})
        jgi = tmp_path / "jgi.gtf"
        jgi.write_text(
            # Two isoforms under same gene name
            'chr1\tJGI\texon\t10\t60\t.\t+\t.\tname "g1"; transcriptId 1;\n'
            'chr1\tJGI\tCDS\t10\t60\t.\t+\t0\tname "g1"; proteinId 1;\n'
            'chr1\tJGI\texon\t10\t90\t.\t+\t.\tname "g1"; transcriptId 2;\n'
            'chr1\tJGI\tCDS\t10\t90\t.\t+\t0\tname "g1"; proteinId 2;\n'
            # Exon-only gene -> ncRNA
            'chr1\tJGI\texon\t200\t260\t.\t+\t.\tname "nc1"; transcriptId 3;\n'
            # CDS before exon -> no duplicated exon 0
            'chr1\tJGI\tCDS\t300\t360\t.\t+\t.\tname "cf1"; proteinId 4;\n'
            'chr1\tJGI\texon\t300\t360\t.\t+\t.\tname "cf1"; transcriptId 4;\n'
        )
        raw, _ = _gtf_jgi_parser(str(jgi), fasta, {})
        assert len(raw["g1"]["ids"]) == 2
        assert raw["nc1"]["type"] == ["ncRNA"]
        assert raw["cf1"]["mRNA"][0] == [(300, 360)]
        assert raw["cf1"]["phase"][0] == ["?"]


class TestBatch5GFFParsersEscapingStreams:
    def test_percent_encoded_delimiters_preserved(self, tmp_path):
        fasta = _fasta_file(tmp_path, {"chr1": _make_seq(300)})
        gff = tmp_path / "esc.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "chr1\tsrc\tgene\t10\t100\t.\t+\t.\tID=g1;Name=gene%3B1\n"
            "chr1\tsrc\tmRNA\t10\t100\t.\t+\t.\tID=m1;Parent=g1;product=a%3Bb%3Dc%2Cd;Note=hello%2C%20world%3Btest,second\n"
            "chr1\tsrc\texon\t10\t100\t.\t+\t.\tID=e1;Parent=m1\n"
        )
        raw, _ = _gff_default_parser(str(gff), fasta, {})
        assert raw["g1"]["name"] == "gene;1"
        assert raw["g1"]["product"][0] == "a;b=c,d"
        assert raw["g1"]["note"][0] == ["hello, world;test", "second"]

    def test_stringio_and_bytesio_streams_supported(self, tmp_path):
        fasta = _fasta_file(tmp_path, {"chr1": _make_seq(300)})
        gff_text = (
            "##gff-version 3\n"
            "chr1\tsrc\tgene\t10\t100\t.\t+\t.\tID=g1\n"
            "chr1\tsrc\tmRNA\t10\t100\t.\t+\t.\tID=m1;Parent=g1\n"
            "chr1\tsrc\texon\t10\t100\t.\t+\t.\tID=e1;Parent=m1\n"
        )
        mp_text = (
            "chr1\tminiprot\tmRNA\t10\t100\t100\t+\t.\tID=MP1;Identity=0.9;Rank=1;Positive=0.95\n"
            "chr1\tminiprot\tCDS\t10\t100\t100\t+\t0\tParent=MP1;Identity=0.9;Target=P1 1 30\n"
        )
        al_text = "chr1\test\tEST_match\t10\t100\t95.0\t+\t.\tID=A1;Target=T1 1 90\n"
        comb_text = gff_text + "##FASTA\n>chr1\n" + _make_seq(300) + "\n"

        for cls, enc in ((io.StringIO, lambda s: s), (io.BytesIO, lambda s: s.encode("utf-8"))):
            assert _detect_format(cls(enc("\n\n#!processor NCBI annotwriter\n")))[1] == "ncbi"
            assert "g1" in _gff_default_parser(cls(enc(gff_text)), fasta, {})[0]
            assert "MP1" in _gff_miniprot_parser(cls(enc(mp_text)), fasta, {})[0]
            assert "A1" in _gff_alignment_parser(cls(enc(al_text)), fasta, {})[0]
            assert "g1" in _gff_ncbi_parser(cls(enc(gff_text)), fasta, {})[0]
            assert is_combined_gff_fasta(cls(enc(comb_text))) is True
            g_part, f_part = split_combined_gff_fasta(cls(enc(comb_text)))
            assert "ID=g1" in g_part.getvalue()
            assert ">chr1" in f_part.getvalue()

    def test_ncbi_multiparent_idless_and_allowlists(self, tmp_path):
        fasta = _fasta_file(tmp_path, {"chr1": _make_seq(400)})
        gff = tmp_path / "ncbi.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "chr1\tRefSeq\tgene\t10\t100\t.\t+\t.\tID=gene-g1;gene=G1\n"
            "chr1\tRefSeq\tmRNA\t10\t100\t.\t+\t.\tID=rna-t1;Parent=gene-g1\n"
            "chr1\tRefSeq\tmRNA\t10\t100\t.\t+\t.\tID=rna-t2;Parent=gene-g1\n"
            "chr1\tRefSeq\texon\t10\t100\t.\t+\t.\tParent=rna-t1,rna-t2\n"
            "chr1\tRefSeq\tCDS\t10\t100\t.\t+\t0\tParent=rna-t1,rna-t2\n"
            "chr1\tRefSeq\tncRNA_gene\t120\t200\t.\t+\t.\tID=gene-nc1\n"
            "chr1\tRefSeq\tsnoRNA\t120\t200\t.\t+\t.\tID=rna-sn1;Parent=gene-nc1\n"
            "chr1\tRefSeq\trRNA_gene\t210\t300\t.\t+\t.\tID=gene-rr1\n"
            "chr1\tRefSeq\trRNA\t210\t300\t.\t+\t.\tID=rna-rr1;Parent=gene-rr1\n"
            "##FASTA\n>chr1\n" + _make_seq(400) + "\n"
        )
        raw, errs = _gff_ncbi_parser(str(gff), fasta, {})
        assert raw["g1"]["mRNA"] == [[(10, 100)], [(10, 100)]]
        assert raw["g1"]["CDS"] == [[(10, 100)], [(10, 100)]]
        assert "nc1" in raw and raw["nc1"]["type"] == ["snoRNA"]
        assert "rr1" in raw and raw["rr1"]["type"] == ["rRNA"]
        assert errs["columns"] == []

    def test_default_parser_fasta_stop_comments_and_allowlist(self, tmp_path):
        fasta = _fasta_file(tmp_path, {"chr1": _make_seq(400)})
        gff = tmp_path / "def.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "# some comment\n"
            "chr1\tsrc\tncRNA_gene\t10\t100\t.\t+\t.\tID=g1\n"
            "chr1\tsrc\ttelomerase_RNA\t10\t100\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\tsrc\texon\t10\t100\t.\t+\t.\tID=e1;Parent=t1\n"
            "##FASTA\n"
            ">chr1\n" + _make_seq(400) + "\n"
        )
        raw, errs = _gff_default_parser(str(gff), fasta, {})
        assert "g1" in raw
        assert errs["columns"] == []
        assert errs["comments"] == []

    def test_miniprot_duplicate_mrna_and_bad_identity_and_alignment_dot_score(self, tmp_path):
        fasta = _fasta_file(tmp_path, {"chr1": _make_seq(300)})
        mp = tmp_path / "mp.gff3"
        mp.write_text(
            "chr1\tminiprot\tmRNA\t10\t50\t100\t+\t.\tID=MP1;Identity=0.9;Rank=1;Positive=0.95\n"
            "chr1\tminiprot\tmRNA\t10\t100\t100\t+\t.\tID=MP1;Identity=0.8;Rank=2;Positive=0.85\n"
            "chr1\tminiprot\tCDS\t10\t50\t100\t+\t0\tParent=MP1;Identity=.;Target=P1 1 13\n"
            "chr1\tminiprot\tCDS\t60\t100\t100\t+\t0\tParent=MISSING;Identity=0.9;Target=P1 14 26\n"
        )
        raw_mp, _ = _gff_miniprot_parser(str(mp), fasta, {})
        assert len(raw_mp["MP1"]["note"]) == 2
        assert raw_mp["MP1"]["score"] == [0.0]

        al = tmp_path / "al.gff3"
        al.write_text(
            "chr1\test\tEST_match\t10\t50\t.\t+\t.\tID=A1;Target=T1 1 40\n"
            "chr1\test\tEST_match\t60\t100\t90.0\t+\t.\tTarget=T2 1 40\n"
        )
        raw_al, errs_al = _gff_alignment_parser(str(al), fasta, {})
        assert list(raw_al.keys()) == ["A1"]
        assert raw_al["A1"]["score"] == [0.0]
        assert len(errs_al["no_id"]) == 1


class TestBatch5HelpersDict2GFF3LongestORF:
    def test_helpers_mrna_without_exons_deferred_cds_and_introns(self):
        genes = {
            "g1": {
                "ids": ["m1"],
                "mRNA": [[]],
                "CDS": [[(10, 40), (80, 120)]],
                "phase": [[]],
                "location": (10, 120),
            }
        }
        _handle_mrna_without_exons(genes, {"m1": (10, 120)})
        assert genes["g1"]["mRNA"][0] == [(10, 40), (80, 120)]

        _process_deferred_cds(
            genes,
            [{"Parent": "m1", "start": 10, "end": 40, "phase": "."}],
            {"m1": "g1"},
        )
        assert genes["g1"]["phase"][0] == ["?"]

        # Overlapping introns should not backtrack
        parts = _subtract_introns_from_region((1, 100), [(20, 60), (30, 50)])
        assert parts == [(1, 19), (61, 100)]

        # Explicit multi-exon mRNA should not be overwritten by _process_introns_to_exons
        explicit = {
            "g2": {
                "ids": ["m2"],
                "mRNA": [[(1, 30), (50, 100)]],
                "location": (1, 100),
            }
        }
        _process_introns_to_exons(explicit, {"m2": [(31, 49)]}, {"m2": "g2"})
        assert explicit["g2"]["mRNA"][0] == [(1, 30), (50, 100)]

    def test_dict2gff3_types_url_encode_none_product_and_codon_start(self):
        annot = {
            "g_rrna": {
                "contig": "chr1",
                "source": "src",
                "location": (10, 100),
                "strand": "+",
                "name": None,
                "pseudo": False,
                "ids": ["r1"],
                "type": ["rRNA"],
                "mRNA": [[(10, 100)]],
                "CDS": [[]],
                "5UTR": [[]],
                "3UTR": [[]],
                "product": [None],
                "codon_start": [None],
                "go_terms": [["GO:0005524", "GO:0004672"]],
                "db_xref": [["PFAM:PF00069", "COG:1234"]],
                "note": [["hello world", "second note"]],
                "gene_synonym": ["syn1", "syn2"],
            },
            "g_mrna": {
                "contig": "chr1",
                "source": "src",
                "location": (200, 290),
                "strand": "+",
                "name": "mA",
                "pseudo": False,
                "ids": ["m1"],
                "type": ["mRNA"],
                "mRNA": [[(200, 290)]],
                "CDS": [[(200, 290)]],
                "5UTR": [[]],
                "3UTR": [[]],
                "product": ["protein;a=b"],
                "codon_start": [None],
                "go_terms": [[]],
                "db_xref": [[]],
                "note": [[]],
                "gene_synonym": [],
            },
        }
        buf = io.StringIO()
        dict2gff3(annot, output=buf, url_encode=True)
        out = buf.getvalue()
        assert "\texon\t10\t100\t" in out
        assert "product=None" not in out
        assert "Ontology_term=GO%3A0005524,GO%3A0004672" in out
        assert "Dbxref=PFAM%3APF00069,COG%3A1234" in out
        assert "product=protein%3Ba%3Db" in out
        assert "\tCDS\t200\t290\t.\t+\t0\t" in out

    def test_longest_orf_overlapping_table11_and_exact_phase(self, tmp_path):
        # Shorter earlier ORF in frame 0: ATG + 10*AAA + TAA = 36bp
        # Longer overlapping ORF starting at offset +1 (frame 1) using GTG (valid start in table=11):
        # GTG + 55*GCT + TAG = 171bp (57 aa > minlen=50)
        orf_long = "GTG" + "GCT" * 55 + "TAG"
        prefix = "ATG" + "AAA" * 10 + "TAA"  # 36 bp (frame 0)
        mrna_seq = prefix + "CCC" + orf_long  # non-start spacer before GTG
        # Place on minus strand too to test exact reverse coordinate mapping
        mrna_seq_minus_genomic = RevComp(mrna_seq)
        seq = "C" * 50 + mrna_seq + "C" * 50 + mrna_seq_minus_genomic + "C" * 50
        fasta = _fasta_file(tmp_path, {"chr1": seq})

        p_start = 51
        p_end = 50 + len(mrna_seq)
        m_start = p_end + 51
        m_end = m_start + len(mrna_seq_minus_genomic) - 1

        al = tmp_path / "al.gff3"
        al.write_text(
            f"chr1\test\tEST_match\t{p_start}\t{p_end}\t99\t+\t.\tID=A_plus;Target=T1 1 100\n"
            f"chr1\test\tEST_match\t{m_start}\t{m_end}\t99\t-\t.\tID=A_minus;Target=T2 1 100\n"
        )
        parsed = gff2dict(str(al), fasta, gff_format="alignment", table=11)
        assert parsed["A_plus"]["type"] == ["mRNA"]
        assert parsed["A_plus"]["phase"] == [[0]]
        assert parsed["A_plus"]["protein"][0] == translate(orf_long, "+", 0, table=11)

        assert parsed["A_minus"]["type"] == ["mRNA"]
        assert parsed["A_minus"]["phase"] == [[0]]
        assert parsed["A_minus"]["protein"][0] == translate(orf_long, "+", 0, table=11)

        # Also directly test overlapping ORF where longer ORF starts INSIDE the shorter ORF
        inner_short = "ATG" + "AAA" * 5 + "TAA"  # 21bp
        outer_long = "ATG" + "GCT" * 55 + "TGA"  # 171bp starting inside inner_short
        seq_ov = inner_short[:10] + outer_long  # overlaps at index 10
        fadict = {"chr1": seq_ov}
        annot = {
            "ov": {
                "contig": "chr1",
                "strand": "+",
                "mRNA": [[(1, len(seq_ov))]],
                "CDS": [[]],
                "type": ["ncRNA"],
                "ids": ["ov"],
            }
        }
        res = _longest_orf(annot, fadict, minlen=50, table=1)
        assert res["ov"]["type"] == ["mRNA"]
        assert res["ov"]["CDS"][0] == [(11, 10 + len(outer_long))]
        assert res["ov"]["phase"] == [[0]]
