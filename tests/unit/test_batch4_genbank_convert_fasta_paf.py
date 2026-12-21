"""
Unit tests for Batch 4 fixes across genbank, convert, fasta, and paf modules.
"""

import argparse
import io
from unittest.mock import patch

import gb_io

from gfftk.convert import _dict2cdstranscripts, convert, gff2proteins, gff2tbl
from gfftk.fasta import RevComp, fasta2headers, fasta2lengths, translate
from gfftk.genbank import (
    dict2gbff,
    dict2tbl,
    drop_alt_coords,
    duplicate_coords,
    fetch_coords,
    findUTRs,
    reformatGO,
    sbt_writer,
    tbl2dict,
)
from gfftk.paf import cs2coords, paf2dict


class TestBatch4GenBankConvertFastaPaf:
    """Tests for Batch 4 correctness fixes."""

    def test_genbank_fetch_coords_partiality_and_dict2gbff_qualifiers(self, tmp_path):
        # 1. Minus-strand 2-exon CDS with partialStart=True, partialStop=False
        #    On '-' strand, 5' start is at the HIGH coordinate (400), so after=True
        #    must be set ONLY on the high-coordinate exon (300..400).
        minus_gene = {
            "contig": "c1",
            "strand": "-",
            "location": (100, 400),
            "partialStart": [True],
            "partialStop": [False],
            "CDS": [[(300, 400), (100, 200)]],
            "mRNA": [[(300, 400), (100, 200)]],
        }
        mc = fetch_coords(minus_gene, i=0, feature="CDS")
        assert isinstance(mc, gb_io.Complement)
        assert isinstance(mc.location, gb_io.Join)
        lo_r, hi_r = mc.location.locations
        assert (lo_r.before, lo_r.after) == (False, False)
        assert (hi_r.before, hi_r.after) == (False, True)

        # 2. Plus-strand 2-exon CDS with partialStart=True, partialStop=False
        plus_gene = {
            "contig": "c1",
            "strand": "+",
            "location": (100, 400),
            "partialStart": [True],
            "partialStop": [False],
            "CDS": [[(100, 200), (300, 400)]],
            "mRNA": [[(100, 200), (300, 400)]],
        }
        pc = fetch_coords(plus_gene, i=0, feature="CDS")
        assert isinstance(pc, gb_io.Join)
        p_lo, p_hi = pc.locations
        assert (p_lo.before, p_lo.after) == (True, False)
        assert (p_hi.before, p_hi.after) == (False, False)

        # 3. dict2gbff qualifier spelling ("transcript_id", not "transcipt_id")
        ann = {
            "g1": {
                "contig": "c1",
                "name": "geneA",
                "strand": "+",
                "location": (10, 39),
                "type": ["mRNA"],
                "ids": ["m1"],
                "CDS": [[(10, 39)]],
                "mRNA": [[(10, 39)]],
                "product": ["hypothetical protein"],
                "protein": ["MAAAAAAAA*"],
                "codon_start": [1],
                "partialStart": [False],
                "partialStop": [False],
                "db_xref": [[]],
                "go_terms": [[]],
                "note": [[]],
                "EC_number": [[]],
                "5UTR": [[]],
                "3UTR": [[]],
                "gene_synonym": [],
                "pseudo": False,
            }
        }
        gb_out = tmp_path / "out.gbff"
        dict2gbff(ann, {"c1": "C" * 100}, str(gb_out), organism="Test sp.")
        gb_text = gb_out.read_text()
        assert "/transcript_id=" in gb_text
        assert "/transcipt_id=" not in gb_text

        # 4. reformatGO single underscore and unknown namespace safety
        go_dict = {
            "GO:0000001": {"namespace": "biological_process", "name": "test proc"},
            "GO:0000002": {"namespace": "external", "name": "unknown ns"},
        }
        assert reformatGO("GO:0000001", go_dict) == (
            "GO_process: GO:0000001 - test proc [Evidence IEA]"
        )
        assert reformatGO("GO:0000002", go_dict) is None

        # 5. sbt_writer pure ASCII quotes
        sbt_path = tmp_path / "template.sbt"
        sbt_writer(str(sbt_path))
        sbt_text = sbt_path.read_text(encoding="utf-8")
        assert '"Genbank file created with GFFtk"' in sbt_text
        assert "\u201c" not in sbt_text and "\u201d" not in sbt_text

    def test_genbank_tbl2dict_findUTRs_and_dict2tbl_fixes(self, tmp_path):
        # 1. findUTRs off-by-one: 1-bp 3' UTR + 10-bp 5' UTR on '+' strand
        five_utr, three_utr = findUTRs([(110, 199)], [(100, 200)], "+")
        assert five_utr == [(100, 109)]
        assert three_utr == [(200, 200)]

        # 2. tbl2dict prokaryotic CDS-only .tbl (tab header, no mRNA, no codon_start, no protein_id)
        coding = "ATG" + "GCT" * 5 + "TAA"  # 21 bp
        seq = ["C"] * 100
        seq[9:30] = list(coding)
        fasta = tmp_path / "prok.fa"
        fasta.write_text(f">contig1\n{''.join(seq)}\n")
        tbl = tmp_path / "prok.tbl"
        tbl.write_text(
            ">Feature\tcontig1\n"
            "10\t30\tgene\n"
            "\t\t\tlocus_tag\tPROK_0001\n"
            "10\t30\tCDS\n"
            "\t\t\tproduct\thypothetical protein\n"
        )
        parsed, _ = tbl2dict(str(tbl), str(fasta))
        assert "PROK_0001" in parsed
        g = parsed["PROK_0001"]
        assert g["contig"] == "contig1"
        assert g["type"] == ["mRNA"]
        assert len(g["ids"]) == 1
        assert g["codon_start"] == [1]
        assert g["protein"] == ["MAAAAA*"]

        # 3. duplicate_coords ignores empty CDS lists; drop_alt_coords preserves gene_synonym
        assert duplicate_coords([[], []]) == []
        dropped = drop_alt_coords(
            {
                "ids": ["m1", "m2"],
                "CDS": [[(1, 10)], [(1, 10)]],
                "gene_synonym": ["SYN_A", "SYN_B"],
            },
            [1],
        )
        assert dropped["ids"] == ["m1"]
        assert dropped["gene_synonym"] == ["SYN_A", "SYN_B"]

        # 4. dict2tbl: tRNA-Xxx pseudo, ncRNA no partial markers, multi-isoform partial TPM retention
        genes_dict = {
            "g_trna": {
                "contig": "contig1",
                "strand": "+",
                "location": (10, 80),
                "type": ["tRNA"],
                "ids": ["t1"],
                "mRNA": [[(10, 80)]],
                "CDS": [[]],
                "product": ["tRNA-Xxx"],
                "partialStart": [None],
                "partialStop": [None],
                "name": None,
                "gene_synonym": [],
                "codon_start": [None],
                "EC_number": [[]],
                "db_xref": [[]],
                "go_terms": [[]],
                "note": [[]],
            },
            "g_nc": {
                "contig": "contig1",
                "strand": "+",
                "location": (100, 200),
                "type": ["ncRNA"],
                "ids": ["nc1"],
                "mRNA": [[(100, 200)]],
                "CDS": [[]],
                "product": ["misc ncRNA"],
                "partialStart": [None],
                "partialStop": [None],
                "name": None,
                "gene_synonym": [],
                "codon_start": [None],
                "EC_number": [[]],
                "db_xref": [[]],
                "go_terms": [[]],
                "note": [[]],
            },
            "g_tpm": {
                "contig": "contig1",
                "strand": "+",
                "location": (300, 500),
                "type": ["mRNA", "mRNA"],
                "ids": ["m1", "m2"],
                "mRNA": [[(300, 450)], [(300, 500)]],
                "CDS": [[(300, 450)], [(300, 500)]],
                "product": ["prot1", "prot2"],
                "partialStart": [False, False],
                "partialStop": [False, False],
                "name": None,
                "gene_synonym": [],
                "codon_start": [1, 1],
                "EC_number": [[], []],
                "db_xref": [[], []],
                "go_terms": [[], []],
                "note": [["TPM:10.0"], []],
            },
        }
        out_tbl = tmp_path / "out.tbl"
        dict2tbl(
            genes_dict,
            {"contig1": ["g_trna", "g_nc", "g_tpm"]},
            {"contig1": 1000},
            "CENTER",
            "1",
            [],
            output=str(out_tbl),
            annotations=False,
            external=True,
        )
        tbl_text = out_tbl.read_text()
        assert "\t\t\tpseudo\n" in tbl_text
        assert "100\t200\tncRNA\n" in tbl_text
        assert "<100\t>200\tncRNA\n" not in tbl_text
        assert "protein_id\tgnl|ncbi|m1\n" in tbl_text
        assert "protein_id\tgnl|ncbi|m2\n" in tbl_text

    def test_convert_cdstranscripts_none_filters_table_and_combined_autodetect(self, tmp_path):
        # 1. _dict2cdstranscripts must skip None cds_transcript (no literal "None"/"NNNN")
        cds_out = tmp_path / "cds.fa"
        _dict2cdstranscripts(
            {
                "t_plus": {"ids": ["tp1"], "strand": "+", "cds_transcript": [None]},
                "t_minus": {"ids": ["tm1"], "strand": "-", "cds_transcript": [None]},
                "g_ok": {"ids": ["m1"], "strand": "+", "cds_transcript": ["ATGGCTTAA"]},
            },
            output=str(cds_out),
        )
        cds_text = cds_out.read_text()
        assert "None" not in cds_text
        assert "NNNN" not in cds_text
        assert ">m1 g_ok\nATGGCTTAA\n" in cds_text

        # 2. gff2proteins and gff2tbl must apply grep/grepv filters
        coding = "ATG" + "GCT" * 5 + "TAA"
        seq = ["C"] * 200
        seq[9:30] = list(coding)
        seq[49:70] = list(coding)
        fasta = tmp_path / "conv.fa"
        fasta.write_text(f">contig1\n{''.join(seq)}\n")
        gff = tmp_path / "conv.gff3"
        gff.write_text(
            "\n".join(
                [
                    "##gff-version 3",
                    "contig1\ttest\tgene\t10\t30\t.\t+\t.\tID=g1",
                    "contig1\ttest\tmRNA\t10\t30\t.\t+\t.\tID=m1;Parent=g1;product=kinase",
                    "contig1\ttest\texon\t10\t30\t.\t+\t.\tID=e1;Parent=m1",
                    "contig1\ttest\tCDS\t10\t30\t.\t+\t0\tID=c1;Parent=m1",
                    "contig1\ttest\tgene\t50\t70\t.\t+\t.\tID=g2",
                    "contig1\ttest\tmRNA\t50\t70\t.\t+\t.\tID=m2;Parent=g2;product=protease",
                    "contig1\ttest\texon\t50\t70\t.\t+\t.\tID=e2;Parent=m2",
                    "contig1\ttest\tCDS\t50\t70\t.\t+\t0\tID=c2;Parent=m2",
                ]
            )
            + "\n"
        )
        prot_out = tmp_path / "prot.fa"
        gff2proteins(str(gff), str(fasta), output=str(prot_out), grep=["product:kinase"])
        prot_text = prot_out.read_text()
        assert "m1" in prot_text
        assert "m2" not in prot_text

        tbl_out = tmp_path / "tbl.tbl"
        gff2tbl(str(gff), str(fasta), output=str(tbl_out), grep=["product:kinase"])
        tbl_text = tbl_out.read_text()
        assert "g1" in tbl_text
        assert "g2" not in tbl_text

        # 3. convert() auto-detects .combined.gff3 before .gff3
        args_comb = argparse.Namespace(
            input=str(gff),
            fasta=str(fasta),
            out=str(tmp_path / "out.combined.gff3"),
            input_format=None,
            output_format=None,
            table=1,
            strip_stop=False,
            organism=None,
            strain=None,
            grep=[],
            grepv=[],
            debug=False,
            url_encode=False,
        )
        with patch("gfftk.convert.gff2combined") as mock_comb:
            convert(args_comb)
            mock_comb.assert_called_once()

        # 4. convert() forwards table=11 to tbl2gff3 instead of hardcoding 1
        fake_tbl = tmp_path / "in.tbl"
        fake_tbl.write_text(">Feature contig1\n")
        args_tbl = argparse.Namespace(
            input=str(fake_tbl),
            fasta=str(fasta),
            out=str(tmp_path / "out.gff3"),
            input_format="tbl",
            output_format="gff3",
            table=11,
            strip_stop=False,
            organism=None,
            strain=None,
            grep=[],
            grepv=[],
            debug=False,
            url_encode=False,
        )
        with patch("gfftk.convert.tbl2gff3") as mock_t2g:
            convert(args_tbl)
            assert mock_t2g.call_args.kwargs.get("table") == 11

    def test_fasta_revcomp_translate_phase_and_streaming_helpers(self):
        assert RevComp("ATGCNu-x") == "XNANGCAT"
        # phase=1 starts on internal GTG codon: must translate as V, NOT M in table 11
        assert translate("AGTGCTGCT", "+", phase=1, table=11) == "VL"
        # '+' strand RNA U must translate properly
        assert translate("AUGGCUUAA", "+", phase=0, table=1) == "MA*"

        # fasta2lengths must accept io.StringIO
        lengths = fasta2lengths(io.StringIO(">c1\nATGC\n>c2\nGGG\n"))
        assert lengths == {"c1": 4, "c2": 3}

        # fasta2headers must not crash on empty '>' header
        headers = fasta2headers(io.StringIO(">\nATGC\n>seq1 desc\nGGG\n"))
        assert headers == {"seq1"}

    def test_paf_cs2coords_snps_indels_long_matches_and_paf2dict_no_shared_state(self, tmp_path):
        # Substitution '*' advances both ref and query by 1
        exons, query, ok = cs2coords(100, 0, 21, "+", "cs:Z::10*ag:10")
        assert exons == [(101, 121)]
        assert query == [(0, 21)]
        assert ok is True

        # Long-form match '='
        exons, query, ok = cs2coords(100, 0, 10, "+", "cs:Z:=ACGTACGTAC")
        assert exons == [(101, 110)]
        assert query == [(0, 10)]
        assert ok is True

        # Insertion '+' before intron does NOT advance ref, advances query
        exons, query, ok = cs2coords(100, 0, 22, "+", "cs:Z::10+tt~gt50ag:10")
        assert exons == [(101, 110), (161, 170)]
        assert query == [(0, 12), (13, 22)]
        assert ok is True

        # Deletion '-' advances ref, does NOT advance query
        exons, query, ok = cs2coords(100, 0, 20, "+", "cs:Z::10-gg~gt50ag:10")
        assert exons == [(101, 112), (163, 172)]
        assert query == [(0, 10), (11, 20)]
        assert ok is True

        # Partial alignment with qstart=50
        exons, query, ok = cs2coords(100, 50, 200, "+", "cs:Z::10~gt50ag:10")
        assert exons == [(101, 110), (161, 170)]
        assert query == [(50, 60), (61, 70)]
        assert ok is True

        # Non-canonical splice must not be overwritten by a later canonical intron
        _, _, ok_noncan = cs2coords(100, 0, 30, "+", "cs:Z::10~xx50yy:10~gt50ag:10")
        assert ok_noncan is False

        # Chimeric gt..ac splice pair must be rejected
        _, _, ok_chimeric = cs2coords(100, 0, 20, "+", "cs:Z::10~gt50ac:10")
        assert ok_chimeric is False

        # paf2dict must not leak mutable default dict across calls and must skip blank lines
        p1 = tmp_path / "p1.paf"
        p1.write_text("\nq1\t10\t0\t10\t+\tc1\t100\t0\t10\t10\t10\t60\tcs:Z::10\n")
        p2 = tmp_path / "p2.paf"
        p2.write_text("q2\t10\t0\t10\t+\tc1\t100\t20\t30\t10\t10\t60\tcs:Z::10\n")
        r1 = paf2dict(str(p1), "")
        r2 = paf2dict(str(p2), "")
        assert list(r1.keys()) == ["q1"]
        assert list(r2.keys()) == ["q2"]
