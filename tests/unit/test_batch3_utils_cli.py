"""
Unit tests for Batch 3 fixes across utils, __main__, help_formatter, compare, stats, and sort.
"""

import argparse
import os
import subprocess
import sys

import pytest

from gfftk.compare import compareAnnotations, countFeatures, pairwiseAED
from gfftk.help_formatter import MyHelpFormatter
from gfftk.sort import sortGFF3
from gfftk.stats import annotation_stats
from gfftk.utils import (
    NORMAL,
    _parse_filter_pattern,
    filter_annotations,
    open_bz2,
    open_gz,
    open_xz,
    readBlocks,
    readBlocks2,
    which2,
    zopen,
)


class TestBatch3UtilsCli:
    """Tests for Batch 3 correctness, safety, and CLI fixes."""

    def test_zopen_safe_paths_compression_roundtrip_and_fallbacks(self, tmp_path, monkeypatch):
        payload = "##gff-version 3\ncontig1\ttest\tgene\t1\t100\t.\t+\t.\tID=g1\n"

        # 1. Special characters (spaces, parens, shell metacharacter) must not execute commands
        sentinel = tmp_path / "should_not_exist"
        for ext in (".gz", ".bz2", ".xz"):
            fname = tmp_path / f"my data (v1); touch {sentinel.name}{ext}"
            with zopen(str(fname), "w") as out_fh:
                out_fh.write(payload)
            with zopen(str(fname), "r") as in_fh:
                assert in_fh.read() == payload
        assert not (tmp_path / sentinel.name).exists()
        assert not os.path.exists(sentinel.name)

        # 2. NORMAL (stdlib) fallbacks must work in text mode without TypeError/ValueError
        for ext, opener in ((".gz", open_gz), (".bz2", open_bz2), (".xz", open_xz)):
            fpath = tmp_path / f"stdlib_test{ext}"
            with opener(str(fpath), "w", external=NORMAL) as out_fh:
                out_fh.write(payload)
            with opener(str(fpath), "r", external=NORMAL) as in_fh:
                content = in_fh.read()
                assert isinstance(content, str)
                assert content == payload

        # 3. Missing compressed file must raise FileNotFoundError
        with pytest.raises(FileNotFoundError):
            zopen(str(tmp_path / "missing_file.gff3.gz"), "r")

        # 4. which2 must not crash when PATH is unset
        monkeypatch.delenv("PATH", raising=False)
        assert which2("python3") is None

    def test_filter_pattern_preserves_colons_and_skips_none(self):
        assert _parse_filter_pattern("go_terms:GO:0005524") == ("go_terms", "GO:0005524", "")
        assert _parse_filter_pattern("go_terms:GO:0005524:i") == ("go_terms", "GO:0005524", "i")
        assert _parse_filter_pattern("db_xref:PFAM:PF00069") == ("db_xref", "PFAM:PF00069", "")
        assert _parse_filter_pattern("db_xref:InterPro:IPR000719") == (
            "db_xref",
            "InterPro:IPR000719",
            "",
        )
        assert _parse_filter_pattern("product:(?:kinase|protease)") == (
            "product",
            "(?:kinase|protease)",
            "",
        )

        ann = {
            "g1": {
                "name": None,
                "go_terms": [["GO:0005524"]],
                "partialStart": [False],
            },
            "g2": {
                "name": "abc",
                "go_terms": [["GO:0001234"]],
                "partialStart": [True],
            },
        }
        assert list(filter_annotations(ann, grep=["go_terms:GO:0005524"]).keys()) == ["g1"]
        assert list(filter_annotations(ann, grep=["name:None"]).keys()) == []
        assert list(filter_annotations(ann, grep=["partialStart:False"]).keys()) == ["g1"]

        assert list(readBlocks([], "[Term]")) == []
        assert list(readBlocks2([], ">Feature", "\tgene\n")) == []

    def test_cli_help_all_subcommands_no_crash_at_80_and_60_columns(self):
        subcommands = ["consensus", "convert", "sort", "sanitize", "rename", "stats", "compare"]
        for cols in ("80", "60"):
            env = dict(os.environ, COLUMNS=cols)
            for cmd in subcommands:
                proc = subprocess.run(
                    [sys.executable, "-m", "gfftk", cmd, "--help"],
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    universal_newlines=True,
                    env=env,
                    check=False,
                )
                assert (
                    proc.returncode == 0
                ), f"{cmd} --help failed at COLUMNS={cols}:\n{proc.stderr}"
                assert "AssertionError" not in proc.stderr

        formatter = MyHelpFormatter("gfftk")
        action = argparse.Action(option_strings=["--foo"], dest="foo", default=42, help=None)
        assert formatter._get_help_string(action) is None

    def test_compare_pairwiseAED_countFeatures_and_compareAnnotations(self, tmp_path):
        # pairwiseAED stride & bounds
        assert pairwiseAED([[(1, 100)]], [[(500, 600)], [(700, 800)], [(900, 1000)]]) == "1.000"
        assert pairwiseAED([[(1, 100)], [(200, 300)], [(400, 500)]], [[(900, 1000)]]) == "1.000"
        assert pairwiseAED([], [[(1, 100)]]) == "1.000"
        assert pairwiseAED([[(1, 100)]], []) == "1.000"

        # countFeatures checks list membership
        sample = {
            "g1": {"type": ["mRNA", "mRNA"], "ids": ["m1", "m2"]},
            "g2": {"type": ["mRNA"], "ids": ["m3"]},
            "g3": {"type": ["tRNA"], "ids": ["t1"]},
        }
        assert countFeatures(sample) == (3, 2, 3, 1, 1)

        # compareAnnotations with colliding IDs across non-overlapping loci
        fasta = tmp_path / "genome.fa"
        fasta.write_text(">contig1\n" + "A" * 1000 + "\n")
        ref_gff = tmp_path / "ref.gff3"
        ref_gff.write_text(
            "\n".join(
                [
                    "##gff-version 3",
                    "contig1\ttest\tgene\t10\t100\t.\t+\t.\tID=gene1",
                    "contig1\ttest\tmRNA\t10\t100\t.\t+\t.\tID=m1;Parent=gene1",
                    "contig1\ttest\texon\t10\t100\t.\t+\t.\tID=e1;Parent=m1",
                    "contig1\ttest\tCDS\t10\t100\t.\t+\t0\tID=c1;Parent=m1",
                ]
            )
            + "\n"
        )
        qry_gff = tmp_path / "qry.gff3"
        qry_gff.write_text(
            "\n".join(
                [
                    "##gff-version 3",
                    "contig1\ttest\tgene\t500\t600\t.\t+\t.\tID=gene1",
                    "contig1\ttest\tmRNA\t500\t600\t.\t+\t.\tID=m2;Parent=gene1",
                    "contig1\ttest\texon\t500\t600\t.\t+\t.\tID=e2;Parent=m2",
                    "contig1\ttest\tCDS\t500\t600\t.\t+\t0\tID=c2;Parent=m2",
                ]
            )
            + "\n"
        )
        out_tsv = tmp_path / "cmp.tsv"
        stats_res = compareAnnotations(str(ref_gff), str(qry_gff), str(fasta), output=str(out_tsv))
        lines = [line for line in out_tsv.read_text().splitlines() if line]
        assert len(lines) == 3  # header + 1 ref-unique + 1 query-unique
        assert any("None-None" in line and "500-600" in line for line in lines[1:])
        assert stats_res[5] == 1  # refUnique
        assert stats_res[16] == 1  # queryUnique

        # Empty vs empty must not raise ZeroDivisionError
        empty_gff = tmp_path / "empty.gff3"
        empty_gff.write_text("##gff-version 3\n")
        empty_tsv = tmp_path / "empty.tsv"
        empty_res = compareAnnotations(
            str(empty_gff), str(empty_gff), str(fasta), output=str(empty_tsv)
        )
        assert empty_res[0] == 0

    def test_annotation_stats_noncoding_utr_exons_and_misc_feature(self):
        noncoding = {
            "t1": {
                "location": (10, 80),
                "type": ["tRNA"],
                "name": None,
                "ids": ["t1-T1"],
            },
            "mf1": {
                "location": (100, 200),
                "type": ["misc_feature"],
                "name": None,
                "ids": ["mf1-T1"],
            },
        }
        st_nc = annotation_stats(noncoding)
        assert st_nc["genes"] == 2
        assert st_nc["tRNA"] == 1
        assert st_nc["misc_feature"] == 1
        assert st_nc["mRNA"] == 0

        coding_with_utrs = {
            "g1": {
                "location": (100, 400),
                "type": ["mRNA"],
                "name": None,
                "ids": ["m1"],
                "mRNA": [[(100, 400)]],
                "CDS": [[(150, 350)]],
                "5UTR": [[(100, 149)]],
                "3UTR": [[(351, 400)]],
                "protein": ["M" + "A" * 65 + "*"],
                "partialStart": [False],
                "partialStop": [False],
                "go_terms": [[]],
                "db_xref": [[]],
                "note": [[]],
            }
        }
        st_c = annotation_stats(coding_with_utrs)
        assert st_c["transcript-level"]["total_exons"] == 1
        assert st_c["transcript-level"]["CDS_five_three_utr"] == 1

    def test_sortGFF3_combined_fasta_crlf_and_overlapping_genes(self, tmp_path):
        in_gff = tmp_path / "in.gff3"
        in_gff.write_bytes(
            (
                "##gff-version 3\r\n"
                "\r\n"
                "contig1\ttest\texon\t200\t300\t.\t+\t.\tID=e2;Parent=m2\r\n"
                "contig1\ttest\tgene\t100\t1000\t.\t+\t.\tID=g1\r\n"
                "contig1\ttest\tCDS\t700\t1000\t.\t+\t0\tID=c1b;Parent=m1\r\n"
                "###\r\n"
                "contig1\ttest\tgene\t200\t300\t.\t+\t.\tID=g2\r\n"
                "contig1\ttest\tmRNA\t100\t1000\t.\t+\t.\tID=m1;Parent=g1\r\n"
                "contig1\ttest\tmRNA\t200\t300\t.\t+\t.\tID=m2;Parent=g2\r\n"
                "contig1\ttest\texon\t100\t300\t.\t+\t.\tID=e1a;Parent=m1\r\n"
                "contig1\ttest\texon\t700\t1000\t.\t+\t.\tID=e1b;Parent=m1\r\n"
                "##FASTA\r\n"
                ">contig1\r\n"
                "ATGCATGC\r\n"
            ).encode("utf-8")
        )
        out_gff = tmp_path / "sorted.gff3"
        sortGFF3(str(in_gff), output=str(out_gff))

        lines = out_gff.read_text().splitlines()
        fasta_idx = lines.index("##FASTA")
        assert lines[fasta_idx + 1] == ">contig1"
        assert lines[fasta_idx + 2] == "ATGCATGC"

        gff_rows = [line for line in lines[:fasta_idx] if line and not line.startswith("#")]
        assert len(gff_rows) == 8
        ids = [
            dict(p.split("=", 1) for p in r.split("\t")[8].strip(";").split(";") if "=" in p)["ID"]
            for r in gff_rows
        ]
        # All g1 features must appear grouped together before g2 features
        assert ids == ["g1", "m1", "e1a", "e1b", "c1b", "g2", "m2", "e2"]
