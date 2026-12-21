"""
Batch 7 unit tests for performance and polish:
- go_term_dict caching and alt_id resolution
- startLogging handler deduplication and propagate=False
- convert input_format="miniprot" and unsupported format pair error
- is_combined_gff_fasta (>10k lines), dict2combined_gff_fasta (.gz),
  dict2gtf / dict2gff3alignments StringIO output, simplifyGO regex extraction
- utils.is_text_file NUL byte detection
- rename check_inputs, missing gene_synonym guard, synonym dedup
- MyHelpFormatter no COLUMNS mutation and ZERO_OR_MORE 2-tuple metavar
"""

import argparse
import gzip
import io
import os
from types import SimpleNamespace

import pytest

from gfftk import convert as convert_mod
from gfftk import gff as gff_mod
from gfftk import go as go_mod
from gfftk import help_formatter as hf_mod
from gfftk import log as log_mod
from gfftk import rename as rename_mod
from gfftk import utils as utils_mod


def _write_fasta(tmp_path, seqs):
    fp = tmp_path / "genome.fa"
    fp.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    return str(fp)


class TestBatch7Polish:
    def test_go_term_dict_alt_id_and_caching(self):
        go1, ver1, date1 = go_mod.go_term_dict()
        go2, ver2, date2 = go_mod.go_term_dict()
        assert go1 is go2
        assert ver1 == ver2 and date1 == date2
        assert "GO:0019952" in go1  # alt_id present in gfftk/data/go.obo.gz
        assert go1["GO:0019952"]["name"]

    def test_startLogging_no_duplicate_handlers_and_no_propagate(self, tmp_path):
        logfile = tmp_path / "test.log"
        logger1 = log_mod.startLogging(logfile=False)
        assert logger1.propagate is False
        assert len(logger1.handlers) == 1
        logger2 = log_mod.startLogging(logfile=False)
        assert len(logger2.handlers) == 1
        logger3 = log_mod.startLogging(logfile=str(logfile))
        assert len(logger3.handlers) == 2
        logger4 = log_mod.startLogging(logfile=str(logfile))
        assert len(logger4.handlers) == 2
        # Clean up handlers after test
        for h in list(logger4.handlers):
            logger4.removeHandler(h)
            h.close()

    def test_convert_miniprot_and_unsupported_pair(self, tmp_path):
        cds = "ATG" + "GCT" * 10 + "TAA"  # 36 bp
        fasta = _write_fasta(tmp_path, {"chr1": "C" * 9 + cds + "C" * 50})
        mp = tmp_path / "mp.gff3"
        mp.write_text(
            "##gff-version 3\n"
            "chr1\tminiprot\tmRNA\t10\t45\t100\t+\t.\tID=MP1;Identity=0.95;Rank=1;Positive=0.98\n"
            "chr1\tminiprot\tCDS\t10\t45\t100\t+\t0\tParent=MP1;Identity=0.95;Target=P1 1 12\n"
        )
        out_gff = tmp_path / "out.gff3"
        args_gff = SimpleNamespace(
            input=str(mp),
            fasta=fasta,
            input_format="miniprot",
            output_format="gff3",
            out=str(out_gff),
            table=1,
            debug=False,
            strip_stop=False,
            organism=None,
            strain=None,
            grep=[],
            grepv=[],
            url_encode=False,
        )
        convert_mod.convert(args_gff)
        assert out_gff.exists() and "MP1" in out_gff.read_text()

        out_prot = tmp_path / "out.faa"
        args_prot = SimpleNamespace(**vars(args_gff))
        args_prot.output_format = "proteins"
        args_prot.out = str(out_prot)
        convert_mod.convert(args_prot)
        assert out_prot.exists() and "MAAAAAAAAAA*" in out_prot.read_text()

        args_bad = SimpleNamespace(**vars(args_gff))
        args_bad.output_format = "bogus_format"
        with pytest.raises(SystemExit):
            convert_mod.convert(args_bad)

    def test_gff_polish_combined_gtf_alignments_and_simplify_go(self, tmp_path):
        # >10,000 lines before ##FASTA
        big_comb = tmp_path / "big.gff3"
        lines = ["##gff-version 3\n"] + ["# pad\n"] * 10050 + ["##FASTA\n", ">chr1\n", "ATGC\n"]
        big_comb.write_text("".join(lines))
        assert gff_mod.is_combined_gff_fasta(str(big_comb)) is True

        # simplifyGO extracts GO IDs from descriptive strings
        assert gff_mod.simplifyGO(["GO_function: GO:0005524 - ATP binding", "GO:0004672"]) == [
            "GO:0005524",
            "GO:0004672",
        ]

        # dict2combined_gff_fasta supports .gz
        annot = {
            "g1": {
                "contig": "chr1",
                "source": "src",
                "location": (1, 12),
                "strand": "+",
                "name": None,
                "pseudo": False,
                "ids": ["g1-T1"],
                "type": ["mRNA"],
                "mRNA": [[(1, 12)]],
                "CDS": [[(1, 12)]],
                "5UTR": [[]],
                "3UTR": [[]],
                "product": ["test"],
                "codon_start": [1],
                "partialStart": [False],
                "partialStop": [False],
                "go_terms": [[]],
                "db_xref": [[]],
                "note": [[]],
                "gene_synonym": [],
                "score": [99.0],
                "target": ["P1 1 4"],
            }
        }
        gz_out = tmp_path / "comb.gff3.gz"
        gff_mod.dict2combined_gff_fasta(annot, {"chr1": "ATGGCTGCTTAA"}, output=str(gz_out))
        with gzip.open(gz_out, "rt") as fh:
            text = fh.read()
        assert "##FASTA" in text and ">chr1" in text and "ID=g1;" in text

        # dict2gtf and dict2gff3alignments accept StringIO
        gtf_buf = io.StringIO()
        gff_mod.dict2gtf(annot, output=gtf_buf)
        assert "\tCDS\t1\t9\t" in gtf_buf.getvalue()

        al_buf = io.StringIO()
        gff_mod.dict2gff3alignments(annot, output=al_buf, alignments="protein")
        assert "nucleotide_to_protein_match" in al_buf.getvalue()

    def test_is_text_file_rejects_nul_bytes(self, tmp_path):
        bin_fp = tmp_path / "bin.dat"
        bin_fp.write_bytes(b"hello\x00world")
        txt_fp = tmp_path / "txt.dat"
        txt_fp.write_text("hello world\n", encoding="utf-8")
        assert utils_mod.is_text_file(str(bin_fp)) is False
        assert utils_mod.is_text_file(str(txt_fp)) is True

    def test_rename_check_inputs_missing_synonym_and_dedup(self, tmp_path, monkeypatch):
        missing_args = SimpleNamespace(
            gff3=str(tmp_path / "missing.gff3"),
            fasta=str(tmp_path / "missing.fa"),
            out=str(tmp_path / "out.gff3"),
            locus_tag="LOC",
            numbering=1,
        )
        with pytest.raises(FileNotFoundError):
            rename_mod.rename(missing_args)

        fasta = _write_fasta(tmp_path, {"chr1": "ATGGCTGCTTAA" + "A" * 50})
        gff = tmp_path / "in.gff3"
        gff.write_text("##gff-version 3\n")
        fake_genes = {
            "OLD1": {
                "contig": "chr1",
                "source": "src",
                "location": (1, 12),
                "strand": "+",
                "name": None,
                "pseudo": False,
                "ids": ["OLD1-T1"],
                "type": ["mRNA"],
                "mRNA": [[(1, 12)]],
                "CDS": [[(1, 12)]],
                "5UTR": [[]],
                "3UTR": [[]],
                "product": ["p"],
                "codon_start": [1],
                "go_terms": [[]],
                "db_xref": [[]],
                "note": [[]],
            }
        }
        monkeypatch.setattr(rename_mod, "gff2dict", lambda *_a, **_kw: fake_genes)
        out = tmp_path / "renamed.gff3"
        rename_mod.rename(
            SimpleNamespace(gff3=str(gff), fasta=fasta, out=str(out), locus_tag="LOC", numbering=1)
        )
        assert "LOC_000001" in out.read_text()
        assert "Alias=OLD1;" in out.read_text()

    def test_help_formatter_no_environ_mutation_and_zero_or_more_tuple(self):
        before = os.environ.get("COLUMNS")
        fmt = hf_mod.MyHelpFormatter("prog")
        after = os.environ.get("COLUMNS")
        assert before == after

        action = argparse.Action(
            option_strings=["--pair"],
            dest="pair",
            nargs=argparse.ZERO_OR_MORE,
            metavar=("A", "B"),
        )
        assert fmt._format_args(action, "X") == "[A [B ...]]"
