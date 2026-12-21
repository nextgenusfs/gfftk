"""
Unit tests validating miniprot stop_codon reconciliation and Target/score sorting.

Verifies that ``_gff_miniprot_parser``, ``validate_and_translate_models``, and
``dict2gff3alignments`` produce identical normalized output for both pre-v0.13
(adjacent ``stop_codon``) and v0.13+ (included ``stop_codon``) miniprot GFF3
inputs regardless of strand or input row order.
"""

from gfftk.fasta import RevComp
from gfftk.gff import _gff_miniprot_parser, dict2gff3alignments, gff2dict

CONTIG = "contig1"
CONTIG_LEN = 800

EXON_A = "ATG" + "GCT" * 29  # 90 bp: M + 29 A
EXON_B = "GAA" * 30  # 90 bp: 30 E
EXON_C = "AAA" * 29 + "TAA"  # 90 bp: 29 K + *
EXPECTED_PROTEIN = "M" + "A" * 29 + "E" * 30 + "K" * 29 + "*"

SINGLE_EXON_CDS = "ATG" + "GCT" * 28 + "TAA"  # 90 bp: M + 28 A + *
EXPECTED_SINGLE_PROTEIN = "M" + "A" * 28 + "*"


def _write_fasta(path, seq_regions):
    """Write a synthetic contig1 FASTA with 1-based inclusive seq_regions."""
    seq = ["C"] * CONTIG_LEN
    for start, end, subseq in seq_regions:
        assert end - start + 1 == len(subseq)
        seq[start - 1 : end] = list(subseq)
    path.write_text(f">{CONTIG}\n{''.join(seq)}\n")
    return str(path)


def _write_miniprot_gff(
    path,
    strand,
    cds_rows,
    stop_codon=None,
    mrna_id="MP000001",
    include_stop_in_mrna=True,
    stop_contig=None,
    stop_strand=None,
):
    """Write a minimal miniprot GFF3 file.

    Parameters
    ----------
    cds_rows : list of tuple
        Each entry is ``(start, end, phase, identity, target)``.
    stop_codon : tuple or None
        Optional ``(start, end)`` stop_codon feature coordinates.
    """
    all_starts = [r[0] for r in cds_rows]
    all_ends = [r[1] for r in cds_rows]
    if stop_codon is not None and include_stop_in_mrna:
        all_starts.append(stop_codon[0])
        all_ends.append(stop_codon[1])
    mrna_start = min(all_starts)
    mrna_end = max(all_ends)
    target_name = cds_rows[0][4].split()[0]

    lines = [
        "##gff-version 3",
        (
            f"{CONTIG}\tminiprot\tmRNA\t{mrna_start}\t{mrna_end}\t300\t{strand}\t.\t"
            f"ID={mrna_id};Rank=1;Identity=0.85;Positive=0.92;Target={target_name} 1 90"
        ),
    ]
    for start, end, phase, identity, target in cds_rows:
        lines.append(
            f"{CONTIG}\tminiprot\tCDS\t{start}\t{end}\t300\t{strand}\t{phase}\t"
            f"Parent={mrna_id};Rank=1;Identity={identity};Positive=0.92;Target={target}"
        )
    if stop_codon is not None:
        s_start, s_end = stop_codon
        lines.append(
            f"{stop_contig or CONTIG}\tminiprot\tstop_codon\t{s_start}\t{s_end}\t.\t"
            f"{stop_strand or strand}\t0\tParent={mrna_id};Rank=1"
        )
    path.write_text("\n".join(lines) + "\n")
    return str(path)


def _export_alignment_rows(annotation, out_path):
    """Export annotations with dict2gff3alignments and parse back row tuples."""
    dict2gff3alignments(annotation, output=str(out_path), alignments="protein")
    rows = []
    for line in out_path.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        cols = line.split("\t")
        attrs = dict(field.split("=", 1) for field in cols[8].strip(";").split(";") if "=" in field)
        rows.append((int(cols[3]), int(cols[4]), cols[5], attrs["Target"]))
    return rows


def _count_overlapping_pairs(coords):
    """Count pairs of intervals that overlap (including containment)."""
    count = 0
    for i in range(len(coords)):
        for j in range(i + 1, len(coords)):
            if coords[i][0] <= coords[j][1] and coords[j][0] <= coords[i][1]:
                count += 1
    return count


def _count_reversed_introns(coords, strand):
    """Count consecutive introns where start > end in transcript order."""
    reversed_count = 0
    for a, b in zip(coords, coords[1:]):
        if strand == "+":
            intron_start = a[1] + 1
            intron_end = b[0] - 1
        else:
            intron_start = b[1] + 1
            intron_end = a[0] - 1
        if intron_start > intron_end:
            reversed_count += 1
    return reversed_count


def _plus_strand_regions():
    return [
        (100, 189, EXON_A),
        (301, 390, EXON_B),
        (500, 589, EXON_C),
    ]


def _minus_strand_regions():
    return [
        (500, 589, RevComp(EXON_A)),
        (301, 390, RevComp(EXON_B)),
        (100, 189, RevComp(EXON_C)),
    ]


def _minus_strand_single_exon_regions():
    return [
        (100, 189, RevComp(SINGLE_EXON_CDS)),
    ]


class TestMiniprotBaseline:
    """Baseline behaviors on plus strand, no-stop minus strand, and single-exon."""

    def test_plus_strand_multi_exon_stop_included_miniprot_v013_plus(self, tmp_path):
        fasta = _write_fasta(tmp_path / "genome.fa", _plus_strand_regions())
        cds_rows = [
            (100, 189, 0, "0.95", "prot1 1 30"),
            (301, 390, 0, "0.85", "prot1 31 60"),
            (500, 589, 0, "0.75", "prot1 61 90"),
        ]
        gff = _write_miniprot_gff(tmp_path / "mp.gff3", "+", cds_rows, stop_codon=(587, 589))

        raw, _ = _gff_miniprot_parser(gff, fasta, {})
        expected_coords = [(100, 189), (301, 390), (500, 589)]
        assert raw["MP000001"]["CDS"][0] == expected_coords
        assert raw["MP000001"]["mRNA"][0] == expected_coords

        parsed = gff2dict(gff, fasta, gff_format="miniprot", debug=False)
        gene = parsed["MP000001"]
        assert gene["CDS"][0] == expected_coords
        assert gene["mRNA"][0] == expected_coords
        assert gene["protein"][0] == EXPECTED_PROTEIN
        assert gene["protein"][0].endswith("*")

        rows = _export_alignment_rows(parsed, tmp_path / "align.gff3")
        assert rows == [
            (100, 189, "95.0", "prot1 1 30"),
            (301, 390, "85.0", "prot1 31 60"),
            (500, 589, "75.0", "prot1 61 90"),
        ]
        assert _count_overlapping_pairs([(r[0], r[1]) for r in rows]) == 0
        assert _count_reversed_introns([(r[0], r[1]) for r in rows], "+") == 0

    def test_plus_strand_multi_exon_stop_adjacent_miniprot_pre_v013(self, tmp_path):
        fasta = _write_fasta(tmp_path / "genome.fa", _plus_strand_regions())
        cds_rows = [
            (100, 189, 0, "0.95", "prot1 1 30"),
            (301, 390, 0, "0.85", "prot1 31 60"),
            (500, 586, 0, "0.75", "prot1 61 90"),
        ]
        gff = _write_miniprot_gff(tmp_path / "mp.gff3", "+", cds_rows, stop_codon=(587, 589))

        parsed = gff2dict(gff, fasta, gff_format="miniprot", debug=False)
        gene = parsed["MP000001"]
        expected_coords = [(100, 189), (301, 390), (500, 589)]
        assert gene["CDS"][0] == expected_coords
        assert gene["mRNA"][0] == expected_coords
        assert gene["protein"][0] == EXPECTED_PROTEIN
        assert gene["protein"][0].endswith("*")

    def test_minus_strand_multi_exon_without_stop_codon(self, tmp_path):
        fasta = _write_fasta(tmp_path / "genome.fa", _minus_strand_regions())
        cds_rows = [
            (500, 589, 0, "0.95", "prot1 1 30"),
            (301, 390, 0, "0.85", "prot1 31 60"),
            (100, 189, 0, "0.75", "prot1 61 90"),
        ]
        gff = _write_miniprot_gff(tmp_path / "mp.gff3", "-", cds_rows, stop_codon=None)

        parsed = gff2dict(gff, fasta, gff_format="miniprot", debug=False)
        gene = parsed["MP000001"]
        expected_coords = [(500, 589), (301, 390), (100, 189)]
        assert gene["CDS"][0] == expected_coords
        assert gene["mRNA"][0] == expected_coords
        assert gene["protein"][0] == EXPECTED_PROTEIN

        rows = _export_alignment_rows(parsed, tmp_path / "align.gff3")
        assert rows == [
            (500, 589, "95.0", "prot1 1 30"),
            (301, 390, "85.0", "prot1 31 60"),
            (100, 189, "75.0", "prot1 61 90"),
        ]
        assert _count_overlapping_pairs([(r[0], r[1]) for r in rows]) == 0
        assert _count_reversed_introns([(r[0], r[1]) for r in rows], "-") == 0

    def test_minus_strand_single_exon_with_stop_codon(self, tmp_path):
        fasta = _write_fasta(tmp_path / "genome.fa", _minus_strand_single_exon_regions())

        # miniprot >= 0.13: stop codon already included in CDS
        gff_included = _write_miniprot_gff(
            tmp_path / "mp_included.gff3",
            "-",
            [(100, 189, 0, "0.92", "prot1 1 30")],
            stop_codon=(100, 102),
        )
        # miniprot < 0.13: stop codon immediately adjacent outside CDS
        gff_adjacent = _write_miniprot_gff(
            tmp_path / "mp_adjacent.gff3",
            "-",
            [(103, 189, 0, "0.92", "prot1 1 30")],
            stop_codon=(100, 102),
        )

        for gff in (gff_included, gff_adjacent):
            parsed = gff2dict(gff, fasta, gff_format="miniprot", debug=False)
            gene = parsed["MP000001"]
            assert gene["CDS"][0] == [(100, 189)]
            assert gene["mRNA"][0] == [(100, 189)]
            assert gene["protein"][0] == EXPECTED_SINGLE_PROTEIN
            assert gene["protein"][0].endswith("*")


class TestMiniprotStopCodonAndSortingFixes:
    """Regression tests for minus-strand stop_codon reconciliation and sorting."""

    def test_minus_strand_multi_exon_stop_included_miniprot_v013_plus(self, tmp_path):
        fasta = _write_fasta(tmp_path / "genome.fa", _minus_strand_regions())
        cds_rows = [
            (500, 589, 0, "0.95", "prot1 1 30"),
            (301, 390, 0, "0.85", "prot1 31 60"),
            (100, 189, 0, "0.75", "prot1 61 90"),
        ]
        gff = _write_miniprot_gff(tmp_path / "mp.gff3", "-", cds_rows, stop_codon=(100, 102))

        expected_coords = [(500, 589), (301, 390), (100, 189)]

        raw, _ = _gff_miniprot_parser(gff, fasta, {})
        assert raw["MP000001"]["CDS"][0] == expected_coords
        assert raw["MP000001"]["mRNA"][0] == expected_coords

        parsed = gff2dict(gff, fasta, gff_format="miniprot", debug=False)
        gene = parsed["MP000001"]
        assert _count_overlapping_pairs(gene["CDS"][0]) == 0
        assert gene["CDS"][0] == expected_coords
        assert gene["protein"][0] == EXPECTED_PROTEIN
        assert gene["protein"][0].endswith("*")

        rows = _export_alignment_rows(parsed, tmp_path / "align.gff3")
        assert rows == [
            (500, 589, "95.0", "prot1 1 30"),
            (301, 390, "85.0", "prot1 31 60"),
            (100, 189, "75.0", "prot1 61 90"),
        ]
        assert _count_reversed_introns([(r[0], r[1]) for r in rows], "-") == 0

    def test_minus_strand_multi_exon_stop_adjacent_miniprot_pre_v013(self, tmp_path):
        fasta = _write_fasta(tmp_path / "genome.fa", _minus_strand_regions())
        cds_rows = [
            (500, 589, 0, "0.95", "prot1 1 30"),
            (301, 390, 0, "0.85", "prot1 31 60"),
            (103, 189, 0, "0.75", "prot1 61 90"),
        ]
        gff = _write_miniprot_gff(tmp_path / "mp.gff3", "-", cds_rows, stop_codon=(100, 102))

        expected_coords = [(500, 589), (301, 390), (100, 189)]

        raw, _ = _gff_miniprot_parser(gff, fasta, {})
        assert raw["MP000001"]["CDS"][0] == expected_coords
        assert raw["MP000001"]["mRNA"][0] == expected_coords

        parsed = gff2dict(gff, fasta, gff_format="miniprot", debug=False)
        gene = parsed["MP000001"]
        assert _count_overlapping_pairs(gene["CDS"][0]) == 0
        assert gene["CDS"][0] == expected_coords
        assert gene["protein"][0] == EXPECTED_PROTEIN
        assert gene["protein"][0].endswith("*")

        rows = _export_alignment_rows(parsed, tmp_path / "align.gff3")
        assert rows == [
            (500, 589, "95.0", "prot1 1 30"),
            (301, 390, "85.0", "prot1 31 60"),
            (100, 189, "75.0", "prot1 61 90"),
        ]
        assert _count_reversed_introns([(r[0], r[1]) for r in rows], "-") == 0

    def test_minus_strand_ascending_order_preserves_target_and_score_pairing(self, tmp_path):
        fasta = _write_fasta(tmp_path / "genome.fa", _minus_strand_regions())
        cds_rows = [
            (100, 189, 0, "0.75", "prot1 61 90"),
            (301, 390, 0, "0.85", "prot1 31 60"),
            (500, 589, 0, "0.95", "prot1 1 30"),
        ]
        gff = _write_miniprot_gff(tmp_path / "mp.gff3", "-", cds_rows, stop_codon=None)

        parsed = gff2dict(gff, fasta, gff_format="miniprot", debug=False)
        rows = _export_alignment_rows(parsed, tmp_path / "align.gff3")
        assert rows == [
            (500, 589, "95.0", "prot1 1 30"),
            (301, 390, "85.0", "prot1 31 60"),
            (100, 189, "75.0", "prot1 61 90"),
        ]

    def test_miniprot_version_parity_plus_and_minus_strand(self, tmp_path):
        parity_keys = (
            "CDS",
            "mRNA",
            "location",
            "phase",
            "score",
            "target",
            "protein",
            "cds_transcript",
            "transcript",
            "partialStart",
            "partialStop",
        )

        cases = [
            (
                "+",
                _plus_strand_regions(),
                [
                    (100, 189, 0, "0.95", "prot1 1 30"),
                    (301, 390, 0, "0.85", "prot1 31 60"),
                    (500, 589, 0, "0.75", "prot1 61 90"),
                ],
                [
                    (100, 189, 0, "0.95", "prot1 1 30"),
                    (301, 390, 0, "0.85", "prot1 31 60"),
                    (500, 586, 0, "0.75", "prot1 61 90"),
                ],
                (587, 589),
            ),
            (
                "-",
                _minus_strand_regions(),
                [
                    (500, 589, 0, "0.95", "prot1 1 30"),
                    (301, 390, 0, "0.85", "prot1 31 60"),
                    (100, 189, 0, "0.75", "prot1 61 90"),
                ],
                [
                    (500, 589, 0, "0.95", "prot1 1 30"),
                    (301, 390, 0, "0.85", "prot1 31 60"),
                    (103, 189, 0, "0.75", "prot1 61 90"),
                ],
                (100, 102),
            ),
        ]

        for label, (strand, regions, v013_rows, prev013_rows, stop) in enumerate(cases):
            fasta = _write_fasta(tmp_path / f"genome_{label}.fa", regions)
            gff_v013 = _write_miniprot_gff(
                tmp_path / f"v013_{label}.gff3",
                strand,
                v013_rows,
                stop_codon=stop,
                include_stop_in_mrna=True,
            )
            gff_prev013 = _write_miniprot_gff(
                tmp_path / f"prev013_{label}.gff3",
                strand,
                prev013_rows,
                stop_codon=stop,
                include_stop_in_mrna=False,
            )

            parsed_v013 = gff2dict(gff_v013, fasta, gff_format="miniprot", debug=False)
            parsed_prev013 = gff2dict(gff_prev013, fasta, gff_format="miniprot", debug=False)

            for key in parity_keys:
                assert (
                    parsed_prev013["MP000001"][key] == parsed_v013["MP000001"][key]
                ), f"Mismatch for strand={strand} key={key}"

            align_v013 = tmp_path / f"align_v013_{label}.gff3"
            align_prev013 = tmp_path / f"align_prev013_{label}.gff3"
            dict2gff3alignments(parsed_v013, output=str(align_v013), alignments="protein")
            dict2gff3alignments(parsed_prev013, output=str(align_prev013), alignments="protein")
            assert align_prev013.read_text() == align_v013.read_text()

    def test_minus_strand_ascending_order_with_stop_codon_both_versions(self, tmp_path):
        fasta = _write_fasta(tmp_path / "genome.fa", _minus_strand_regions())
        desc_v013 = [
            (500, 589, 0, "0.95", "prot1 1 30"),
            (301, 390, 0, "0.85", "prot1 31 60"),
            (100, 189, 0, "0.75", "prot1 61 90"),
        ]
        asc_v013 = list(reversed(desc_v013))
        asc_prev013 = [
            (103, 189, 0, "0.75", "prot1 61 90"),
            (301, 390, 0, "0.85", "prot1 31 60"),
            (500, 589, 0, "0.95", "prot1 1 30"),
        ]

        ref_gff = _write_miniprot_gff(tmp_path / "ref.gff3", "-", desc_v013, stop_codon=(100, 102))
        ref_parsed = gff2dict(ref_gff, fasta, gff_format="miniprot", debug=False)
        ref_align = tmp_path / "ref_align.gff3"
        dict2gff3alignments(ref_parsed, output=str(ref_align), alignments="protein")
        ref_text = ref_align.read_text()

        for name, rows, include_stop in (
            ("asc_v013", asc_v013, True),
            ("asc_prev013", asc_prev013, False),
        ):
            gff = _write_miniprot_gff(
                tmp_path / f"{name}.gff3",
                "-",
                rows,
                stop_codon=(100, 102),
                include_stop_in_mrna=include_stop,
            )
            parsed = gff2dict(gff, fasta, gff_format="miniprot", debug=False)
            assert parsed["MP000001"] == ref_parsed["MP000001"]

            out_align = tmp_path / f"{name}_align.gff3"
            dict2gff3alignments(parsed, output=str(out_align), alignments="protein")
            assert out_align.read_text() == ref_text

    def test_misplaced_stop_codon_does_not_corrupt_cds(self, tmp_path):
        fasta = _write_fasta(tmp_path / "genome.fa", _minus_strand_regions())
        cds_rows = [
            (500, 589, 0, "0.95", "prot1 1 30"),
            (301, 390, 0, "0.85", "prot1 31 60"),
            (100, 189, 0, "0.75", "prot1 61 90"),
        ]
        expected_coords = [(500, 589), (301, 390), (100, 189)]

        bad_stops = [
            ("wrong_contig", (100, 102), "contig2", "-"),
            ("wrong_strand", (100, 102), CONTIG, "+"),
            ("interior", (301, 303), CONTIG, "-"),
        ]
        for name, stop, stop_contig, stop_strand in bad_stops:
            gff = _write_miniprot_gff(
                tmp_path / f"{name}.gff3",
                "-",
                cds_rows,
                stop_codon=stop,
                include_stop_in_mrna=False,
                stop_contig=stop_contig,
                stop_strand=stop_strand,
            )
            raw, _ = _gff_miniprot_parser(gff, fasta, {})
            assert raw["MP000001"]["CDS"][0] == expected_coords
            assert raw["MP000001"]["mRNA"][0] == expected_coords

    def test_alignment_parser_preserves_target_and_score_when_sorted(self, tmp_path):
        fasta = _write_fasta(tmp_path / "genome.fa", _minus_strand_regions())
        gff_path = tmp_path / "align_in.gff3"
        lines = [
            "##gff-version 3",
            f"{CONTIG}\tminiprot\tnucleotide_to_protein_match\t100\t189\t75.0\t-\t.\tID=MP1;Target=prot1 61 90;",
            f"{CONTIG}\tminiprot\tnucleotide_to_protein_match\t301\t390\t85.0\t-\t.\tID=MP1;Target=prot1 31 60;",
            f"{CONTIG}\tminiprot\tnucleotide_to_protein_match\t500\t589\t95.0\t-\t.\tID=MP1;Target=prot1 1 30;",
        ]
        gff_path.write_text("\n".join(lines) + "\n")

        parsed = gff2dict(str(gff_path), fasta, gff_format="alignment", debug=False)
        rows = _export_alignment_rows(parsed, tmp_path / "align_out.gff3")
        assert rows == [
            (500, 589, "95.0", "prot1 1 30"),
            (301, 390, "85.0", "prot1 31 60"),
            (100, 189, "75.0", "prot1 61 90"),
        ]
