"""
Unit tests for core GFF validation, gap trimming, UTR calculation, and GTF phase fixes.
"""

from gfftk.fasta import RevComp, translate
from gfftk.gff import (
    _calculate_utrs_for_transcript,
    dict2gtf,
    gff2dict,
    start_end_gap,
    validate_models,
)


def _write_fasta(path, contigs):
    lines = []
    for name, seq in contigs.items():
        lines.append(f">{name}\n{seq}\n")
    path.write_text("".join(lines))
    return str(path)


def _write_gff(path, lines):
    path.write_text("##gff-version 3\n" + "\n".join(lines) + "\n")
    return str(path)


def _parse_gtf_rows(path):
    rows = []
    for line in path.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        cols = line.split("\t")
        rows.append((cols[2], int(cols[3]), int(cols[4]), cols[6], cols[7], cols[8]))
    return rows


class TestGFFValidationBatch1:
    """Tests covering validate_models, codon_start, start_end_gap, UTRs, and dict2gtf."""

    def test_validate_models_respects_table_gap_filter_and_logger(self, tmp_path):
        # CDS starts with GTG (V / partialStart=True in table 1, M / partialStart=False in table 11)
        cds_gtg_start = "GTG" + "GCT" * 10 + "TAA"  # 36 bp
        # Exon with leading NNN gap to verify gap_filter=False does not trim
        cds_leading_n = "NNN" + "ATG" + "GCT" * 10 + "TAA"  # 39 bp

        seq = ["C"] * 400
        seq[9:45] = list(cds_gtg_start)
        seq[99:138] = list(cds_leading_n)
        fasta = _write_fasta(tmp_path / "genome.fa", {"contig1": "".join(seq)})

        gff = _write_gff(
            tmp_path / "genes.gff3",
            [
                "contig1\ttest\tgene\t10\t45\t.\t+\t.\tID=g1",
                "contig1\ttest\tmRNA\t10\t45\t.\t+\t.\tID=m1;Parent=g1",
                "contig1\ttest\texon\t10\t45\t.\t+\t.\tID=e1;Parent=m1",
                "contig1\ttest\tCDS\t10\t45\t.\t+\t0\tID=c1;Parent=m1",
                "contig1\ttest\tgene\t100\t138\t.\t+\t.\tID=g2",
                "contig1\ttest\tmRNA\t100\t138\t.\t+\t.\tID=m2;Parent=g2",
                "contig1\ttest\texon\t100\t138\t.\t+\t.\tID=e2;Parent=m2",
                "contig1\ttest\tCDS\t100\t138\t.\t+\t0\tID=c2;Parent=m2",
            ],
        )

        # Standard table 1: GTG translates to V and is marked partialStart
        ann1 = gff2dict(gff, fasta, table=1, gap_filter=False, debug=False)
        assert ann1["g1"]["protein"][0].startswith("VA")
        assert ann1["g1"]["partialStart"] == [True]
        # With gap_filter=False, leading NNN must NOT be stripped
        assert ann1["g2"]["mRNA"][0] == [(100, 138)]
        assert ann1["g2"]["CDS"][0] == [(100, 138)]
        assert ann1["g2"]["transcript"][0].startswith("NNN")

        # Table 11 (bacterial/archaeal): GTG is a valid start codon -> M, complete start
        ann11 = gff2dict(gff, fasta, table=11, gap_filter=False, debug=False)
        assert ann11["g1"]["protein"][0].startswith("MA")
        assert ann11["g1"]["partialStart"] == [False]

        # Custom callable Python function logger must work without AttributeError
        messages = []
        ann_log = validate_models(
            {
                "g1": {
                    "name": None,
                    "type": ["mRNA"],
                    "transcript": [],
                    "cds_transcript": [],
                    "protein": [],
                    "5UTR": [[]],
                    "3UTR": [[]],
                    "gene_synonym": [],
                    "codon_start": [],
                    "ids": ["m1"],
                    "CDS": [[(10, 45)]],
                    "mRNA": [[(10, 45)]],
                    "strand": "+",
                    "EC_number": [[]],
                    "location": (10, 45),
                    "contig": "contig1",
                    "product": [None],
                    "source": "test",
                    "phase": [[0]],
                    "db_xref": [[]],
                    "go_terms": [[]],
                    "note": [[]],
                    "partialStart": [],
                    "partialStop": [],
                    "pseudo": False,
                }
            },
            {"contig1": "".join(seq)},
            logger=messages.append,
            table=11,
            gap_filter=False,
        )
        assert ann_log["g1"]["protein"][0].startswith("MA")

    def test_minus_strand_codon_start_gt_1_cds_transcript_matches_protein(self, tmp_path):
        # Coding frame starting after 1 extra base (phase=1 -> codon_start=2)
        coding_p1 = "ATG" + "GCT" * 5 + "GAA" * 5 + "TAA"  # 36 bp
        raw_p1 = "A" + coding_p1  # 37 bp on minus strand (5'->3')
        # Coding frame starting after 2 extra bases (phase=2 -> codon_start=3)
        coding_p2 = "ATG" + "AAA" * 5 + "GCC" * 5 + "TAG"  # 36 bp
        raw_p2 = "GT" + coding_p2  # 38 bp on minus strand (5'->3')

        seq = ["C"] * 400
        # 1-based inclusive [100, 136] = 37 bp
        seq[99:136] = list(RevComp(raw_p1))
        # 1-based inclusive [200, 237] = 38 bp
        seq[199:237] = list(RevComp(raw_p2))
        fasta = _write_fasta(tmp_path / "genome.fa", {"contig1": "".join(seq)})

        gff = _write_gff(
            tmp_path / "minus_phase.gff3",
            [
                "contig1\ttest\tgene\t100\t136\t.\t-\t.\tID=g_p1",
                "contig1\ttest\tmRNA\t100\t136\t.\t-\t.\tID=m_p1;Parent=g_p1",
                "contig1\ttest\texon\t100\t136\t.\t-\t.\tID=e_p1;Parent=m_p1",
                "contig1\ttest\tCDS\t100\t136\t.\t-\t1\tID=c_p1;Parent=m_p1",
                "contig1\ttest\tgene\t200\t237\t.\t-\t.\tID=g_p2",
                "contig1\ttest\tmRNA\t200\t237\t.\t-\t.\tID=m_p2;Parent=g_p2",
                "contig1\ttest\texon\t200\t237\t.\t-\t.\tID=e_p2;Parent=m_p2",
                "contig1\ttest\tCDS\t200\t237\t.\t-\t2\tID=c_p2;Parent=m_p2",
            ],
        )

        ann = gff2dict(gff, fasta, debug=False)
        for gid, raw_cds, expected_cs in (
            ("g_p1", raw_p1, 2),
            ("g_p2", raw_p2, 3),
        ):
            gene = ann[gid]
            assert gene["codon_start"][0] == expected_cs
            assert len(gene["cds_transcript"][0]) == len(raw_cds) - (expected_cs - 1)
            assert translate(gene["cds_transcript"][0], "-", 0) == gene["protein"][0]
            assert RevComp(gene["cds_transcript"][0]).startswith("ATG")

    def test_start_end_gap_minus_strand_and_multi_exon_n_gaps(self, tmp_path):
        # 1. Plus strand, lowercase trailing nnn, no in-place mutation of input coords
        orig_plus = [(100, 109), (200, 209)]
        plus_seq = "NN" + "ATGCATGC" + "ACGTACG" + "nnn"
        trimmed_seq, trimmed_coords = start_end_gap(plus_seq, orig_plus, strand="+")
        assert trimmed_seq == "ATGCATGCACGTACG"
        assert trimmed_coords == [(102, 109), (200, 206)]
        assert orig_plus == [(100, 109), (200, 209)]

        # 2. Minus strand (descending coords): leading NN trims leftmost (index -1),
        #    trailing NNN trims rightmost (index 0)
        orig_minus = [(500, 509), (100, 109)]
        minus_seq = "NN" + "ATGCATGC" + "ACGTACG" + "NNN"
        trimmed_seq_m, trimmed_coords_m = start_end_gap(minus_seq, orig_minus, strand="-")
        assert trimmed_seq_m == "ATGCATGCACGTACG"
        assert trimmed_coords_m == [(500, 506), (102, 109)]
        assert orig_minus == [(500, 509), (100, 109)]

        # 3. All-N terminal exon dropped without coordinate inversion
        orig_drop = [(100, 104), (200, 209)]
        drop_seq = "NNNNN" + "N" + "ATGCATGCA"
        trimmed_seq_d, trimmed_coords_d = start_end_gap(drop_seq, orig_drop, strand="+")
        assert trimmed_seq_d == "ATGCATGCA"
        assert trimmed_coords_d == [(201, 209)]

        # 4. Entire sequence is Ns -> empty seq and coords
        empty_seq, empty_coords = start_end_gap("NNNNNN", [(10, 15)], strand="+")
        assert empty_seq == ""
        assert empty_coords == []

        # 5. Integration via gff2dict(..., gap_filter=True) on + and - strands
        #    with 2 leading Ns at the 5' end of the CDS (phase 2 -> after stripping 2 Ns, phase 0)
        coding = "ATG" + "GCT" * 5 + "TAA"  # 21 bp
        cds_5p_gap = "NN" + coding  # 23 bp
        seq = ["C"] * 400
        seq[9:32] = list(cds_5p_gap)  # + strand [10, 32]
        seq[99:122] = list(RevComp(cds_5p_gap))  # - strand [100, 122]
        fasta = _write_fasta(tmp_path / "gap.fa", {"contig1": "".join(seq)})

        gff = _write_gff(
            tmp_path / "gap.gff3",
            [
                "contig1\ttest\tgene\t10\t32\t.\t+\t.\tID=gp",
                "contig1\ttest\tmRNA\t10\t32\t.\t+\t.\tID=mp;Parent=gp",
                "contig1\ttest\texon\t10\t32\t.\t+\t.\tID=ep;Parent=mp",
                "contig1\ttest\tCDS\t10\t32\t.\t+\t2\tID=cp;Parent=mp",
                "contig1\ttest\tgene\t100\t122\t.\t-\t.\tID=gm",
                "contig1\ttest\tmRNA\t100\t122\t.\t-\t.\tID=mm;Parent=gm",
                "contig1\ttest\texon\t100\t122\t.\t-\t.\tID=em;Parent=mm",
                "contig1\ttest\tCDS\t100\t122\t.\t-\t2\tID=cm;Parent=mm",
            ],
        )

        ann = gff2dict(gff, fasta, gap_filter=True, debug=False)
        assert ann["gp"]["CDS"][0] == [(12, 32)]
        assert len(ann["gp"]["cds_transcript"][0]) == 21
        assert ann["gp"]["protein"][0] == "MAAAAA*"
        assert ann["gp"]["phase"][0] == [0]

        assert ann["gm"]["CDS"][0] == [(100, 120)]
        assert len(ann["gm"]["cds_transcript"][0]) == 21
        assert ann["gm"]["protein"][0] == "MAAAAA*"
        assert ann["gm"]["phase"][0] == [0]

    def test_calculate_utrs_minus_strand_explicit_utrs_and_multi_exon_utrs(self, tmp_path):
        # 1. Minus-strand gene with multi-exon 3' UTR (low coords) and single-exon 5' UTR (high coords)
        minus_gene = {
            "strand": "-",
            "mRNA": [[(450, 550), (200, 350), (100, 150)]],
            "CDS": [[(450, 500), (250, 350)]],
            "5UTR": [[]],
            "3UTR": [[]],
        }
        _calculate_utrs_for_transcript(minus_gene, 0)
        assert minus_gene["5UTR"][0] == [(501, 550)]
        assert minus_gene["3UTR"][0] == [(200, 249), (100, 150)]

        # 2. Plus-strand gene with multi-exon 5' UTR preserving the intron between 150 and 200
        plus_gene = {
            "strand": "+",
            "mRNA": [[(100, 150), (200, 350), (450, 550)]],
            "CDS": [[(250, 350), (450, 500)]],
            "5UTR": [[]],
            "3UTR": [[]],
        }
        _calculate_utrs_for_transcript(plus_gene, 0)
        assert plus_gene["5UTR"][0] == [(100, 150), (200, 249)]
        assert plus_gene["3UTR"][0] == [(501, 550)]

        # 3. Explicit UTRs must NOT be overwritten
        seq = "A" * 700
        fasta = _write_fasta(tmp_path / "utr.fa", {"contig1": seq})
        gff = _write_gff(
            tmp_path / "utr.gff3",
            [
                "contig1\ttest\tgene\t100\t550\t.\t-\t.\tID=g_exp",
                "contig1\ttest\tmRNA\t100\t550\t.\t-\t.\tID=m_exp;Parent=g_exp",
                "contig1\ttest\texon\t100\t150\t.\t-\t.\tID=e1;Parent=m_exp",
                "contig1\ttest\texon\t200\t350\t.\t-\t.\tID=e2;Parent=m_exp",
                "contig1\ttest\texon\t450\t550\t.\t-\t.\tID=e3;Parent=m_exp",
                "contig1\ttest\tCDS\t450\t500\t.\t-\t0\tID=c1;Parent=m_exp",
                "contig1\ttest\tCDS\t250\t350\t.\t-\t0\tID=c2;Parent=m_exp",
                "contig1\ttest\tfive_prime_UTR\t510\t540\t.\t-\t.\tID=u5;Parent=m_exp",
                "contig1\ttest\tthree_prime_UTR\t110\t140\t.\t-\t.\tID=u3;Parent=m_exp",
                # SGD-style gene with five_prime_UTR_intron on + strand
                "contig1\ttest\tgene\t560\t680\t.\t+\t.\tID=g_utri",
                "contig1\ttest\tmRNA\t560\t680\t.\t+\t.\tID=m_utri;Parent=g_utri",
                "contig1\ttest\tfive_prime_UTR_intron\t575\t595\t.\t+\t.\tID=ui1;Parent=m_utri",
                "contig1\ttest\tCDS\t610\t670\t.\t+\t0\tID=cu1;Parent=m_utri",
            ],
        )
        ann = gff2dict(gff, fasta, debug=False)
        assert ann["g_exp"]["5UTR"][0] == [(510, 540)]
        assert ann["g_exp"]["3UTR"][0] == [(110, 140)]
        assert ann["g_utri"]["5UTR"][0] == [(560, 574), (596, 609)]
        assert ann["g_utri"]["3UTR"][0] == [(671, 680)]

    def test_dict2gtf_phases_complete_partial_and_short_terminal_exon(self, tmp_path):
        ann = {
            "g_plus_complete": {
                "contig": "contig1",
                "source": "test",
                "strand": "+",
                "location": (10, 131),
                "ids": ["m1"],
                "type": ["mRNA"],
                "CDS": [[(10, 19), (50, 60), (120, 131)]],  # lengths 10, 11, 12
                "mRNA": [[(10, 19), (50, 60), (120, 131)]],
                "5UTR": [[]],
                "3UTR": [[]],
                "codon_start": [1],
                "partialStart": [False],
                "partialStop": [False],
            },
            "g_plus_partial": {
                "contig": "contig1",
                "source": "test",
                "strand": "+",
                "location": (200, 329),
                "ids": ["m2"],
                "type": ["mRNA"],
                "CDS": [[(200, 209), (250, 260), (320, 329)]],  # lengths 10, 11, 10
                "mRNA": [[(200, 209), (250, 260), (320, 329)]],
                "5UTR": [[]],
                "3UTR": [[]],
                "codon_start": [1],
                "partialStart": [False],
                "partialStop": [True],
            },
            "g_minus_complete": {
                "contig": "contig1",
                "source": "test",
                "strand": "-",
                "location": (400, 521),
                "ids": ["m3"],
                "type": ["mRNA"],
                "CDS": [[(512, 521), (450, 460), (400, 411)]],  # lengths 10, 11, 12
                "mRNA": [[(512, 521), (450, 460), (400, 411)]],
                "5UTR": [[]],
                "3UTR": [[]],
                "codon_start": [1],
                "partialStart": [False],
                "partialStop": [False],
            },
            "g_short_stop_plus": {
                "contig": "contig1",
                "source": "test",
                "strand": "+",
                "location": (600, 652),
                "ids": ["m4"],
                "type": ["mRNA"],
                "CDS": [[(600, 629), (650, 652)]],  # 3-bp stop-only terminal exon
                "mRNA": [[(600, 629), (650, 652)]],
                "5UTR": [[]],
                "3UTR": [[]],
                "codon_start": [1],
                "partialStart": [False],
                "partialStop": [False],
            },
            "g_short_stop_minus": {
                "contig": "contig1",
                "source": "test",
                "strand": "-",
                "location": (700, 752),
                "ids": ["m5"],
                "type": ["mRNA"],
                "CDS": [[(723, 752), (700, 702)]],  # 3-bp stop-only terminal exon
                "mRNA": [[(723, 752), (700, 702)]],
                "5UTR": [[]],
                "3UTR": [[]],
                "codon_start": [1],
                "partialStart": [False],
                "partialStop": [False],
            },
        }
        gtf_path = tmp_path / "out.gtf"
        dict2gtf(ann, output=str(gtf_path))
        rows = _parse_gtf_rows(gtf_path)

        by_tx = {}
        for ftype, start, end, strand, phase, attrs in rows:
            tx = attrs.split('transcript_id "')[1].split('"')[0]
            by_tx.setdefault(tx, []).append((ftype, start, end, strand, phase))

        # Complete + strand: phases 0, 2, 0; stop_codon 129-131
        cds_m1 = [r for r in by_tx["m1"] if r[0] == "CDS"]
        stop_m1 = [r for r in by_tx["m1"] if r[0] == "stop_codon"]
        assert [(r[1], r[2], r[4]) for r in cds_m1] == [
            (10, 19, "0"),
            (50, 60, "2"),
            (120, 128, "0"),
        ]
        assert [(r[1], r[2]) for r in stop_m1] == [(129, 131)]

        # PartialStop + strand: phases MUST still advance 0, 2, 0
        cds_m2 = [r for r in by_tx["m2"] if r[0] == "CDS"]
        assert [(r[1], r[2], r[4]) for r in cds_m2] == [
            (200, 209, "0"),
            (250, 260, "2"),
            (320, 329, "0"),
        ]

        # Complete - strand: phases 0, 2, 0; stop_codon 400-402
        cds_m3 = [r for r in by_tx["m3"] if r[0] == "CDS"]
        stop_m3 = [r for r in by_tx["m3"] if r[0] == "stop_codon"]
        assert [(r[1], r[2], r[4]) for r in cds_m3] == [
            (512, 521, "0"),
            (450, 460, "2"),
            (403, 411, "0"),
        ]
        assert [(r[1], r[2]) for r in stop_m3] == [(400, 402)]

        # Short 3-bp terminal stop exons: NO inverted CDS (start > end)
        for tx, expected_stop in (("m4", (650, 652)), ("m5", (700, 702))):
            cds_rows = [r for r in by_tx[tx] if r[0] == "CDS"]
            stop_rows = [r for r in by_tx[tx] if r[0] == "stop_codon"]
            assert all(r[1] <= r[2] for r in cds_rows)
            assert len(cds_rows) == 1
            assert [(r[1], r[2]) for r in stop_rows] == [expected_stop]

    def test_validate_models_preserves_single_gene_synonym_and_handles_short_cds(self, tmp_path):
        coding = "ATG" + "GCT" * 5 + "TAA"  # 21 bp
        seq = ["C"] * 300
        seq[9:30] = list(coding)
        seq[99:101] = list("AT")  # 2-bp partial CDS -> protSeq == ""
        fasta = _write_fasta(tmp_path / "syn.fa", {"contig1": "".join(seq)})

        gff = _write_gff(
            tmp_path / "syn.gff3",
            [
                "contig1\ttest\tgene\t10\t30\t.\t+\t.\tID=g_one;Alias=SYN1",
                "contig1\ttest\tmRNA\t10\t30\t.\t+\t.\tID=m_one;Parent=g_one",
                "contig1\ttest\texon\t10\t30\t.\t+\t.\tID=e_one;Parent=m_one",
                "contig1\ttest\tCDS\t10\t30\t.\t+\t0\tID=c_one;Parent=m_one",
                "contig1\ttest\tgene\t40\t60\t.\t+\t.\tID=g_dup;Alias=SYN1,SYN2,SYN1",
                "contig1\ttest\tmRNA\t40\t60\t.\t+\t.\tID=m_dup;Parent=g_dup",
                "contig1\ttest\texon\t40\t60\t.\t+\t.\tID=e_dup;Parent=m_dup",
                "contig1\ttest\tCDS\t40\t60\t.\t+\t0\tID=c_dup;Parent=m_dup",
                "contig1\ttest\tgene\t100\t101\t.\t+\t.\tID=g_short",
                "contig1\ttest\tmRNA\t100\t101\t.\t+\t.\tID=m_short;Parent=g_short",
                "contig1\ttest\texon\t100\t101\t.\t+\t.\tID=e_short;Parent=m_short",
                "contig1\ttest\tCDS\t100\t101\t.\t+\t0\tID=c_short;Parent=m_short",
            ],
        )

        ann = gff2dict(gff, fasta, debug=False)
        assert ann["g_one"]["gene_synonym"] == ["SYN1"]
        assert set(ann["g_dup"]["gene_synonym"]) == {"SYN1", "SYN2"}
        assert len(ann["g_dup"]["gene_synonym"]) == 2
        assert ann["g_short"]["partialStart"] == [True]
        assert ann["g_short"]["partialStop"] == [True]

        # Unknown phase '?' must resolve in results without mutating input dict phase list
        raw_entry = {
            "g_q": {
                "name": None,
                "type": ["mRNA"],
                "transcript": [],
                "cds_transcript": [],
                "protein": [],
                "5UTR": [[]],
                "3UTR": [[]],
                "gene_synonym": [],
                "codon_start": [],
                "ids": ["m_q"],
                "CDS": [[(10, 30)]],
                "mRNA": [[(10, 30)]],
                "strand": "+",
                "EC_number": [[]],
                "location": (10, 30),
                "contig": "contig1",
                "product": [None],
                "source": "test",
                "phase": [["?"]],
                "db_xref": [[]],
                "go_terms": [[]],
                "note": [[]],
                "partialStart": [],
                "partialStop": [],
                "pseudo": False,
            }
        }
        orig_phase_list = raw_entry["g_q"]["phase"][0]
        validated = validate_models(raw_entry, {"contig1": "".join(seq)})
        assert validated["g_q"]["phase"][0] == [0]
        assert isinstance(orig_phase_list, list)
        assert orig_phase_list == ["?"]
