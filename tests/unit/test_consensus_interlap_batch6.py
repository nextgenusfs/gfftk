"""
Batch 6 unit tests for gfftk.interlap and gfftk.consensus:
- InterLap generator/empty/dict-payload/np.integer/closest/non-mutating reduce
- UTR clamping against neighbors, single-exon 5'+3' merge, select_best_utrs bounds,
  check_intron_compatibility CDS-splitting and retained introns
- Repeat filtering: gff2interlap repeat_region, bed2interlap headers, .bed.gz,
  merged overlapping repeats
- Opposite-strand containment (score-aware, passing-only), minscore=0, no .loci.json
  without debug, auto_score_threshold empty order, de_novo_distance, src_scaling_factor,
  solve_sub_loci by score, deterministic ties, cluster_by_aed 1-gene & transitive merge,
  map_coords non-aliasing, order_sources, refine_cluster, unstranded evidence,
  gffevidence2dict Target & multi-file IDs, gff_writer missing cds, reasonable_model 1-based.
"""

import gzip

import numpy as np

from gfftk import consensus, interlap


def _write_fasta(tmp_path, seqs):
    fp = tmp_path / "genome.fa"
    fp.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    return str(fp)


class TestBatch6InterLap:
    def test_generator_empty_add_dict_payloads_np_int_closest_and_reduce(self):
        # Generator init & empty add
        il = interlap.InterLap(x for x in [(10, 20), (15, 25)])
        assert len(il) == 2
        il.add([])
        assert len(il) == 2

        # Equal-coordinate tuples with dict payloads (no TypeError)
        il_d = interlap.InterLap()
        il_d.update([(10, 20, {"a": 1}), (10, 20, {"b": 2})])
        assert len(list(il_d.find((15, 15)))) == 2
        assert len(list(il_d.closest((30, 35)))) == 2

        # numpy integer coordinates
        il_np = interlap.InterLap()
        il_np.add((np.int64(10), np.int64(20), "np_item"))
        assert len(list(il_np.find((12, 18)))) == 1

        # closest edge cases: empty, single item, near 0, long upstream interval
        assert list(interlap.InterLap().closest((1, 5))) == []
        il_one = interlap.InterLap([(100, 110)])
        assert list(il_one.closest((1, 5))) == [(100, 110)]
        assert list(il_one.closest((500, 510))) == [(100, 110)]
        il_long = interlap.InterLap([(1, 1000), (990, 995), (1050, 1060)])
        assert (1, 1000) in list(il_long.closest((1001, 1005)))

        # reduce must not mutate caller list
        orig = [(20, 30), (1, 10), (5, 15)]
        snapshot = list(orig)
        reduced = interlap.reduce(orig)
        assert reduced == [(1, 15), (20, 30)]
        assert orig == snapshot


class TestBatch6UTRAndIntrons:
    def test_extend_utrs_neighbor_clamping_and_single_exon_merge(self, tmp_path):
        fasta = _write_fasta(tmp_path, {"chr1": "A" * 2000})
        # Single-exon gene1 (500-600) with neighbor gene2 starting at 630 on + strand
        # Transcript extends 5' UTR to 450 and 3' UTR to 660 (overlapping neighbor!)
        models = {
            "g1": {
                "contig": "chr1",
                "strand": "+",
                "location": (500, 600),
                "coords": [(500, 600)],
                "score": 10,
                "source": "s",
            },
            "g2": {
                "contig": "chr1",
                "strand": "+",
                "location": (630, 800),
                "coords": [(630, 800)],
                "score": 10,
                "source": "s",
            },
        }
        transcripts = {
            "t1": {
                "contig": "chr1",
                "strand": "+",
                "coords": [(450, 660)],
            }
        }
        res = consensus.extend_utrs(
            models, transcripts, fasta, min_utr_length=10, max_utr_length=2000, log=lambda _: None
        )
        # 3' UTR must be clamped to <= 628 (2 bp gap before g2 at 630)
        assert res["g1"]["location"][1] <= 628
        assert max(e[1] for e in res["g1"]["three_prime_utr"]) <= 628
        # Single-exon CDS with contiguous 5' and 3' UTR must merge into 1 exon
        assert len(res["g1"]["coords"]) == 1
        assert res["g1"]["coords"][0] == (450, 628)

    def test_select_best_utrs_length_bounds_and_sorted_median(self):
        # 3 UTRs with 1 exon each: lengths 100, 1500, 200 (unsorted!) -> median must be 200
        utrs = [
            [(100, 199)],  # len 100
            [(100, 1599)],  # len 1500
            [(100, 299)],  # len 200
        ]
        # With consensus boundaries matching (100, 199) or median, ensure length respected
        best, method = consensus.select_best_utrs(
            [[(100, 109)], [(200, 209)], [(100, 299)]], "+", min_length=10, max_length=250
        )
        if best is not None:
            total = sum(e[1] - e[0] + 1 for e in best)
            assert 10 <= total <= 250

        # Ensure unsorted list selects a valid median length (100 or 200), not outlier 1500
        best_u, method_u = consensus.select_best_utrs(utrs, "+", min_length=10, max_length=2000)
        assert best_u is not None
        assert sum(e[1] - e[0] + 1 for e in best_u) in (100, 200)

        # Verify max_length is strictly enforced even when consensus exons exceed max_length
        utrs_over = [
            [(1, 30), (100, 130)],
            [(1, 30), (100, 130)],
        ]
        res_over, _ = consensus.select_best_utrs(utrs_over, "+", min_length=10, max_length=80)
        if res_over is not None:
            assert sum(e[1] - e[0] + 1 for e in res_over) <= 80

    def test_check_intron_compatibility_cds_split_and_retained_intron(self):
        # Single-exon CDS (100-500) vs transcript with intron inside CDS (200-300) -> False
        assert (
            consensus.check_intron_compatibility([(100, 500)], [(50, 199), (301, 550)], "+")
            is False
        )
        # Single-exon CDS (200-500) vs transcript with UTR-only intron (100-150) -> True
        assert (
            consensus.check_intron_compatibility([(200, 500)], [(50, 99), (151, 550)], "+") is True
        )
        # Model with intron (200-300) vs transcript that RETAINS that intron while having another intron (400-450) -> False
        assert (
            consensus.check_intron_compatibility(
                [(100, 199), (301, 500)],
                [(100, 399), (451, 550)],
                "+",
            )
            is False
        )


class TestBatch6Repeats:
    def test_gff2interlap_bed2interlap_and_merged_overlap(self, tmp_path):
        fasta = _write_fasta(tmp_path, {"chr1": "A" * 1000})
        rep_gff = tmp_path / "repeats.gff3"
        rep_gff.write_text(
            "##gff-version 3\n"
            "chr1\tRepeatMasker\trepeat_region\t100\t199\t.\t+\t.\tID=r1\n"
            "chr1\tRepeatMasker\tdispersed_repeat\t150\t249\t.\t+\t.\tID=r2\n"
        )
        rep_inter, rep_len = consensus.gff2interlap(str(rep_gff), fasta)
        assert rep_len == 150  # merged 100..249 inclusive
        assert len(list(rep_inter["chr1"].find((120, 130)))) >= 1

        rep_bed_gz = tmp_path / "repeats.bed.gz"
        with gzip.open(rep_bed_gz, "wt") as f:
            f.write("track name=rep\n")
            f.write("browser position chr1:1-500\n")
            f.write("# comment\n\n")
            # Two overlapping 60% repeats covering only 60% (100..160) of gene (100..200)
            f.write("chr1\t99\t160\n")
            f.write("chr1\t99\t160\n")
        bed_inter, bed_len = consensus.bed2interlap(str(rep_bed_gz))
        assert bed_len > 0

        models = {
            "g1": {
                "contig": "chr1",
                "location": (100, 200),
            }
        }
        filtered, dropped = consensus.filter_models_repeats(
            fasta, str(rep_bed_gz), models, filter_threshold=90, log=False
        )
        assert dropped == 0
        assert "g1" in filtered


class TestBatch6ScoringClusteringAndHelpers:
    def test_opposite_strand_containment_minscore_zero_and_no_loci_json(self, tmp_path):
        cds_plus = "ATG" + "GCT" * 40 + "TAA"  # 126 bp
        seq = list("C" * 1000)
        seq[300:426] = list(cds_plus)
        # Put a weak longer minus-strand gene spanning 100..700 (internal stop or weight 0 -> fails threshold)
        fasta = _write_fasta(tmp_path, {"chr1": "".join(seq)})
        g_plus = tmp_path / "plus.gff3"
        g_plus.write_text(
            "##gff-version 3\n"
            "chr1\tsrc_good\tgene\t301\t426\t.\t+\t.\tID=gp\n"
            "chr1\tsrc_good\tmRNA\t301\t426\t.\t+\t.\tID=gp-T1;Parent=gp\n"
            "chr1\tsrc_good\texon\t301\t426\t.\t+\t.\tID=gp.e1;Parent=gp-T1\n"
            "chr1\tsrc_good\tCDS\t301\t426\t.\t+\t0\tID=gp.c1;Parent=gp-T1\n"
        )
        # Minus-strand spanning gene (using valid coding seq on minus strand so get_loci keeps it)
        from gfftk.fasta import RevComp

        cds_minus = "ATG" + "AAA" * 150 + "TGA"  # 456 bp
        seq[200:656] = list(RevComp(cds_minus))
        # Restore plus gene exon in the middle
        seq[300:426] = list(cds_plus)
        fasta = _write_fasta(tmp_path, {"chr1": "".join(seq)})
        g_minus = tmp_path / "minus.gff3"
        g_minus.write_text(
            "##gff-version 3\n"
            "chr1\tsrc_bad\tgene\t201\t656\t.\t-\t.\tID=gm\n"
            "chr1\tsrc_bad\tmRNA\t201\t656\t.\t-\t.\tID=gm-T1;Parent=gm\n"
            "chr1\tsrc_bad\texon\t201\t656\t.\t-\t.\tID=gm.e1;Parent=gm-T1\n"
            "chr1\tsrc_bad\tCDS\t201\t656\t.\t-\t0\tID=gm.c1;Parent=gm-T1\n"
        )
        out = tmp_path / "cons.gff3"
        # src_bad has weight 0 (fails score threshold), so it MUST NOT kill gp on opposite strand
        res = consensus.generate_consensus(
            fasta,
            [str(g_plus), str(g_minus)],
            False,
            False,
            ["src_good:2", "src_bad:0"],
            str(out),
            minscore=0,
            utrs=False,
            debug=False,
            num_processes=1,
            log=lambda _: None,
        )
        assert any(v["source"] == "src_good" for v in res.values())
        assert not (tmp_path / "cons.gff3.loci.json").exists()

    def test_auto_score_threshold_de_novo_distance_and_src_scaling(self):
        # Empty order must not raise ValueError
        assert consensus.auto_score_threshold({}, {}) == 7

        # 2 disjoint genes (AED=1.0) -> score 0.0 (not 1.0)
        locus = {
            "genes": [
                ("g1.aaa", "srcA", [[(10, 100)]], 1),
                ("g2.aaa", "srcB", [[(500, 600)]], 1),
            ]
        }
        dnd = consensus.de_novo_distance(locus)
        assert dnd["g1.aaa"] == 0.0
        assert dnd["g2.aaa"] == 0.0

        # Empty locus
        assert consensus.de_novo_distance({"genes": []}) == {}

        # src_scaling_factor with explicit gene_sources handles same-UUID/dotted names
        sf = consensus.src_scaling_factor(
            {"g1.1": 0.2, "g2.1": 0.3},
            gene_sources={"g1.1": "srcA", "g2.1": "srcB"},
        )
        assert sf == 1.0

    def test_solve_sub_loci_and_best_model_deterministic_tiebreak(self):
        # Two overlapping winners: shorter span has HIGHER score -> must win
        besties = {
            ("high_short", (100, 200), 50.0, 0),
            ("low_long", (50, 500), 10.0, 1),
        }
        kept = consensus.solve_sub_loci(besties)
        assert [k[0] for k in kept] == ["high_short"]

        # Deterministic tie-breaking using order (not random.choice)
        locus = {
            "genes": [
                ("g_a", "srcA", [[(100, 250)]], 1),
                ("g_b", "srcB", [[(100, 250)]], 1),
            ],
            "locus": (100, 250),
            "proteins": [],
            "transcripts": [],
            "repeats": [],
        }
        order = {"srcA": 1, "srcB": 10}
        picks = {
            consensus.best_model_default(
                "l1", "chr1", "+", locus, debug=False, weights={}, order=order
            )[0][0]
            for _ in range(10)
        }
        assert picks == {"g_b"}

    def test_cluster_by_aed_single_and_transitive_merge(self):
        single = {"genes": [("g1", "s", [[(10, 200)]], 1)]}
        assert consensus.cluster_by_aed(single) == [["g1"]]

        trans = {
            "genes": [
                ("a", "s1", [[(100, 200)]], 1),
                ("b", "s2", [[(100, 200)]], 1),
                ("c", "s3", [[(100, 200)]], 1),
                ("d", "s4", [[(500, 600)]], 1),
            ]
        }
        clusters = consensus.cluster_by_aed(trans, score=0.01)
        flat = [g for c in clusters for g in c]
        assert sorted(flat) == ["a", "b", "c", "d"]

    def test_map_coords_order_sources_refine_cluster_and_helpers(self, tmp_path):
        # map_coords inner lists must not alias and must handle multi-exon hit
        mapped = consensus.map_coords([(10, 50), (100, 150)], [(12, 48)])
        assert mapped[0] == [2, -2]
        assert mapped[1] == []
        mapped[1].append(999)
        assert mapped[0] == [2, -2]

        # order_sources skips scoring when all models identical
        identical = {
            "genes": [
                ("g1", "s1", [[(10, 100)]], 1),
                ("g2", "s2", [[(10, 100)]], 1),
            ],
            "proteins": [("p1", "p", [(10, 100)])],
            "transcripts": [],
        }
        os_res = consensus.order_sources(identical)
        assert all(v["score"] == 0 for v in os_res.values())

        # refine_cluster must not double-wrap tuple genes
        ref_locus = {
            "genes": [
                ("a", "snap", [[(10, 50)]], 1),
                ("b", "snap", [[(200, 250)]], 1),
                ("c", "aug", [[(15, 45)]], 1),
            ]
        }
        sub = consensus.refine_cluster(ref_locus)
        assert sub is not False
        for group in sub.values():
            for gene in group:
                assert isinstance(gene, tuple) and len(gene) == 4

        # add_evidence routes unstranded '.' to both + and -
        loci = {
            "chr1": {
                "+": [{"locus": (10, 100), "proteins": [], "transcripts": []}],
                "-": [{"locus": (10, 100), "proteins": [], "transcripts": []}],
            }
        }
        evi = {
            "e1": {
                "contig": "chr1",
                "strand": ".",
                "source": "est",
                "coords": [(10, 100)],
                "location": (10, 100),
            }
        }
        consensus.add_evidence(loci, evi, source="transcripts")
        assert len(loci["chr1"]["+"][0]["transcripts"]) == 1
        assert len(loci["chr1"]["-"][0]["transcripts"]) == 1

        # gffevidence2dict handles Target= (capital T) and disambiguates duplicate IDs across files
        f1 = tmp_path / "e1.gff3"
        f2 = tmp_path / "e2.gff3"
        f1.write_text("chr1\tsrc\tEST_match\t10\t50\t99\t+\t.\tID=dup;Target=T1 1 40\n")
        f2.write_text("chr1\tsrc\tEST_match\t200\t250\t99\t+\t.\tID=dup;Target=T2 1 50\n")
        e_dict = {}
        e_dict = consensus.gffevidence2dict(str(f1), e_dict)
        e_dict = consensus.gffevidence2dict(str(f2), e_dict)
        assert len(e_dict) == 2
        assert any(v["target"] == "T1 1 40" for v in e_dict.values())
        assert any(v["target"] == "T2 1 50" for v in e_dict.values())

        # gff_writer handles models without explicit "cds" key
        gw_out = tmp_path / "gw.gff3"
        consensus.gff_writer(
            {
                "m1": {
                    "contig": "chr1",
                    "location": (10, 100),
                    "strand": "+",
                    "score": 5.0,
                    "source": "src",
                    "locus": "l1",
                    "codon_start": 1,
                    "coords": [(10, 100)],
                }
            },
            str(gw_out),
        )
        assert "\tCDS\t10\t100\t" in gw_out.read_text()

        # reasonable_model uses 1-based inclusive lengths: (1, 3) is 3 bp >= min_exon=3
        assert consensus.reasonable_model([(1, 3), (20, 120)], min_exon=3, min_intron=10) is True

    def test_best_model_default_sub_loci_bridging_chimera_fallback(self):
        # Two non-overlapping genemark genes bridged by a chimeric snap model.
        # Proteins strongly support gm1 (100-300), so gm1 wins overall and chim
        # outscores gm2 in sub-locus 1. After gm1 wins and excludes chim, gm2
        # must still be recovered as sub-locus 1's non-overlapping runner-up.
        locus = {
            "locus": (100, 700),
            "genes": [
                ("gm1", "genemark", [[(100, 300)]], 1),
                ("gm2", "genemark", [[(500, 700)]], 1),
                ("chim", "snap", [[(100, 300), (500, 700)]], 1),
            ],
            "proteins": [
                ("p1", "miniprot", [(100, 300)]),
                ("p2", "miniprot", [(100, 300)]),
                ("p3", "miniprot", [(100, 300)]),
                ("p4", "miniprot", [(100, 300)]),
            ],
            "transcripts": [],
            "repeats": [],
        }
        weights = {"genemark": 2, "snap": 2}
        bm = consensus.best_model_default(
            "L1", "chr1", "+", locus, debug=False, weights=weights, order=weights
        )
        assert sorted(x[0] for x in bm) == ["gm1", "gm2"]

        # When a merged model genuinely outscores both split models, only the merged wins.
        locus_merged_wins = {
            "locus": (100, 700),
            "genes": [
                ("gm1", "genemark", [[(100, 300)]], 1),
                ("gm2", "genemark", [[(500, 700)]], 1),
                ("merged", "snap", [[(100, 300), (500, 700)]], 1),
            ],
            "proteins": [
                ("p1", "miniprot", [(100, 300), (500, 700)]),
                ("p2", "miniprot", [(100, 300), (500, 700)]),
                ("p3", "miniprot", [(100, 300), (500, 700)]),
            ],
            "transcripts": [],
            "repeats": [],
        }
        weights_merged = {"genemark": 2, "snap": 4}
        bm2 = consensus.best_model_default(
            "L2",
            "chr1",
            "+",
            locus_merged_wins,
            debug=False,
            weights=weights_merged,
            order=weights_merged,
        )
        assert [x[0] for x in bm2] == ["merged"]
