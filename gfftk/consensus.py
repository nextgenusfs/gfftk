import itertools
import json
import multiprocessing
import os
import sys
import uuid
from collections import Counter, OrderedDict, defaultdict

from natsort import natsorted

from . import interlap
from .fasta import fastaparser
from .gff import gff2dict
from .log import startLogging, system_info
from .utils import check_inputs, zopen


def consensus(args):
    logger = startLogging(logfile=args.logfile)
    global log
    if args.silent:
        log = logger.debug
    else:
        log = logger.info
    system_info(log)
    logger.info(args)
    check_inputs([args.fasta] + args.genes + args.proteins + args.transcripts + [args.repeats])

    # Get number of processes for parallel execution
    num_processes = args.num_processes if hasattr(args, "num_processes") else None

    # Check if using dynamic programming approach
    _ = generate_consensus(
        args.fasta,
        args.genes,
        args.proteins,
        args.transcripts,
        args.weights,
        args.out,
        debug=args.debug,
        minscore=args.minscore,
        repeats=args.repeats,
        repeat_overlap=args.repeat_overlap,
        min_exon=args.min_exon,
        max_exon=args.max_exon,
        min_intron=args.min_intron,
        max_intron=args.max_intron,
        num_processes=num_processes,
        log=log,
    )


def _clip_utr_exons(utr_exons, min_bound=None, max_bound=None):
    clipped = []
    for s, e in utr_exons:
        ns = max(s, min_bound) if min_bound is not None else s
        ne = min(e, max_bound) if max_bound is not None else e
        if ns <= ne:
            clipped.append((ns, ne))
    return clipped


def generate_consensus(
    fasta,
    genes,
    proteins,
    transcripts,
    weights,
    out,
    debug=False,
    minscore=False,
    repeats=False,
    repeat_overlap=90,
    tiebreakers="calculated",
    min_exon=3,
    min_intron=11,
    max_intron=-1,
    max_exon=-1,
    evidence_derived_models=None,
    num_processes=None,
    utrs=True,  # New parameter to control UTR extension
    min_utr_length=10,
    max_utr_length=2000,
    log=sys.stderr.write,
):
    """
    Generate consensus gene models from multiple gene prediction sources and evidence.

    This function is the main entry point for the consensus module. It takes gene predictions
    from multiple sources, along with protein and transcript evidence, and generates consensus
    gene models by selecting the best model at each locus based on evidence and source weights.

    The function performs the following steps:
    1. Parse input GFF3 files and cluster gene models into loci
    2. Calculate source weights based on evidence if tiebreakers="calculated"
    3. Select the best gene model at each locus based on evidence and source weights
    4. Filter out gene models that overlap with repeats (if repeats are provided)
    5. Write the consensus gene models to a GFF3 file

    Parameters:
    -----------
    fasta : str
        Path to the genome FASTA file
    genes : list
        List of paths to gene prediction GFF3 files
    proteins : list
        List of paths to protein alignment GFF3 files
    transcripts : list
        List of paths to transcript alignment GFF3 files
    weights : list
        List of source:weight pairs for weighting gene prediction sources
    out : str
        Path to the output GFF3 file
    debug : bool or str, optional
        Whether to print debug information or path to debug GFF file (default: False)
    minscore : bool or int, optional
        Minimum score threshold for gene models, or False to calculate automatically (default: False)
    repeats : bool or str, optional
        Path to repeats GFF3 or BED file, or False to skip repeat filtering (default: False)
    repeat_overlap : int, optional
        Maximum percentage of gene model that can overlap with repeats (default: 90)
    tiebreakers : str, optional
        Method for calculating source weights, either "calculated" or "user" (default: "calculated")
    min_exon : int, optional
        Minimum exon length in nucleotides (default: 3)
    min_intron : int, optional
        Minimum intron length in nucleotides (default: 11)
    max_intron : int, optional
        Maximum intron length in nucleotides, or -1 for no limit (default: -1)
    max_exon : int, optional
        Maximum exon length in nucleotides, or -1 for no limit (default: -1)
    evidence_derived_models : list, optional
        List of sources that are derived from evidence and should be treated differently (default: [])
    num_processes : int or None, optional
        Number of processes to use for parallel execution, or None for sequential (default: None)
    log : callable, optional
        Function to use for logging (default: sys.stderr.write)

    Returns:
    --------
    dict
        Dictionary of consensus gene models, where keys are gene IDs and values are dictionaries
        containing gene model information (contig, location, strand, source, coords, etc.)
    """
    if evidence_derived_models is None:
        evidence_derived_models = []
    log("GFFtk consensus will generate the best gene model at each locus")
    if weights:
        WEIGHTS = {}
        for x in weights:
            if ":" in x:
                source, w = x.split(":", 1)
            else:
                source = x
                w = 1
            # Try to convert weight to integer, but use default of 1 if it fails
            try:
                WEIGHTS[source] = int(w)
            except (ValueError, TypeError):
                WEIGHTS[source] = 1
                if debug is True:
                    log(
                        f"Warning: Could not convert weight for {source} to integer, using default of 1"
                    )
    else:
        WEIGHTS = {}
    log("Parsing GFF3 files and clustering data into strand specific loci")
    data, parsed_transcripts = parse_data(
        fasta, genes, proteins, transcripts, log=log, return_transcripts=True
    )
    if tiebreakers == "calculated":
        # this will use evidence to calculate source tiebreakers
        order, n_evidence = calculate_source_order(data)
        if n_evidence > 0:
            log(
                "Filtered gene models for evidence: {} loci have >3 genes and >2 alignment evidence".format(
                    n_evidence
                )
            )
    else:
        tmpD = {}
        for contig, obj in data.items():
            for strand in ["+", "-"]:
                for locus in obj[strand]:
                    for gene in locus["genes"]:
                        # Handle different gene tuple formats
                        if len(gene) == 4:
                            name, source, coords, cstart = gene
                        elif len(gene) == 5:
                            name, source, coords, cstart, full_location = gene
                        elif len(gene) == 7:
                            (
                                name,
                                source,
                                coords,
                                cstart,
                                full_location,
                                utr_5,
                                utr_3,
                            ) = gene
                        elif len(gene) == 9:
                            (
                                start,
                                end,
                                name,
                                source,
                                coords,
                                cstart,
                                full_location,
                                utr_5,
                                utr_3,
                            ) = gene
                        else:
                            raise ValueError(f"Unexpected gene tuple length: {len(gene)}")

                        if source in WEIGHTS:
                            ord_score = WEIGHTS.get(source)
                        else:
                            ord_score = 1
                        if source not in tmpD:
                            tmpD[source] = ord_score
        order = OrderedDict(sorted(tmpD.items(), key=lambda kv: kv[1], reverse=True))
    log(
        "Using these filtered loci, the calculated gene model source weights to use as tiebreakers:\n{}".format(
            json.dumps(order)
        )
    )

    consensus = {}
    counter = 1
    if debug is True:
        locus_bed = zopen(out + ".loci.bed", mode="w")
    else:
        locus_bed = open(os.devnull, "w")
    split_stats = {}

    try:
        # Prepare locus arguments for parallel processing
        locus_args = []
        locus_info = []

        for contig, obj in data.items():
            for strand in ["+", "-"]:
                for locus in obj[strand]:
                    name = "locus_{}".format(counter)
                    counter += 1
                    locus_info.append((name, contig, strand, locus))
                    locus_args.append(
                        (
                            name,
                            contig,
                            strand,
                            locus,
                            debug,
                            WEIGHTS,
                            order,
                            min_exon,
                            min_intron,
                            max_intron,
                            max_exon,
                            evidence_derived_models,
                        )
                    )

        # Process loci in parallel if num_processes is specified
        if num_processes is not None and num_processes > 1:
            log(f"Processing {len(locus_args)} loci using {num_processes} processes")
            with multiprocessing.Pool(processes=num_processes) as pool:
                results = pool.starmap(best_model_default, locus_args)
        else:
            results = [best_model_default(*args) for args in locus_args]

        # Process results, build locus map file
        locusMap = OrderedDict()
        for i, keepers in enumerate(results):
            name, contig, strand, locus = locus_info[i]
            locusMap[name] = {
                "contig": contig,
                "strand": strand,
                "input_models": locus,
                "consensus_models": [],
            }

            if not keepers:
                continue

            if len(keepers) not in split_stats:
                split_stats[len(keepers)] = 1
            else:
                split_stats[len(keepers)] += 1

            locus_bed.write(
                f"{contig}\t{locus['locus'][0]}\t{locus['locus'][1]}\t{name};n_genes={len(keepers)}\t0\t{strand}\n"
            )
            if contig not in consensus:
                consensus[contig] = {}
            for keep in keepers:
                if keep[0] not in consensus[contig]:
                    consensus[contig][keep[0]] = {
                        "strand": strand,
                        "locus": name,
                        "codon_start": keep[1]["codon_start"],
                        "coords": keep[1]["coords"],
                        "score": keep[1]["score"],
                        "source": keep[1]["source"],
                    }
                    if "full_location" in keep[1]:
                        consensus[contig][keep[0]]["full_location"] = keep[1]["full_location"]
                    if "5UTR" in keep[1]:
                        consensus[contig][keep[0]]["5UTR"] = keep[1]["5UTR"]
                    if "3UTR" in keep[1]:
                        consensus[contig][keep[0]]["3UTR"] = keep[1]["3UTR"]
    finally:
        locus_bed.close()

    # check for minimum score (honor minscore=0 explicitly)
    if minscore is False or minscore is None:
        score_threshold = auto_score_threshold(WEIGHTS, order)
    else:
        score_threshold = int(minscore)
    log("Setting minimum gene model score to {}".format(score_threshold))

    # Build opposite-strand InterLap trees ONLY from models passing score_threshold
    passing = []
    plus_batches = defaultdict(list)
    minus_batches = defaultdict(list)
    for c, o in consensus.items():
        for m, v in o.items():
            if v["score"] <= score_threshold:
                continue
            coords = safe_extract_coordinates(v["coords"])
            if coords is None:
                continue
            min_coord, max_coord = coords
            passing.append((c, m, v, min_coord, max_coord))
            entry = (min_coord, max_coord, m, v["score"])
            if v["strand"] == "+":
                plus_batches[c].append(entry)
            elif v["strand"] == "-":
                minus_batches[c].append(entry)

    plus_consensus = defaultdict(interlap.InterLap)
    minus_consensus = defaultdict(interlap.InterLap)
    for c, entries in plus_batches.items():
        plus_consensus[c].update(entries)
    for c, entries in minus_batches.items():
        minus_consensus[c].update(entries)

    sources = {}
    filtered = {}
    total = 0
    for c, m, v, min_coord, max_coord in passing:
        if v["strand"] == "+":
            hits = list(minus_consensus[c].find((min_coord, max_coord)))
        elif v["strand"] == "-":
            hits = list(plus_consensus[c].find((min_coord, max_coord)))
        else:
            hits = []
        if hits:
            my_span = max_coord - min_coord
            killed = False
            for h in hits:
                if contained((min_coord, max_coord), (h[0], h[1])):
                    h_score = h[3]
                    h_span = h[1] - h[0]
                    if h_score > v["score"] or (h_score == v["score"] and h_span > my_span):
                        killed = True
                        break
            if killed:
                continue
        total += 1
        c_source = v["source"]
        sources[c_source] = sources.get(c_source, 0) + 1
        v["contig"] = c
        v["name"] = m
        if "full_location" in v and v["full_location"] is not None:
            v["location"] = v["full_location"]
        else:
            v["location"] = min_coord, max_coord
        v["cds_location"] = min_coord, max_coord

        # Preserve UTR information from isoform 0 only (do not flatten across isoforms)
        if "5UTR" in v and v["5UTR"]:
            utr5 = v["5UTR"][0] if isinstance(v["5UTR"][0], list) else v["5UTR"]
            if utr5:
                v["five_prime_utr"] = list(utr5)
                v["has_utrs"] = True
        if "3UTR" in v and v["3UTR"]:
            utr3 = v["3UTR"][0] if isinstance(v["3UTR"][0], list) else v["3UTR"]
            if utr3:
                v["three_prime_utr"] = list(utr3)
                v["has_utrs"] = True

        filtered[m] = v
        locusMap[v["locus"]]["consensus_models"].append(v)

    # Only write locusMap JSON when debug=True
    if debug is True:
        locusMapOut = out + ".loci.json"
        with open(locusMapOut, "w") as fh:
            json.dump(locusMap, fh, indent=2)

    # now we can filter models in repeat regions
    if repeats:
        final, dropped_n = filter_models_repeats(
            fasta, repeats, filtered, filter_threshold=repeat_overlap, log=log
        )
        log("{} gene models were dropped due to repeat overlap".format(dropped_n))
    else:
        final = filtered

    log(
        "{} consensus gene models derived from these sources:\n{}".format(
            len(final),
            json.dumps(sorted(sources.items(), key=lambda x: x[1], reverse=True)),
        )
    )
    # check if utr mode is enabled
    if utrs and transcripts:
        log("Extending gene models with UTRs based on transcript evidence")
        final = extend_utrs(
            final,
            parsed_transcripts,
            fasta,
            min_utr_length=min_utr_length,
            max_utr_length=max_utr_length,
            log=log,
        )
    else:
        log("UTR extension not enabled, using CDS-only gene models")
        # Copy coords to cds for consistency
        for model_id, model in final.items():
            if "coords" in model:
                model["cds"] = model["coords"].copy()

    # finally we can write to GFF3 format
    gff_writer(final, out)
    log("GFFtk consensus is finished: {}".format(out))
    return final


def check_intron_compatibility(model_coords, transcript_coords, strand):
    """
    Check if transcript has compatible intron/exon boundaries with the gene model.

    Parameters:
    -----------
    model_coords : list
        List of (start, end) tuples for the gene model exons
    transcript_coords : list
        List of (start, end) tuples for the transcript alignment
    strand : str
        Strand of the gene model ('+' or '-')

    Returns:
    --------
    bool
        True if the transcript has compatible intron/exon boundaries, False otherwise
    """
    tolerance = 5
    # Extract intron coordinates from model
    model_introns = []
    sorted_model = sorted(model_coords, key=lambda x: x[0])
    for i in range(len(sorted_model) - 1):
        model_introns.append((sorted_model[i][1], sorted_model[i + 1][0]))

    # Extract intron coordinates from transcript
    transcript_introns = []
    sorted_transcript = sorted(transcript_coords, key=lambda x: x[0])
    for i in range(len(sorted_transcript) - 1):
        transcript_introns.append((sorted_transcript[i][1], sorted_transcript[i + 1][0]))

    # Reject transcripts with an intron that strictly splits a model CDS exon
    for t_intron in transcript_introns:
        for m_exon in sorted_model:
            if m_exon[0] < t_intron[0] and t_intron[1] < m_exon[1]:
                return False

    # If model has no introns, UTR-only transcript introns are compatible
    if not model_introns:
        return True

    # If transcript has no introns but model does, it's not compatible
    if not transcript_introns:
        return False

    # Reject transcripts that retain any model intron (exon strictly spans model intron)
    for t_exon in sorted_transcript:
        for m_intron in model_introns:
            if t_exon[0] < m_intron[0] - tolerance and t_exon[1] > m_intron[1] + tolerance:
                return False

    # Overlapping introns must agree within tolerance
    for t_intron in transcript_introns:
        for m_intron in model_introns:
            if t_intron[0] <= m_intron[1] and t_intron[1] >= m_intron[0]:
                if (
                    abs(t_intron[0] - m_intron[0]) > tolerance
                    or abs(t_intron[1] - m_intron[1]) > tolerance
                ):
                    return False

    return True


def select_best_utrs(utr_exons_list, strand, min_length=10, max_length=2000):
    """
    Select the best UTR exons from multiple transcript evidence.

    This function implements several strategies for selecting the most representative
    UTR structure from multiple transcript alignments.

    Parameters:
    -----------
    utr_exons_list : list
        List of lists, where each inner list contains UTR exon tuples (start, end)
    strand : str
        Strand of the gene model ('+' or '-')
    min_length : int, optional
        Minimum total length for a UTR to be considered (default: 10)
    max_length : int, optional
        Maximum total length for a UTR to be considered (default: 2000)

    Returns:
    --------
    tuple
        (best_utrs, method_used)
        - best_utrs: List of (start, end) tuples representing the best UTR exons
        - method_used: String describing the method used to select the UTRs
    """
    if not utr_exons_list:
        return None, "none"

    # Filter UTRs by length constraints
    filtered_utrs = []
    for utrs in utr_exons_list:
        total_length = sum(exon[1] - exon[0] + 1 for exon in utrs)
        if min_length <= total_length <= max_length:
            filtered_utrs.append(utrs)

    if not filtered_utrs:
        return None, "none"

    # If only one transcript has UTRs, use it
    if len(filtered_utrs) == 1:
        return sorted(filtered_utrs[0]), "single_transcript"

    # Calculate various metrics for each UTR set
    utr_metrics = []
    for i, utrs in enumerate(filtered_utrs):
        total_length = sum(exon[1] - exon[0] + 1 for exon in utrs)
        num_exons = len(utrs)
        utr_metrics.append(
            {
                "index": i,
                "utrs": utrs,
                "total_length": total_length,
                "num_exons": num_exons,
            }
        )

    # STRATEGY 1: Median length UTR
    # Sort by total length and take the median
    sorted_by_length = sorted(utr_metrics, key=lambda x: x["total_length"])
    median_idx = len(sorted_by_length) // 2
    median_utrs = sorted_by_length[median_idx]["utrs"]

    # STRATEGY 2: Most common exon count
    # Find the most common number of exons
    exon_counts = {}
    for metric in utr_metrics:
        count = metric["num_exons"]
        if count not in exon_counts:
            exon_counts[count] = 1
        else:
            exon_counts[count] += 1

    most_common_count = max(exon_counts.items(), key=lambda x: x[1])[0]

    # Filter UTRs with the most common exon count
    common_exon_utrs = [m["utrs"] for m in utr_metrics if m["num_exons"] == most_common_count]

    # If multiple UTRs have the most common exon count, take the median length one
    if len(common_exon_utrs) > 1:
        common_exon_utrs_sorted = sorted(
            common_exon_utrs,
            key=lambda utrs: sum(exon[1] - exon[0] + 1 for exon in utrs),
        )
        median_length_idx = len(common_exon_utrs_sorted) // 2
        common_exon_median_utrs = common_exon_utrs_sorted[median_length_idx]
    else:
        common_exon_median_utrs = common_exon_utrs[0]

    # STRATEGY 3: Consensus UTR structure
    # This is more complex - we try to find consensus exon boundaries
    # First, identify all unique exon boundaries
    all_starts = []
    all_ends = []
    for utrs in filtered_utrs:
        for exon in utrs:
            all_starts.append(exon[0])
            all_ends.append(exon[1])

    # Find consensus boundaries (those that appear in multiple transcripts)
    start_counts = {}
    end_counts = {}
    for start in all_starts:
        if start not in start_counts:
            start_counts[start] = 1
        else:
            start_counts[start] += 1

    for end in all_ends:
        if end not in end_counts:
            end_counts[end] = 1
        else:
            end_counts[end] += 1

    # Consider a boundary consensus if it appears in at least 1/3 of transcripts
    min_count = max(1, len(filtered_utrs) // 3)
    consensus_starts = [start for start, count in start_counts.items() if count >= min_count]
    consensus_ends = [end for end, count in end_counts.items() if count >= min_count]

    # Create consensus exons from consensus boundaries
    consensus_exons = []
    if strand == "+":
        # Sort boundaries
        consensus_starts.sort()
        consensus_ends.sort()

        # Match starts with ends to form exons
        for i, start in enumerate(consensus_starts):
            # Find the closest end that is after this start
            valid_ends = [end for end in consensus_ends if end > start]
            if valid_ends:
                closest_end = min(valid_ends)
                consensus_exons.append((start, closest_end))
    else:  # strand == '-'
        # For minus strand, we want to match from the end backwards
        consensus_starts.sort(reverse=True)
        consensus_ends.sort(reverse=True)

        # Match ends with starts to form exons
        for i, end in enumerate(consensus_ends):
            # Find the closest start that is before this end
            valid_starts = [start for start in consensus_starts if start < end]
            if valid_starts:
                closest_start = max(valid_starts)
                consensus_exons.append((closest_start, end))

    # Check if consensus approach yielded valid exons
    if consensus_exons:
        # Sort and remove overlaps
        consensus_exons.sort(key=lambda x: x[0])
        non_overlapping = [consensus_exons[0]]
        for exon in consensus_exons[1:]:
            if exon[0] > non_overlapping[-1][1]:
                non_overlapping.append(exon)

        # Check length constraints
        total_consensus_length = sum(exon[1] - exon[0] + 1 for exon in non_overlapping)
        if min_length <= total_consensus_length <= max_length:
            return non_overlapping, "consensus"

    # Choose the best strategy based on available data (strictly honoring length constraints)
    if max(exon_counts.values()) > len(filtered_utrs) // 2:
        return sorted(common_exon_median_utrs), "common_exon_count"

    # Otherwise, use the median length UTR
    return sorted(median_utrs), "median_length"


def extend_utrs(
    consensus_models,
    transcripts,
    genome_fasta,
    min_utr_length=10,
    max_utr_length=2000,
    log=sys.stderr.write,
):
    """
    Extend consensus gene models with UTRs based on transcript evidence.

    This function examines transcript alignments that match consensus gene models
    and extends the models with 5' and 3' UTRs if supported by the evidence.
    Only transcripts with compatible intron/exon boundaries are considered.
    Properly handles spliced UTRs (UTRs containing introns).

    UTR extension is limited to avoid overlapping with neighboring genes on the same strand.

    Parameters:
    -----------
    consensus_models : dict
        Dictionary of consensus gene models
    transcripts : dict
        Dictionary of transcript alignments
    genome_fasta : str
        Path to the genome FASTA file
    min_utr_length : int, optional
        Minimum length for a UTR to be added (default: 10)
    max_utr_length : int, optional
        Maximum length for a UTR extension (default: 2000)
    log : callable, optional
        Function to use for logging (default: sys.stderr.write)

    Returns:
    --------
    dict
        Dictionary of consensus gene models with UTRs added where supported
    """

    # Track statistics
    models_with_5utr = 0
    models_with_3utr = 0
    total_transcripts = 0
    compatible_transcripts = 0
    utr_methods_used = defaultdict(int)

    # Build gene boundary index to prevent overlapping UTR extensions
    gene_boundaries = defaultdict(
        lambda: defaultdict(list)
    )  # {contig: {strand: [(start, end, gene_id)]}}
    for gene_id, model in consensus_models.items():
        if "location" in model and "strand" in model and "contig" in model:
            contig = model["contig"]
            strand = model["strand"]
            start, end = model["location"]
            gene_boundaries[contig][strand].append((start, end, gene_id))

    # Sort gene boundaries by position for efficient neighbor lookup
    for contig in gene_boundaries:
        for strand in gene_boundaries[contig]:
            gene_boundaries[contig][strand].sort(key=lambda x: x[0])

    def get_neighbor_boundaries(contig, strand, gene_id, current_start, current_end):
        """Get the boundaries of neighboring genes to limit UTR extension."""
        if contig not in gene_boundaries or strand not in gene_boundaries[contig]:
            return None, None

        genes_on_strand = gene_boundaries[contig][strand]
        upstream_boundary = None
        downstream_boundary = None

        for start, end, gid in genes_on_strand:
            if gid == gene_id:
                continue  # Skip the current gene

            # For plus strand: upstream is before gene start, downstream is after gene end
            # For minus strand: upstream is after gene end, downstream is before gene start
            if strand == "+":
                if end < current_start:  # Gene is upstream
                    upstream_boundary = max(upstream_boundary or 0, end)
                elif start > current_end:  # Gene is downstream
                    downstream_boundary = min(downstream_boundary or float("inf"), start)
            else:  # minus strand
                if start > current_end:  # Gene is upstream (in transcriptional direction)
                    upstream_boundary = min(upstream_boundary or float("inf"), start)
                elif end < current_start:  # Gene is downstream (in transcriptional direction)
                    downstream_boundary = max(downstream_boundary or 0, end)

        return upstream_boundary, downstream_boundary

    # Build separate InterLap objects for plus and minus strand transcripts by contig (bulk update)
    plus_batches = defaultdict(list)
    minus_batches = defaultdict(list)
    for t_id, t in transcripts.items():
        if not t.get("coords"):
            continue
        contig = t["contig"]
        strand = t["strand"]
        t_min = min(x[0] for x in t["coords"])
        t_max = max(x[1] for x in t["coords"])
        entry = (t_min, t_max, t_id, t["coords"])
        if strand == "+":
            plus_batches[contig].append(entry)
        elif strand == "-":
            minus_batches[contig].append(entry)
        else:
            plus_batches[contig].append(entry)
            minus_batches[contig].append(entry)

    plus_transcript_interlap = defaultdict(interlap.InterLap)
    minus_transcript_interlap = defaultdict(interlap.InterLap)
    for contig, entries in plus_batches.items():
        plus_transcript_interlap[contig].update(entries)
    for contig, entries in minus_batches.items():
        minus_transcript_interlap[contig].update(entries)

    # Process each consensus model
    for model_id, model in list(consensus_models.items()):
        if "coords" not in model:
            continue

        # Get model coordinates and strand
        coords = model["coords"]
        strand = model["strand"]
        contig = model["contig"]

        # First, copy the original CDS coordinates
        model["cds"] = coords.copy()

        # Check if the model already has UTRs - if so, skip UTR extension
        if "five_prime_utr" in model or "three_prime_utr" in model:
            continue

        # Skip if no transcripts for this contig
        if contig not in plus_transcript_interlap and contig not in minus_transcript_interlap:
            continue

        # Get gene model boundaries
        g_min = min([x[0] for x in coords])
        g_max = max([x[1] for x in coords])

        # Use the appropriate InterLap object based on strand
        transcript_interlap = (
            plus_transcript_interlap[contig] if strand == "+" else minus_transcript_interlap[contig]
        )

        # Use InterLap to find overlapping transcripts on the same strand
        overlapping_transcripts = list(transcript_interlap.find((g_min, g_max)))
        total_transcripts += len(overlapping_transcripts)

        # Find transcript alignments that are compatible with this model
        matching_transcripts = []

        for _, _, t_id, t_coords in overlapping_transcripts:
            # Check if transcript has compatible intron/exon boundaries
            if check_intron_compatibility(coords, t_coords, strand):
                compatible_transcripts += 1

                # Calculate overlap score to ensure good match
                overlap_score = score_evidence(coords, t_coords)
                if overlap_score > 5:  # Only use transcripts with good overlap
                    matching_transcripts.append((t_id, t_coords))

        if not matching_transcripts:
            continue

        # Sort coordinates for consistent processing
        sorted_coords = sorted(coords, key=lambda x: x[0])

        # Get CDS boundaries (first and last exon)
        model_start = sorted_coords[0][0]
        model_end = sorted_coords[-1][1]

        # Initialize UTR lists
        five_prime_utrs = []
        three_prime_utrs = []

        # Process each matching transcript to find UTR exons
        for _, t_coords in matching_transcripts:
            t_coords_sorted = sorted(t_coords, key=lambda x: x[0])

            if strand == "+":
                # Find 5' UTR exons (before first CDS exon)
                five_prime_exons = []
                for exon in t_coords_sorted:
                    # Exon is entirely before the first CDS exon
                    if exon[1] < model_start:
                        # Check distance limit - don't extend 5' UTR too far upstream
                        # Also check for large gaps that suggest this is a different gene
                        gap_to_cds = model_start - exon[1]
                        if gap_to_cds <= max_utr_length and gap_to_cds <= 500:  # Max 500bp gap
                            five_prime_exons.append(exon)
                    # Exon overlaps with first CDS exon - partial UTR
                    elif exon[0] < model_start and exon[1] >= model_start:
                        # Check distance limit for the UTR portion
                        if model_start - exon[0] <= max_utr_length:
                            five_prime_exons.append((exon[0], model_start - 1))

                # Find 3' UTR exons (after last CDS exon)
                three_prime_exons = []
                for exon in t_coords_sorted:
                    # Exon is entirely after the last CDS exon
                    if exon[0] > model_end:
                        # Check distance limit - don't extend 3' UTR too far downstream
                        # Also check for large gaps that suggest this is a different gene
                        gap_to_cds = exon[0] - model_end
                        if gap_to_cds <= max_utr_length and gap_to_cds <= 500:  # Max 500bp gap
                            three_prime_exons.append(exon)
                    # Exon overlaps with last CDS exon - partial UTR
                    elif exon[0] <= model_end and exon[1] > model_end:
                        # Check distance limit for the UTR portion
                        if exon[1] - model_end <= max_utr_length:
                            three_prime_exons.append((model_end + 1, exon[1]))

                # Add to UTR collections if found
                if five_prime_exons:
                    five_prime_utrs.append(five_prime_exons)
                if three_prime_exons:
                    three_prime_utrs.append(three_prime_exons)
            else:
                # For minus strand, the logic is reversed
                # Find 3' UTR exons (before first CDS exon in genomic coordinates)
                three_prime_exons = []
                for exon in t_coords_sorted:
                    # Exon is entirely before the first CDS exon
                    if exon[1] < model_start:
                        # Check distance limit - don't extend 3' UTR too far upstream
                        # Also check for large gaps that suggest this is a different gene
                        gap_to_cds = model_start - exon[1]
                        if gap_to_cds <= max_utr_length and gap_to_cds <= 500:  # Max 500bp gap
                            three_prime_exons.append(exon)
                    # Exon overlaps with first CDS exon - partial UTR
                    elif exon[0] < model_start and exon[1] >= model_start:
                        # Check distance limit for the UTR portion
                        if model_start - exon[0] <= max_utr_length:
                            three_prime_exons.append((exon[0], model_start - 1))

                # Find 5' UTR exons (after last CDS exon in genomic coordinates)
                five_prime_exons = []
                for exon in t_coords_sorted:
                    # Exon is entirely after the last CDS exon
                    if exon[0] > model_end:
                        # Check distance limit - don't extend 5' UTR too far downstream
                        # Also check for large gaps that suggest this is a different gene
                        gap_to_cds = exon[0] - model_end
                        if gap_to_cds <= max_utr_length and gap_to_cds <= 500:  # Max 500bp gap
                            five_prime_exons.append(exon)
                    # Exon overlaps with last CDS exon - partial UTR
                    elif exon[0] <= model_end and exon[1] > model_end:
                        # Check distance limit for the UTR portion
                        if exon[1] - model_end <= max_utr_length:
                            five_prime_exons.append((model_end + 1, exon[1]))

                # Add to UTR collections if found
                if five_prime_exons:
                    five_prime_utrs.append(five_prime_exons)
                if three_prime_exons:
                    three_prime_utrs.append(three_prime_exons)

        # Flag to track if UTRs were added
        has_utrs = False

        # Compute neighbor boundaries once using original gene coordinates
        orig_start, orig_end = model["location"]
        upstream_boundary, downstream_boundary = get_neighbor_boundaries(
            contig, strand, model_id, orig_start, orig_end
        )

        # Create a copy of the original coords to modify
        merged_coords = list(coords)
        sorted_cds = sorted(coords, key=lambda x: x[0])

        # Process 5' UTRs if any exist
        if five_prime_utrs:
            best_five_prime_utrs, method_used = select_best_utrs(
                five_prime_utrs,
                strand,
                min_length=min_utr_length,
                max_length=max_utr_length,
            )

            utr_methods_used[f"5prime_{method_used}"] += 1

            if best_five_prime_utrs:
                if strand == "+" and upstream_boundary is not None:
                    best_five_prime_utrs = _clip_utr_exons(
                        best_five_prime_utrs, min_bound=upstream_boundary + 2
                    )
                elif strand == "-" and upstream_boundary is not None:
                    best_five_prime_utrs = _clip_utr_exons(
                        best_five_prime_utrs, max_bound=upstream_boundary - 2
                    )
                total_5 = sum(e[1] - e[0] + 1 for e in best_five_prime_utrs)
                if best_five_prime_utrs and total_5 >= min_utr_length:
                    has_utrs = True
                    model["five_prime_utr"] = best_five_prime_utrs
                    sorted_utrs = sorted(best_five_prime_utrs, key=lambda x: x[0])
                    if strand == "+":
                        if sorted_utrs[-1][1] + 1 == sorted_cds[0][0]:
                            target_start = sorted_cds[0][0]
                            for i, exon in enumerate(merged_coords):
                                if exon[0] == target_start:
                                    merged_coords[i] = (sorted_utrs[-1][0], exon[1])
                                    break
                            else:
                                merged_coords.append(sorted_utrs[-1])
                            merged_coords.extend(sorted_utrs[:-1])
                        else:
                            merged_coords.extend(sorted_utrs)
                    else:
                        if sorted_cds[-1][1] + 1 == sorted_utrs[0][0]:
                            target_end = sorted_cds[-1][1]
                            for i, exon in enumerate(merged_coords):
                                if exon[1] == target_end:
                                    merged_coords[i] = (exon[0], sorted_utrs[0][1])
                                    break
                            else:
                                merged_coords.append(sorted_utrs[0])
                            merged_coords.extend(sorted_utrs[1:])
                        else:
                            merged_coords.extend(sorted_utrs)
                    models_with_5utr += 1

        # Process 3' UTRs if any exist
        if three_prime_utrs:
            best_three_prime_utrs, method_used = select_best_utrs(
                three_prime_utrs,
                strand,
                min_length=min_utr_length,
                max_length=max_utr_length,
            )

            utr_methods_used[f"3prime_{method_used}"] += 1

            if best_three_prime_utrs:
                if strand == "+" and downstream_boundary is not None:
                    best_three_prime_utrs = _clip_utr_exons(
                        best_three_prime_utrs, max_bound=downstream_boundary - 2
                    )
                elif strand == "-" and downstream_boundary is not None:
                    best_three_prime_utrs = _clip_utr_exons(
                        best_three_prime_utrs, min_bound=downstream_boundary + 2
                    )
                total_3 = sum(e[1] - e[0] + 1 for e in best_three_prime_utrs)
                if best_three_prime_utrs and total_3 >= min_utr_length:
                    has_utrs = True
                    model["three_prime_utr"] = best_three_prime_utrs
                    sorted_utrs = sorted(best_three_prime_utrs, key=lambda x: x[0])
                    if strand == "+":
                        if sorted_cds[-1][1] + 1 == sorted_utrs[0][0]:
                            target_end = sorted_cds[-1][1]
                            for i, exon in enumerate(merged_coords):
                                if exon[1] == target_end:
                                    merged_coords[i] = (exon[0], sorted_utrs[0][1])
                                    break
                            else:
                                merged_coords.append(sorted_utrs[0])
                            merged_coords.extend(sorted_utrs[1:])
                        else:
                            merged_coords.extend(sorted_utrs)
                    else:
                        if sorted_utrs[-1][1] + 1 == sorted_cds[0][0]:
                            target_start = sorted_cds[0][0]
                            for i, exon in enumerate(merged_coords):
                                if exon[0] == target_start:
                                    merged_coords[i] = (sorted_utrs[-1][0], exon[1])
                                    break
                            else:
                                merged_coords.append(sorted_utrs[-1])
                            merged_coords.extend(sorted_utrs[:-1])
                        else:
                            merged_coords.extend(sorted_utrs)
                    models_with_3utr += 1

        # Update gene location to include all UTRs
        if has_utrs:
            all_coords = list(coords)
            if "five_prime_utr" in model:
                all_coords.extend(model["five_prime_utr"])
            if "three_prime_utr" in model:
                all_coords.extend(model["three_prime_utr"])

            final_start = min(coord[0] for coord in all_coords)
            final_end = max(coord[1] for coord in all_coords)

            model["location"] = (final_start, final_end)
            model["has_utrs"] = True
            model["coords"] = sorted(merged_coords, key=lambda x: x[0])

        consensus_models[model_id] = model

        if has_utrs and "location" in model:
            new_start, new_end = model["location"]
            if contig in gene_boundaries and strand in gene_boundaries[contig]:
                for i, (start, end, gid) in enumerate(gene_boundaries[contig][strand]):
                    if gid == model_id:
                        gene_boundaries[contig][strand][i] = (new_start, new_end, gid)
                        break

    log(
        f"Found {total_transcripts} overlapping transcripts, {compatible_transcripts} with compatible intron/exon boundaries"
    )
    log(
        f"Added 5' UTRs to {models_with_5utr} gene models and 3' UTRs to {models_with_3utr} gene models"
    )

    # Log the methods used for UTR selection
    if utr_methods_used:
        utr_methods = {}
        for method, count in sorted(utr_methods_used.items(), key=lambda x: x[1], reverse=True):
            if "none" in method:
                continue
            utr_methods[method] = count
        log(f"UTR selection methods used:\n{json.dumps(utr_methods, indent=2)}")

    return consensus_models


def filter_models_repeats(fasta, repeats, gene_models, filter_threshold=90, log=False):
    """
    Filter gene models based on their overlap with repeat regions.

    This function filters out gene models that have a significant overlap with repeat regions.
    It builds an interlap object from the repeat file (GFF3 or BED) and calculates the
    percentage of each gene model that overlaps with repeats. Gene models with overlap
    percentage greater than the filter threshold are removed.

    Parameters:
    -----------
    fasta : str
        Path to the genome FASTA file
    repeats : str
        Path to the repeats GFF3 or BED file
    gene_models : dict
        Dictionary of gene models to filter
    filter_threshold : int, optional
        Maximum percentage of gene model that can overlap with repeats (default: 90)
    log : callable or bool, optional
        Function to use for logging, or False to disable logging (default: False)

    Returns:
    --------
    tuple
        A tuple containing:
        - filtered: Dictionary of filtered gene models
        - dropped: Number of gene models that were filtered out
    """
    dropped = 0
    # return fasta length for stats generation
    seq_length = fasta_length(fasta)
    # build interlap object with repeats
    repeat_length = 0
    repeat_inter = defaultdict(interlap.InterLap)
    if os.path.isfile(repeats):
        if repeats.endswith((".bed", ".bed.gz")):
            repeat_inter, repeat_length = bed2interlap(repeats, inter=repeat_inter)
        else:
            repeat_inter, repeat_length = gff2interlap(repeats, fasta, inter=repeat_inter)
    pct_repeats = repeat_length / float(seq_length) if seq_length > 0 else 0.0
    if log:
        log(
            "Loaded repeats representing {:.2%} of the genome and filtering out loci that are > {}% overlap with repeats".format(
                pct_repeats, filter_threshold
            )
        )
    filtered = {}
    for k, v in gene_models.items():
        g_start, g_end = v["location"]
        gene_length = g_end - g_start + 1
        if gene_length <= 0:
            filtered[k] = v
            continue
        hits = list(repeat_inter[v["contig"]].find((g_start, g_end)))
        if hits:
            clipped = [(max(g_start, x[0]), min(g_end, x[1])) for x in hits]
            merged = interlap.reduce([(s, e) for s, e in clipped if s <= e])
            repeat_overlap = sum(e - s + 1 for s, e in merged)
            gene_repeat_overlap = repeat_overlap / gene_length
            if gene_repeat_overlap <= (filter_threshold / 100):
                filtered[k] = v
            else:
                dropped += 1
        else:
            filtered[k] = v
    return filtered, dropped


def fasta_length(fasta):
    """
    Calculate the total length of all sequences in a FASTA file.

    This function reads a FASTA file and sums the lengths of all sequences in the file.
    It can be used to determine the total genome size from a genome FASTA file.

    Parameters:
    -----------
    fasta : str
        Path to the FASTA file

    Returns:
    --------
    int
        Total length of all sequences in the FASTA file
    """
    length = 0
    with zopen(fasta) as infile:
        for title, seq in fastaparser(infile):
            length += len(seq)
    return length


def gff2interlap(infile, fasta, inter=False):
    """Parse a GFF3 file directly (including repeat_region features) into an InterLap dict."""
    if not inter:
        inter = defaultdict(interlap.InterLap)
    batches = defaultdict(list)
    with zopen(infile) as fh:
        for line in fh:
            if isinstance(line, bytes):
                line = line.decode("utf-8")
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) != 9:
                continue
            contig = cols[0]
            try:
                start = int(cols[3])
                end = int(cols[4])
            except ValueError:
                continue
            if start > end:
                start, end = end, start
            batches[contig].append((start, end))
    length = 0
    for contig, coords in batches.items():
        merged = interlap.reduce(coords)
        inter[contig].update(merged)
        length += sum(e - s + 1 for s, e in merged)
    return inter, length


def bed2interlap(bedfile, inter=False):
    """Parse a BED file (skipping headers/comments/blanks) into an InterLap dict."""
    if not inter:
        inter = defaultdict(interlap.InterLap)
    batches = defaultdict(list)
    with zopen(bedfile) as infile:
        for line in infile:
            if isinstance(line, bytes):
                line = line.decode("utf-8")
            line = line.strip()
            if not line or line.startswith(("#", "track", "browser")):
                continue
            cols = line.split("\t")
            if len(cols) < 3:
                continue
            contig = cols[0]
            try:
                start = int(cols[1])
                end = int(cols[2])
            except ValueError:
                continue
            if end > start:
                batches[contig].append((start, end))
    length = 0
    for contig, coords in batches.items():
        merged = interlap.reduce(coords)
        inter[contig].update(merged)
        length += sum(max(0, e - s) for s, e in merged)
    return inter, length


def auto_score_threshold(weights, order, user_weight=6):
    allweights = {}
    for w in order.keys():
        allweights[w] = weights.get(w, 1) * user_weight
    if not allweights:
        return 1 + user_weight
    min_weights = min(allweights.values())
    threshold = 1 + min_weights
    return threshold


def cluster_interlap_original(obj):
    """
    Original cluster_interlap function (before fix) for debugging.
    """
    # use the interlap.reduce function to get clusters
    # then come back through and assign data to the clusters
    all_coords = [(x[0], x[1]) for x in obj]
    bins = interlap.reduce(all_coords)
    results = []
    for b in bins:
        hits = list(obj.find(b))
        if len(hits) > 1:
            results.append(
                {
                    "locus": b,
                    "genes": [x[2:] for x in hits],
                    "proteins": [],
                    "transcripts": [],
                    "repeats": [],
                }
            )
    return results


def cluster_interlap(obj):
    """
    Cluster genomic features using the interlap.reduce function.

    This function takes an interlap object containing genomic features and clusters them
    based on their coordinates. Features that overlap or are adjacent to each other are
    grouped into the same cluster. The function then assigns the original feature data
    to each cluster, ensuring each gene model is only assigned to one locus.

    Parameters:
    -----------
    obj : interlap.InterLap
        Interlap object containing genomic features

    Returns:
    --------
    list
        List of dictionaries, where each dictionary represents a cluster of features
        Each dictionary contains:
        - locus: Tuple of (start, end) coordinates for the cluster
        - genes: List of gene features in the cluster
        - proteins: Empty list for protein evidence (filled later)
        - transcripts: Empty list for transcript evidence (filled later)
        - repeats: Empty list for repeat features (filled later)
    """
    # use the interlap.reduce function to get clusters
    # then come back through and assign data to the clusters
    all_coords = [(x[0], x[1]) for x in obj]
    bins = interlap.reduce(all_coords)

    # Fix for interlap.reduce() bug: merge bins that share genes
    # This handles cases where genes span bin boundaries
    merged_bins = []
    assigned_genes = set()

    for b in bins:
        hits = list(obj.find(b))
        current_genes = set(hit[2] for hit in hits)  # Gene IDs in this bin

        # Check if any genes in this bin are already assigned to a previous bin
        overlapping_genes = current_genes & assigned_genes

        if overlapping_genes:
            # Merge with the last bin that contains overlapping genes
            if merged_bins:
                last_bin = merged_bins[-1]
                # Expand the locus boundaries to include this bin
                new_start = min(last_bin["locus"][0], b[0])
                new_end = max(last_bin["locus"][1], b[1])
                last_bin["locus"] = (new_start, new_end)

                # Add new genes to the existing bin
                for hit in hits:
                    gene_id = hit[2]
                    if gene_id not in assigned_genes:
                        last_bin["genes"].append(hit[2:])
                        assigned_genes.add(gene_id)
            else:
                # This shouldn't happen, but handle it gracefully
                unique_hits = []
                for hit in hits:
                    gene_id = hit[2]
                    if gene_id not in assigned_genes:
                        unique_hits.append(hit)
                        assigned_genes.add(gene_id)

                if unique_hits:
                    merged_bins.append(
                        {
                            "locus": b,
                            "genes": [x[2:] for x in unique_hits],
                            "proteins": [],
                            "transcripts": [],
                            "repeats": [],
                        }
                    )
        else:
            # No overlapping genes, create a new bin
            unique_hits = []
            for hit in hits:
                gene_id = hit[2]
                if gene_id not in assigned_genes:
                    unique_hits.append(hit)
                    assigned_genes.add(gene_id)

            if unique_hits:
                merged_bins.append(
                    {
                        "locus": b,
                        "genes": [x[2:] for x in unique_hits],
                        "proteins": [],
                        "transcripts": [],
                        "repeats": [],
                    }
                )

    return merged_bins


def sub_cluster(obj):
    """
    Split a cluster of gene models into sub-clusters based on source.

    This function analyzes a cluster of gene models to determine if it contains multiple
    models from the same source. If it does, it splits the cluster into sub-clusters,
    where each sub-cluster contains models that are more likely to belong together based
    on their overlap.

    Parameters:
    -----------
    obj : list
        List of gene model tuples, where each tuple contains:
        (name, source, coords, codon_start)

    Returns:
    --------
    list
        List of lists, where each inner list contains gene models that belong to the
        same sub-cluster
    """
    # input will be a list of lists for each locus
    # need to check the source and split into sub clusters if any source > 1
    sources = [x[3] for x in obj]
    s, n = Counter(sources).most_common(1)[0]
    if n == 1:  # then no duplicate sources, return
        return [obj]
    else:  # now we need to split these up
        seeds = []
        queries = []
        for x in obj:
            if x[3] == s:
                seeds.append([x])
            else:
                queries.append(x)
        # now we can assign the queries to seeds
        for y in queries:
            scores = []
            for w in seeds:
                o = get_overlap([y[0], y[1]], [w[0][0], w[0][1]])
                scores.append(o)
            idx = scores.index(max(scores))
            seeds[idx].append(y)
        return seeds


def contained(a, b):
    """
    Check if coordinates in a are completely contained within coordinates in b.

    This function determines if the interval defined by coordinates a is completely
    contained within the interval defined by coordinates b. It handles various edge
    cases and ensures that the coordinates are properly formatted as tuples or lists of integers.

    Parameters:
    -----------
    a : tuple or list
        Tuple or list of (start, end) coordinates to check if contained
    b : tuple or list
        Tuple or list of (start, end) coordinates that might contain a

    Returns:
    --------
    bool
        True if a is completely contained within b, False otherwise
    """
    # check if coords in a are completely contained in b
    try:
        # Ensure a and b are converted to integers
        if isinstance(a, (tuple, list)) and len(a) >= 2:
            a_start = int(a[0])
            a_end = int(a[1])
        else:
            return False

        if isinstance(b, (tuple, list)) and len(b) >= 2:
            b_start = int(b[0])
            b_end = int(b[1])
        else:
            return False

        # Check if a is contained in b
        # a is contained in b if a_start >= b_start and a_end <= b_end
        # but not if they are identical
        if a_start >= b_start and a_end <= b_end and not (a_start == b_start and a_end == b_end):
            return True
    except (ValueError, TypeError):
        # If conversion fails, return False
        return False

    return False


def get_overlap(a, b):
    """
    Calculate the overlap between two genomic intervals.

    This function calculates the number of base pairs that overlap between two genomic
    intervals. If the intervals do not overlap, it returns 0.

    Parameters:
    -----------
    a : tuple or list
        Tuple or list of (start, end) coordinates for the first interval
    b : tuple or list
        Tuple or list of (start, end) coordinates for the second interval

    Returns:
    --------
    int
        Number of base pairs that overlap between the two intervals, or 0 if they don't overlap
    """
    return max(0, min(a[1], b[1]) - max(a[0], b[0]))


def get_loci(annot_dict):
    """
    Organize gene models into loci based on genomic coordinates and strand.

    This function takes a dictionary of gene models and organizes them into loci based on
    their genomic coordinates and strand. It creates interlap objects for efficient overlap
    queries and clusters overlapping gene models into loci. It also filters out pseudogenes
    and gene models with multiple stop codons.

    Parameters:
    -----------
    annot_dict : dict
        Dictionary of gene models, where keys are gene IDs and values are dictionaries
        containing gene model information (contig, location, strand, source, CDS, etc.)

    Returns:
    --------
    tuple
        A tuple containing:
        - loci: Hierarchical dictionary of loci organized by contig and strand
          {contig: {"+": [locus1, locus2, ...], "-": [locus1, locus2, ...]}}
        - n_loci: Total number of loci
        - pseudo: List of pseudogenes that were filtered out
    """
    # input is annotation dictionary
    plus_inter = defaultdict(interlap.InterLap)
    minus_inter = defaultdict(interlap.InterLap)
    contigs = []
    pseudo = []
    for gene, info in annot_dict.items():
        if info["contig"] not in contigs:
            contigs.append(info["contig"])
        if info["pseudo"] is True:
            pseudo.append((gene, info))
            continue
        if (
            not info.get("protein")
            or info["protein"][0] is None
            or not info.get("CDS")
            or not info["CDS"][0]
        ):
            continue
        if info["protein"][0].count("*") > 1:
            pseudo.append((gene, info))
            continue
        if info["strand"] == "+":
            plus_inter[info["contig"]].add(
                [
                    info["location"][0],
                    info["location"][1],
                    gene,
                    info["source"],
                    info["CDS"],
                    info["codon_start"][0],
                    info["location"],  # Add full gene location (includes UTRs)
                    info.get("5UTR", []),  # Add 5' UTR information
                    info.get("3UTR", []),  # Add 3' UTR information
                ]
            )
        else:
            minus_inter[info["contig"]].add(
                [
                    info["location"][0],
                    info["location"][1],
                    gene,
                    info["source"],
                    info["CDS"],
                    info["codon_start"][0],
                    info["location"],  # Add full gene location (includes UTRs)
                    info.get("5UTR", []),  # Add 5' UTR information
                    info.get("3UTR", []),  # Add 3' UTR information
                ]
            )
    loci = {}
    n_loci = 0
    for chr in contigs:
        plus_bins = {}
        minus_bins = {}
        if chr in plus_inter:
            plus_bins = cluster_interlap(plus_inter[chr])
        n_loci += len(plus_bins)
        if chr in minus_inter:
            minus_bins = cluster_interlap(minus_inter[chr])
        n_loci += len(minus_bins)
        loci[chr] = {"+": plus_bins, "-": minus_bins}
    return loci, n_loci, pseudo


def gffevidence2dict(file, Evi):
    """Parse evidence alignments from a GFF3 file into a dictionary."""
    file_slug = str(uuid.uuid4())[:8]
    file_id_map = {}  # maps raw ID in this file -> key in Evi (disambiguates cross-file collisions)
    with zopen(file, mode="r") as infile:
        for line in infile:
            if isinstance(line, bytes):
                line = line.decode("utf-8")
            if line.startswith("##FASTA"):
                break
            if line.startswith("\n") or line.startswith("\r\n") or line.startswith("#"):
                continue
            line = line.rstrip("\r\n")
            if not line:
                continue
            cols = line.split("\t")
            if len(cols) != 9:
                continue
            contig, source, feature, start, end, score, strand, phase, attributes = cols
            try:
                start = int(start)
                end = int(end)
            except ValueError:
                continue
            fields = {}
            for field in attributes.split(";"):
                if "=" in field:
                    k, v = field.split("=", 1)
                    fields[k.strip()] = v.strip()
            if "ID" not in fields:
                continue
            raw_id = fields["ID"]
            if raw_id in file_id_map:
                evi_id = file_id_map[raw_id]
            else:
                evi_id = f"{raw_id}.{file_slug}" if raw_id in Evi else raw_id
                file_id_map[raw_id] = evi_id
            Target = fields.get("Target", fields.get("target"))
            if evi_id not in Evi:
                Evi[evi_id] = {
                    "target": Target,
                    "type": feature,
                    "source": source,
                    "strand": strand,
                    "phase": [phase],
                    "contig": contig,
                    "coords": [(start, end)],
                    "location": (start, end),
                    "score": [score],
                }
            else:
                if (start, end) not in Evi[evi_id]["coords"]:
                    Evi[evi_id]["coords"].append((start, end))
                    Evi[evi_id]["score"].append(score)
                    Evi[evi_id]["phase"].append(phase)
                    loc = Evi[evi_id]["location"]
                    Evi[evi_id]["location"] = (min(loc[0], start), max(loc[1], end))
    return Evi


def add_evidence(loci, evidence, source="proteins"):
    """Add evidence alignments to loci based on genomic coordinates."""
    plus_batches = defaultdict(list)
    minus_batches = defaultdict(list)
    for k, v in evidence.items():
        entry = (v["location"][0], v["location"][1], k, v["source"], v["coords"])
        strand = v["strand"]
        if strand == "+":
            plus_batches[v["contig"]].append(entry)
        elif strand == "-":
            minus_batches[v["contig"]].append(entry)
        else:
            plus_batches[v["contig"]].append(entry)
            minus_batches[v["contig"]].append(entry)
    plus_inter = defaultdict(interlap.InterLap)
    minus_inter = defaultdict(interlap.InterLap)
    for contig, entries in plus_batches.items():
        plus_inter[contig].update(entries)
    for contig, entries in minus_batches.items():
        minus_inter[contig].update(entries)
    for k, v in loci.items():
        for i, x in enumerate(v["+"]):
            hits = list(plus_inter[k].find(x["locus"]))
            if hits:
                loci[k]["+"][i][source] = [h[2:] for h in hits]
        for z, y in enumerate(v["-"]):
            hits2 = list(minus_inter[k].find(y["locus"]))
            if hits2:
                loci[k]["-"][z][source] = [h[2:] for h in hits2]


def ensure_unique_names(genes):
    """
    Ensure gene model names are unique by appending a UUID slug.

    This function takes a dictionary of gene models and appends a unique identifier
    to each gene model name to ensure there are no name collisions when combining
    gene models from multiple sources.

    Parameters:
    -----------
    genes : dict
        Dictionary of gene models where keys are gene IDs

    Returns:
    --------
    dict
        Dictionary of gene models with unique IDs
    """
    # takes annotation dictionary and appends unique slug
    slug = str(uuid.uuid4())[:8]
    cleaned = {}
    for k, v in genes.items():
        cleaned[f"{k}.{slug}"] = v
    return cleaned


def parse_data(genome, gene, protein, transcript, log=sys.stderr.write, return_transcripts=False):
    """
    Parse input data files and build a locus data structure.

    This function reads gene prediction files, protein alignment files, and transcript
    alignment files, and organizes them into a hierarchical locus data structure. It
    assigns unique identifiers to gene models to avoid name collisions and tracks the
    sources of all predictions and evidence.

    Parameters:
    -----------
    genome : str
        Path to the genome FASTA file
    gene : list
        List of paths to gene prediction GFF3 files
    protein : list
        List of paths to protein alignment GFF3 files
    transcript : list
        List of paths to transcript alignment GFF3 files
    log : callable, optional
        Function to use for logging (default: sys.stderr.write)

    Returns:
    --------
    dict
        Hierarchical dictionary of loci organized by contig and strand
        {contig: {"+": [locus1, locus2, ...], "-": [locus1, locus2, ...]}}
    """
    # parse the input data and build locus data structure
    # all inputs should be lists to support multiple inputs
    Preds = []
    n_models = 0
    sources = {"predictions": set(), "evidence": set()}
    for g in natsorted(gene):
        parsed_genes = gff2dict(os.path.abspath(g), genome)
        cleaned = ensure_unique_names(parsed_genes)
        Preds.append(cleaned)
        n_models += len(cleaned)
        for k, v in cleaned.items():
            sources["predictions"].add(v["source"])
    Proteins = {}
    if protein:
        for p in natsorted(protein):
            Proteins = gffevidence2dict(os.path.abspath(p), Proteins)
            for k, v in Proteins.items():
                sources["evidence"].add(v["source"])
    Transcripts = {}
    if transcript:
        for t in natsorted(transcript):
            Transcripts = gffevidence2dict(os.path.abspath(t), Transcripts)
            for k, v in Transcripts.items():
                sources["evidence"].add(v["source"])
    # merge parsed predictions into single dictionary
    log(f"Merging gene predictions from {len(Preds)} source files\n{sources}")
    Genes = {k: v for d in Preds for k, v in d.items()}
    # now build loci from gene models
    loci, n_loci, pseudo = get_loci(Genes)
    pbs = {}
    for x in pseudo:
        if x[1]["source"] not in pbs:
            pbs[x[1]["source"]] = 1
        else:
            pbs[x[1]["source"]] += 1
    log(
        "Parsed {} gene models into {} loci. Dropped {} genes models that were pseudo [labled as such or internal stop codons]\n{}".format(
            n_models, n_loci, len(pseudo), pbs
        )
    )

    # add some evidence
    if len(Proteins) > 0:
        add_evidence(loci, Proteins, source="proteins")
    if len(Transcripts) > 0:
        add_evidence(loci, Transcripts, source="transcripts")
    if return_transcripts:
        return loci, Transcripts
    return loci


def filter4evidence(data, n_genes=3, n_evidence=2):
    """
    Filter loci to include only those with sufficient gene models and evidence alignments.

    This function filters the loci data structure to include only loci that have at least
    a specified number of gene models and evidence alignments (proteins + transcripts).
    It is used to identify high-confidence loci for calculating source weights.

    Parameters:
    -----------
    data : dict
        Hierarchical dictionary of loci organized by contig and strand
        {contig: {"+": [locus1, locus2, ...], "-": [locus1, locus2, ...]}}
    n_genes : int, optional
        Minimum number of gene models required in a locus (default: 3)
    n_evidence : int, optional
        Minimum number of evidence alignments (proteins + transcripts) required in a locus (default: 2)

    Returns:
    --------
    tuple
        A tuple containing:
        - filt: Filtered dictionary of loci with sufficient gene models and evidence
        - n_filt: Number of loci that passed the filter
    """
    # here I want to return loci with at least n_genes and n_evidences
    filt = {}
    n_filt = 0
    for contig, obj in data.items():
        for strand in ["+", "-"]:
            for m in obj[strand]:
                if len(m["genes"]) >= n_genes:
                    if (len(m["transcripts"]) + len(m["proteins"])) >= n_evidence:
                        n_filt += 1
                        if contig not in filt:
                            if strand == "+":
                                filt[contig] = {"+": [m], "-": []}
                            else:
                                filt[contig] = {"-": [m], "+": []}
                        else:
                            if strand not in filt[contig]:
                                filt[contig][strand] = [m]
                            else:
                                filt[contig][strand].append(m)
    return filt, n_filt


def score_by_evidence(locus, weights=None, derived=None):
    if weights is None:
        weights = {}
    if derived is None:
        derived = []
    """
    Calculate evidence-based scores for gene models in a locus.

    This function evaluates each gene model in a locus by calculating how well it aligns
    with protein and transcript evidence. It assigns scores based on the alignment quality
    and the weights assigned to different gene prediction sources.

    Parameters:
    -----------
    locus : dict
        Dictionary containing gene models and evidence for a single locus
        Required keys: 'genes', 'proteins', 'transcripts'
    weights : dict, optional
        Dictionary mapping gene model sources to weight values (default: {})
    derived : list, optional
        List of sources that are derived from evidence and should not be scored (default: [])

    Returns:
    --------
    dict
        Dictionary mapping gene model names to evidence scores:
        - protein_evidence_score: Sum of protein evidence scores
        - transcript_evidence_score: Sum of transcript evidence scores
    """
    results = {}
    for gene in locus["genes"]:
        score = {"proteins": [], "transcripts": []}
        # Handle different gene tuple formats
        if len(gene) == 4:
            name, source, coords, cstart = gene
        elif len(gene) == 5:
            name, source, coords, cstart, full_location = gene
        elif len(gene) == 7:
            name, source, coords, cstart, full_location, utr_5, utr_3 = gene
        elif len(gene) == 9:
            start, end, name, source, coords, cstart, full_location, utr_5, utr_3 = gene
        else:
            raise ValueError(f"Unexpected gene tuple length: {len(gene)}")
        if source not in derived:
            for s in ["proteins", "transcripts"]:
                for x in locus[s]:
                    q_name, q_source, q_coords = x
                    score[s].append(
                        score_evidence(coords[0], q_coords, weight=weights.get(source, 1)),
                    )
            results[name] = {
                "protein_evidence_score": sum(score["proteins"]),
                "transcript_evidence_score": sum(score["transcripts"]),
            }
        else:
            results[name] = {
                "protein_evidence_score": 0.0,
                "transcript_evidence_score": 0.0,
            }
    return results


def order_sources(locus):
    """
    Calculate evidence-based scores for gene models in a locus for source ranking.

    This function evaluates each gene model in a locus by calculating how well it aligns
    with protein and transcript evidence. Unlike score_by_evidence, this function is used
    specifically for ranking gene prediction sources based on their agreement with evidence.

    Parameters:
    -----------
    locus : dict
        Dictionary containing gene models and evidence for a single locus
        Required keys: 'genes', 'proteins', 'transcripts'

    Returns:
    --------
    dict
        Dictionary mapping gene model names to information:
        - source: Source of the gene model
        - coords: Coordinates of the gene model
        - score: Combined evidence score for the gene model
    """
    results = {}
    if not locus.get("genes"):
        return results
    allcoords = [x[2][0] for x in locus["genes"]]
    if len(set(tuple(i) for i in allcoords)) > 1:
        for gene in locus["genes"]:
            score = {"proteins": [], "transcripts": []}
            # Handle different gene tuple formats
            if len(gene) == 4:
                name, source, coords, cstart = gene
            elif len(gene) == 5:
                name, source, coords, cstart, full_location = gene
            elif len(gene) == 7:
                # Old format with 7 elements
                name, source, coords, cstart, full_location, utr_5, utr_3 = gene
            elif len(gene) == 9:
                # New format with 9 elements (includes UTR information)
                (
                    start,
                    end,
                    name,
                    source,
                    coords,
                    cstart,
                    full_location,
                    utr_5,
                    utr_3,
                ) = gene
            else:
                raise ValueError(f"Unexpected gene tuple length: {len(gene)}")
            for s in ["proteins", "transcripts"]:
                for x in locus[s]:
                    q_name, q_source, q_coords = x
                    score[s].append(score_evidence(coords[0], q_coords, weight=1))
            results[name] = {
                "source": source,
                "coords": coords[0],
                "score": sum(score["proteins"]) + sum(score["transcripts"]),
            }
    else:
        # Handle different gene tuple formats
        first_gene = locus["genes"][0]
        if len(first_gene) == 4:
            name, source, coords, cstart = first_gene
            results = {name: {"source": source, "coords": coords, "score": 0}}
        elif len(first_gene) == 5:
            name, source, coords, cstart, full_location = first_gene
            results = {name: {"source": source, "coords": coords, "score": 0}}
        elif len(first_gene) == 7:
            name, source, coords, cstart, full_location, utr_5, utr_3 = first_gene
            results = {name: {"source": source, "coords": coords, "score": 0}}
        elif len(first_gene) == 9:
            start, end, name, source, coords, cstart, full_location, utr_5, utr_3 = first_gene
            results = {name: {"source": source, "coords": coords, "score": 0}}
        else:
            raise ValueError(f"Unexpected gene tuple length: {len(first_gene)}")
    return results


def reasonable_model(coords, min_protein=30, min_exon=3, min_intron=10, max_intron=-1, max_exon=-1):
    """
    Check if a gene model has reasonable exon and intron lengths.

    This function evaluates a gene model to determine if it has reasonable exon and intron
    lengths based on specified thresholds. It checks minimum exon length, maximum exon length,
    minimum intron length, maximum intron length, and minimum protein length.

    Parameters:
    -----------
    coords : list
        List of (start, end) coordinate tuples for the gene model's exons
    min_protein : int, optional
        Minimum protein length in amino acids (default: 30)
    min_exon : int, optional
        Minimum exon length in nucleotides (default: 3)
    min_intron : int, optional
        Minimum intron length in nucleotides (default: 10)
    max_intron : int, optional
        Maximum intron length in nucleotides, or -1 for no limit (default: -1)
    max_exon : int, optional
        Maximum exon length in nucleotides, or -1 for no limit (default: -1)

    Returns:
    --------
    bool or str
        True if the gene model is reasonable, or a string describing the reason it's not reasonable
    """
    if not coords:
        return "empty model"
    exon_lengths = []
    intron_lengths = []
    sortedCoords = sorted(coords, key=lambda tup: tup[0])
    for i, x in enumerate(sortedCoords):
        exon_lengths.append(x[1] - x[0] + 1)
        if i > 0:
            intron_lengths.append(x[0] - sortedCoords[i - 1][1] - 1)
    if min(exon_lengths) < min_exon:
        return "exon < {}".format(min_exon)
    if max_exon > 0 and max(exon_lengths) > max_exon:
        return "exon > {}".format(max_exon)
    if len(intron_lengths) > 0:
        if min(intron_lengths) < min_intron:
            return "intron < {}".format(min_intron)
        if max_intron > 0 and max(intron_lengths) > max_intron:
            return "intron > {}".format(max_intron)
    if (sum(exon_lengths) / 3) < min_protein:
        return "protein is < {} amino acids".format(min_protein)
    return True


def refine_cluster(locus, derived=None):
    if derived is None:
        derived = []
    sources = []
    for x in locus["genes"]:
        if len(x) >= 4 and x[1] not in derived:
            sources.append(x[1])
    if len(sources) > 0:
        src, n = Counter(sources).most_common(1)[0]
        if n > 1:
            seeds = []
            queries = []
            locs = []
            for x in locus["genes"]:
                if len(x) >= 4 and x[1] == src:
                    coords = (min(x[2][0])[0], max(x[2][0])[1])
                    if len(locs) > 0:
                        unique = True
                        for z in locs:
                            if get_overlap(coords, z) > 0:
                                unique = False
                        if unique:
                            locs.append(coords)
                            seeds.append(x)
                        else:
                            queries.append(x)
                    else:
                        locs.append(coords)
                        seeds.append(x)
                else:
                    queries.append(x)
            if len(seeds) > 1:
                final = {idx: [y] for idx, y in enumerate(seeds)}
                for y in queries:
                    if len(y) >= 4:
                        for idx, w in enumerate(locs):
                            o = get_overlap([min(y[2][0])[0], max(y[2][0])[1]], w)
                            if o > 0:
                                final[idx].append(y)
                return final
            else:
                return False
        else:
            return False
    else:
        return False


def best_model_default(
    locus_name,
    contig,
    strand,
    locus,
    debug=False,
    weights=None,
    order=None,
    min_exon=3,
    min_intron=10,
    max_intron=-1,
    max_exon=-1,
    evidence_derived_models=None,
):
    if weights is None:
        weights = {}
    if order is None:
        order = {}
    if evidence_derived_models is None:
        evidence_derived_models = []
    """
    Select the best gene model(s) for a locus using evidence-based scoring.

    Parameters:
    -----------
    locus_name : str
        Name of the locus
    contig : str
        Name of the contig
    strand : str
        Strand of the locus ("+" or "-")
    locus : dict
        Dictionary containing gene models and evidence
    debug : bool or str, optional
        Whether to print debug information or path to debug GFF file
    weights : dict, optional
        Dictionary of weights for different sources
    order : dict, optional
        Dictionary of order values for different sources
    min_exon : int, optional
        Minimum exon length
    min_intron : int, optional
        Minimum intron length
    max_intron : int, optional
        Maximum intron length
    max_exon : int, optional
        Maximum exon length
    evidence_derived_models : list, optional
        List of evidence-derived models
    use_dp : bool, optional
        Whether to use dynamic programming approach (not used in this function)
    allow_multiple : bool, optional
        Whether to allow multiple gene models
    min_gap_size : int, optional
        Minimum gap size for splitting loci

    Returns:
    --------
    list
        List of tuples containing gene model IDs and their information
    """
    # Debug information
    if debug is True:
        sys.stderr.write(f"\n=== Processing locus {locus_name} ===\n")
        sys.stderr.write(f"Contig: {contig}, Strand: {strand}\n")
        sys.stderr.write(f"Number of genes: {len(locus.get('genes', []))}\n")
        sys.stderr.write(f"Number of proteins: {len(locus.get('proteins', []))}\n")
        sys.stderr.write(f"Number of transcripts: {len(locus.get('transcripts', []))}\n")

    # Get evidence scores
    evidence_scores = score_by_evidence(locus, derived=evidence_derived_models)
    # Get AED scores (annotation edit distance)
    de_novo_aed_scores = de_novo_distance(locus)

    # check if could be multiple
    sub_loci = refine_cluster(locus, derived=evidence_derived_models)
    if sub_loci:
        r = []
        seen = set()
        non_redundant = []
        for i, z in sub_loci.items():
            tmp_locus = {
                "genes": z,
                "locus": locus["locus"],
                "proteins": locus["proteins"],
                "transcripts": locus["transcripts"],
                "repeats": locus["repeats"],
            }
            tmp_results = score_aggregator(
                locus_name,
                tmp_locus,
                weights,
                order,
                de_novo_aed_scores,
                evidence_scores,
                min_exon=min_exon,
                min_intron=min_intron,
                max_intron=max_intron,
                max_exon=max_exon,
            )
            tmp_sorted = sorted(tmp_results.items(), key=lambda e: e[1]["score"], reverse=True)
            for model in tmp_sorted:
                if model[0] not in seen:
                    seen.add(model[0])
                    non_redundant.append(model)
            # drop any models that aren't reasonable, even if highest scoring
            tmp_filtered = [x for x in tmp_sorted if x[1]["check"] is True]
            if len(tmp_filtered) > 0:
                r.append(tmp_filtered)
        # now we need to go through the results and choose wisely, single or multiple models
        if len(r) > 0:
            try:
                candidates_by_id = {}
                for i, sub_candidates in enumerate(r):
                    for j, (model_id, model_info) in enumerate(sub_candidates):
                        coords_span = (
                            min(model_info["coords"])[0],
                            max(model_info["coords"])[1],
                        )
                        model_score = model_info["score"]
                        if (
                            model_id not in candidates_by_id
                            or model_score > candidates_by_id[model_id][2]
                        ):
                            candidates_by_id[model_id] = (
                                model_id,
                                coords_span,
                                model_score,
                                (i, j),
                            )
                besties = set(candidates_by_id.values())
            except IndexError as e:
                if debug is True:
                    sys.stderr.write(f"Error processing sub-loci: {e}\n")
                    sys.stderr.write(f"{r}\n")
                return []

            if len(besties) == 1:
                only = next(iter(besties))
                bm = [r[only[3][0]][only[3][1]]]
            elif len(besties) > 1:
                bms = solve_sub_loci(besties)
                bm = [r[b[3][0]][b[3][1]] for b in bms]
        else:
            bm = []
    else:
        results = score_aggregator(
            locus_name,
            locus,
            weights,
            order,
            de_novo_aed_scores,
            evidence_scores,
            min_exon=min_exon,
            min_intron=min_intron,
            max_intron=max_intron,
            max_exon=max_exon,
        )
        best_result = sorted(results.items(), key=lambda e: e[1]["score"], reverse=True)
        non_redundant = best_result
        best_result_filtered = [x for x in best_result if x[1]["check"] is True]
        if len(best_result_filtered) > 0:
            best_score = best_result_filtered[0][1]["score"]
            anyties = [x for x in best_result_filtered if x[1]["score"] >= best_score]
            if len(anyties) > 1:
                anyties.sort(
                    key=lambda x: (
                        -(order.get(x[1]["source"], 0) if isinstance(order, dict) else 0),
                        x[0],
                    )
                )
            bm = [anyties[0]]
        else:
            bm = []
    if debug is True:
        sys.stderr.write(f"Number of consensus models: {len(bm)}\n")
        sys.stderr.write(f"Consensus models:\n{bm}\n")
    return bm


def solve_sub_loci(result):
    # given a set of tuples (id, coords, score, index)
    # return non-overlapping winners prioritized by highest score
    if not result:
        return []
    keep = []
    sbl = sorted(result, key=lambda x: (x[2], x[1][1] - x[1][0], x[0]), reverse=True)
    keep.append(sbl[0])
    for x in sbl[1:]:
        if all(get_overlap(x[1], y[1]) == 0 for y in keep):
            keep.append(x)
    return keep


def score_aggregator(
    locus_name,
    locus,
    weights,
    order,
    de_novo_aed_scores,
    evidence_scores,
    min_exon=3,
    min_intron=10,
    max_intron=-1,
    max_exon=-1,
):
    results = {}
    for gene in locus["genes"]:
        try:
            # Handle different gene tuple formats
            if len(gene) == 4:
                name, source, coords, cstart = gene
                full_location = None
                utr_5 = []
                utr_3 = []
            elif len(gene) == 5:
                name, source, coords, cstart, full_location = gene
                utr_5 = []
                utr_3 = []
            elif len(gene) == 7:
                # Old format with 7 elements
                name, source, coords, cstart, full_location, utr_5, utr_3 = gene
            elif len(gene) == 9:
                # New format with 9 elements (includes UTR information)
                (
                    start,
                    end,
                    name,
                    source,
                    coords,
                    cstart,
                    full_location,
                    utr_5,
                    utr_3,
                ) = gene
            else:
                raise ValueError(f"Unexpected gene tuple length: {len(gene)}")
        except ValueError:
            print("ERROR parsing gene object")
            print(gene)
            raise SystemExit(1)
        # check if gene is reasonable
        check = reasonable_model(
            coords[0],
            min_exon=min_exon,
            min_intron=min_intron,
            max_intron=max_intron,
            max_exon=max_exon,
        )
        user_score = weights.get(source, 1) * 6
        order_score = order.get(source, 0) if isinstance(order, dict) else 0
        aed_score = de_novo_aed_scores.get(name, 0) * 2
        evi = evidence_scores.get(name)
        prot_score = evi["protein_evidence_score"]
        trans_score = evi["transcript_evidence_score"]
        # if user_score is 0, then make total score 0 as user has indicated not to use those models
        if user_score == 0:
            total_score = 0
        else:
            total_score = user_score + aed_score + prot_score + trans_score
        d = {
            "source": source,
            "coords": coords[0],
            "check": check,
            "score": total_score,
            "locus": locus_name,
            "codon_start": cstart,
            "all_scores": "total:{:.2f},user:{},aed:{:.4f},prot:{},trans:{},order:{}".format(
                total_score, user_score, aed_score, prot_score, trans_score, order_score
            ),
            "5UTR": utr_5,  # Add 5' UTR information
            "3UTR": utr_3,  # Add 3' UTR information
        }
        # Store full gene location (including UTRs) if available
        if full_location is not None:
            d["full_location"] = full_location
        results[name] = d
    return results


def cluster_by_aed(locus, score=0.005):
    """
    Cluster gene models based on their Annotation Edit Distance (AED).

    This function groups gene models that have very similar exon structures (low AED)
    into clusters. It is used to identify gene models that are essentially the same
    prediction but come from different sources, allowing the consensus module to
    select the best representative from each cluster.

    Parameters:
    -----------
    locus : dict
        Dictionary containing gene models for a single locus
        Required keys: 'genes'
    score : float, optional
        Maximum AED threshold for considering two gene models as part of the same
        cluster (default: 0.005)

    Returns:
    --------
    list
        List of lists, where each inner list contains gene model IDs that belong to
        the same cluster
    """
    distances = calculate_gene_distance(locus)
    clusters = {k: [] for k in distances}
    seen = {k: k for k in distances}
    for k, v in distances.items():
        centroid = seen[k]
        for g, a in v.items():
            if a <= score:
                g_centroid = seen[g]
                if g_centroid == centroid:
                    continue
                # Merge g_centroid's entire cluster into centroid and update seen map
                members = [g_centroid] + clusters.pop(g_centroid, [])
                for m in members:
                    if m != centroid and m not in clusters[centroid]:
                        clusters[centroid].append(m)
                    seen[m] = centroid
    final = []
    accounted = 0
    for k, v in sorted(clusters.items(), key=lambda x: len(x[1]), reverse=True):
        all_members = [k] + v
        accounted += len(all_members)
        final.append(all_members)
    assert len(locus["genes"]) == accounted
    return final


def map_coords(g_coords, e_coords):
    """Map evidence coordinates onto gene model coordinates."""
    r = [[] for _ in range(len(g_coords))]
    if not g_coords or not e_coords:
        return r
    refInterlap = interlap.InterLap(g_coords)
    for e in e_coords:
        hits = list(refInterlap.find(e))
        if not hits:
            continue
        if len(hits) > 1:
            best_hit = max(hits, key=lambda h: get_overlap(e, h))
        else:
            best_hit = hits[0]
        i = g_coords.index(best_hit)
        r[i] = [e[0] - best_hit[0], e[1] - best_hit[1]]
    return r


def score_evidence(g_coords, e_coords, weight=2):
    """
    Calculate a score for how well evidence aligns with a gene model.

    This function evaluates how well evidence coordinates (protein or transcript alignments)
    match a gene model's exon structure. It considers both the coverage (percentage of the
    gene model covered by evidence) and the matching of intron junctions (splice sites).

    The scoring system ranges from 0 to 10 (before applying the weight multiplier):
    - 10: Perfect match (evidence exactly matches the gene model)
    - 5-9: Partial match (evidence partially covers the gene model or has some matching junctions)
    - 0: No match (evidence does not overlap with the gene model)

    For multi-exon genes, the score is adjusted based on:
    - Base score from exon coverage (0-10 for each exon)
    - Percent coverage of the entire gene model
    - Ratio of matching intron junctions

    Parameters:
    -----------
    g_coords : list
        List of (start, end) coordinate tuples for the gene model's exons
    e_coords : list
        List of (start, end) coordinate tuples for the evidence alignments
    weight : int, optional
        Weight multiplier to apply to the final score (default: 2)

    Returns:
    --------
    int
        Score indicating how well the evidence supports the gene model,
        ranging from 0 (no support) to higher values (strong support)
    """
    # Enhanced scoring: 10 to 0 with percent coverage and intron junction consideration
    # 1 == e_coords contained and match intron/exons with 100% coverage and all junctions match
    # 0.5 == e_coords partially contained or partial coverage
    # 0 == e_coords not contained or contained but intron/exon boundaries do not match
    # coords are list of tuples
    # g_coords is single gene model
    # e_coords is single evidence coordinates

    if not g_coords or not e_coords:
        return 0
    g_coords = sorted((tuple(x) for x in g_coords), key=lambda tup: tup[0])
    e_coords = sorted((tuple(x) for x in e_coords), key=lambda tup: tup[0])

    # Calculate total gene model length
    total_gene_length = sum(end - start for start, end in g_coords)

    # If exact match, return maximum score
    if g_coords == e_coords:
        return 10 * weight

    # Map evidence coordinates to gene coordinates
    emap = map_coords(g_coords, e_coords)
    score = 0

    # Calculate overlap and coverage
    total_overlap = 0

    # Count matching intron junctions
    matching_junctions = 0
    total_junctions = max(0, len(g_coords) - 1)  # Number of introns in gene model

    if len(g_coords) > 1:  # Multi-exon gene
        # Check for matching intron junctions
        if len(e_coords) > 1:  # Only check junctions if evidence has multiple exons
            for i in range(len(g_coords) - 1):
                # End of current exon and start of next exon define an intron junction
                g_junction_end = g_coords[i][1]
                g_junction_start = g_coords[i + 1][0]

                # Check if this junction is supported by evidence
                for j in range(len(e_coords) - 1):
                    e_junction_end = e_coords[j][1]
                    e_junction_start = e_coords[j + 1][0]

                    # If junction positions match exactly, count it as a match
                    if g_junction_end == e_junction_end and g_junction_start == e_junction_start:
                        matching_junctions += 1
                        break

        # Calculate junction match ratio
        junction_match_ratio = matching_junctions / total_junctions if total_junctions > 0 else 0

        # Continue with existing exon overlap calculation
        mult = []
        for i, x in enumerate(emap):
            if not x:  # No overlap for this exon
                mult.append(0)
                continue

            # Calculate overlap for this exon
            exon_length = g_coords[i][1] - g_coords[i][0]

            if x[0] >= 0 and x[1] <= 0:  # Evidence contained within exon
                # Calculate exact overlap
                overlap = exon_length - abs(x[0]) - abs(x[1])
                total_overlap += overlap
                # Perfect match for this exon
                mult.append(10)
            else:  # Partial overlap
                # Calculate partial overlap
                if x[0] < 0:  # Evidence extends before exon
                    start_overlap = g_coords[i][0]
                else:
                    start_overlap = g_coords[i][0] + x[0]

                if x[1] > 0:  # Evidence extends after exon
                    end_overlap = g_coords[i][1]
                else:
                    end_overlap = g_coords[i][1] + x[1]

                overlap = max(0, end_overlap - start_overlap)
                total_overlap += overlap
                mult.append(5)

        # Calculate base score
        base_score = sum(mult) // len(g_coords)

        # Calculate percent coverage
        percent_coverage = total_overlap / total_gene_length if total_gene_length > 0 else 0

        # Adjust score based on coverage AND junction matches
        # Give equal weight to coverage and junction matches
        score = (
            int(base_score * (0.3 + 0.3 * percent_coverage + 0.4 * junction_match_ratio)) * weight
        )

    else:  # Single exon gene
        exon_length = g_coords[0][1] - g_coords[0][0]

        if emap[0]:  # Some overlap
            if emap[0][0] >= 0 and emap[0][1] <= 0:  # Evidence contained within exon
                # Calculate exact overlap
                overlap = exon_length - abs(emap[0][0]) - abs(emap[0][1])
                percent_coverage = overlap / exon_length if exon_length > 0 else 0
                score = int(10 * (0.5 + 0.5 * percent_coverage)) * weight
            else:  # Partial overlap
                # Calculate partial overlap
                if emap[0][0] < 0:  # Evidence extends before exon
                    start_overlap = g_coords[0][0]
                else:
                    start_overlap = g_coords[0][0] + emap[0][0]

                if emap[0][1] > 0:  # Evidence extends after exon
                    end_overlap = g_coords[0][1]
                else:
                    end_overlap = g_coords[0][1] + emap[0][1]

                overlap = max(0, end_overlap - start_overlap)
                percent_coverage = overlap / exon_length if exon_length > 0 else 0
                score = int(5 * (0.5 + 0.5 * percent_coverage)) * weight
        else:  # No overlap
            score = 0
    return score


def calculate_source_order(data):
    """
    Calculate a rank order of gene prediction sources based on evidence agreement.

    This function analyzes how well each gene prediction source agrees with protein and
    transcript evidence across all loci. It filters the data to include only loci with
    sufficient evidence, calculates scores for each source based on evidence agreement,
    and returns a rank-ordered dictionary of sources with their scores.

    The rank order is used to prioritize gene models when evidence is not available or
    is inconclusive. Sources that generally have better agreement with evidence receive
    higher scores and are ranked higher.

    Parameters:
    -----------
    data : dict
        Hierarchical dictionary of loci organized by contig and strand
        {contig: {"+": [locus1, locus2, ...], "-": [locus1, locus2, ...]}}

    Returns:
    --------
    tuple
        A tuple containing:
        - order: OrderedDict mapping source names to their scores, ordered by score (highest first)
        - n_filt: Number of loci that passed the evidence filter
    """
    # filter data for evidence and calculate the global accuracy of the sources
    # this will output a rank order of sources to use when there is no evidence
    f_data, n_filt = filter4evidence(data)
    if n_filt > 0:
        cweights = {}
        for contig, obj in f_data.items():
            for strand in ["+", "-"]:
                for locus in obj[strand]:
                    all = order_sources(locus)
                    for k, v in all.items():
                        if v["source"] not in cweights:
                            cweights[v["source"]] = [v["score"]]
                        else:
                            cweights[v["source"]].append(v["score"])
        sweights = []
        avgweights = []
        for k, v in cweights.items():
            aweight = sum(v) // len(v)
            sweights.append((k, aweight))
            avgweights.append(aweight)
        # min_weight = min(avgweights)  # Not used
        order = (
            OrderedDict()
        )  # y[0] for y in sorted(sweights.items(), key=lambda x: x[1], reverse=True)]
        for z in sorted(sweights, key=lambda x: x[1], reverse=True):
            order[z[0]] = z[1]  # round(z[1] / min_weight)
    else:  # there are no loci with evidence, so return all the sources instead and set all to 1
        order = OrderedDict()
        for contig, obj in data.items():
            for strand in ["+", "-"]:
                for locus in obj[strand]:
                    for gene in locus["genes"]:
                        # Handle different gene tuple formats
                        if len(gene) == 4:
                            source = gene[1]  # Extract source
                        elif len(gene) == 5:
                            source = gene[1]  # Extract source
                        elif len(gene) == 7:
                            source = gene[1]  # Extract source
                        elif len(gene) == 9:
                            source = gene[
                                3
                            ]  # Extract source (different position in 9-element tuple)
                        else:
                            raise ValueError(f"Unexpected gene tuple length: {len(gene)}")
                        if source not in order:
                            order[source] = 1
    return order, n_filt


def calculate_gene_distance(locus):
    """
    Calculate Annotation Edit Distance (AED) between all pairs of gene models in a locus.

    This function computes the AED between each pair of gene models in a locus, which
    measures how similar their exon structures are. The AED scores are used to determine
    which gene models have the most agreement with other models.

    Parameters:
    -----------
    locus : dict
        Dictionary containing gene models for a single locus
        Required keys: 'genes'

    Returns:
    --------
    dict
        Nested dictionary mapping gene model names to dictionaries of AED scores with other models
        {gene1: {gene2: aed_score, gene3: aed_score, ...}, gene2: {...}, ...}
    """
    # caclulate AED for all pairs of gene predictions
    dist = {}
    for y in locus["genes"]:
        # Handle different gene tuple formats to get the name
        if len(y) == 4:
            name = y[0]
        elif len(y) == 5:
            name = y[0]
        elif len(y) == 7:
            name = y[0]
        elif len(y) == 9:
            name = y[2]  # Different position in 9-element tuple
        else:
            raise ValueError(f"Unexpected gene tuple length: {len(y)}")
        dist[name] = {}
    for x in itertools.combinations(locus["genes"], 2):
        a, b = x
        # Handle different gene tuple formats
        if len(a) == 4 and len(b) == 4:
            a_name, a_coord = a[0], a[2]
            b_name, b_coord = b[0], b[2]
        elif len(a) == 5 and len(b) == 5:
            a_name, a_coord = a[0], a[2]
            b_name, b_coord = b[0], b[2]
        elif len(a) == 7 and len(b) == 7:
            a_name, a_coord = a[0], a[2]
            b_name, b_coord = b[0], b[2]
        elif len(a) == 9 and len(b) == 9:
            a_name, a_coord = a[2], a[4]  # Different positions in 9-element tuple
            b_name, b_coord = b[2], b[4]
        else:
            raise ValueError(f"Unexpected gene tuple lengths: {len(a)}, {len(b)}")
        aed = getAED(b_coord[0], a_coord[0])
        dist[a_name][b_name] = aed
        dist[b_name][a_name] = aed
    return dist


def src_scaling_factor(obj, gene_sources=None):
    """Calculate a scaling factor based on diversity of agreeing prediction sources."""
    src = []
    for k, v in obj.items():
        if v < 1.0:
            if gene_sources is not None and k in gene_sources:
                src.append(gene_sources[k])
            else:
                src.append(k.rsplit(".", 1)[-1])
    dups = Counter(src)
    if len(dups) > 0:
        ones = [x for x in dups.values() if x == 1]
        return len(ones) / len(dups)
    else:
        return 1.0


def de_novo_distance(locus):
    """Calculate a score for each gene model based on similarity to other models."""
    results = {}
    genes = locus.get("genes", [])
    if not genes:
        return results
    gene_sources = {}
    for g in genes:
        if len(g) == 9:
            gene_sources[g[2]] = g[3]
        elif len(g) >= 4:
            gene_sources[g[0]] = g[1]
    if len(genes) > 1:
        distances = calculate_gene_distance(locus)
        n_others = len(genes) - 1
        for k, v in distances.items():
            total = float(sum(v.values()))
            scaling_factor = src_scaling_factor(v, gene_sources=gene_sources)
            assert len(genes) == len(v) + 1, "ERROR, AED distance calculation failed"
            results[k] = (n_others - total) * scaling_factor
    else:
        geneID = genes[0][2] if len(genes[0]) == 9 else genes[0][0]
        results[geneID] = 0.0
    return results


def getAED(query, reference):
    """
    Calculate Annotation Edit Distance (AED) between two transcript coordinates.

    AED measures the similarity between two gene models by comparing their exon structures.
    It is calculated as 1 - (SN + SP) / 2, where:
    - SN (Sensitivity) is the fraction of reference bases that are correctly predicted
    - SP (Specificity) is the fraction of prediction bases that overlap with the reference

    An AED of 0 means the gene models are identical, while an AED of 1 means they are completely different.

    Parameters:
    -----------
    query : list
        List of (start, end) coordinate tuples for the query gene model's exons
    reference : list
        List of (start, end) coordinate tuples for the reference gene model's exons

    Returns:
    --------
    float
        AED score between 0 (identical) and 1 (completely different)
    """

    def _merge_intervals(coords):
        if not coords:
            return []
        ordered = sorted((min(int(a), int(b)), max(int(a), int(b))) for a, b in coords)
        merged = [ordered[0]]
        for s, e in ordered[1:]:
            ps, pe = merged[-1]
            if s <= pe:
                if e > pe:
                    merged[-1] = (ps, e)
            else:
                merged.append((s, e))
        return merged

    def _length(listTup):
        total = 0
        for s, e in listTup:
            total += e - s
        return total

    # check if identical
    if query == reference:
        return 0.000
    if not query or not reference:
        return 1.00

    q_merged = _merge_intervals(query)
    r_merged = _merge_intervals(reference)
    if q_merged == r_merged:
        return 0.000

    rLen = _length(r_merged)
    qLen = _length(q_merged)
    if rLen == 0 or qLen == 0:
        return 1.00

    # Two-pointer overlap sum (exact, avoids double-counting multi-exon overlaps)
    TPbases = 0
    qi = 0
    ri = 0
    while qi < len(q_merged) and ri < len(r_merged):
        qs, qe = q_merged[qi]
        rs, re = r_merged[ri]
        overlap = min(qe, re) - max(qs, rs)
        if overlap > 0:
            TPbases += overlap
        if qe < re:
            qi += 1
        else:
            ri += 1

    SN = TPbases / rLen
    SP = TPbases / qLen
    AED = 1 - ((SN + SP) / 2)
    return AED


def gff_writer(input, output):
    """
    Write consensus gene models to a GFF3 file.

    This function takes a dictionary of consensus gene models and writes them to a GFF3 file.
    It sorts the gene models by contig and start location, and assigns sequential locus tags
    to each gene model. It also handles the conversion of gene model coordinates to GFF3
    features (gene, mRNA, exon, CDS).

    Parameters:
    -----------
    input : dict
        Dictionary of consensus gene models, where keys are gene IDs and values are dictionaries
        containing gene model information (contig, location, strand, source, coords, etc.)
    output : str
        Path to the output GFF3 file

    Returns:
    --------
    None
        The function writes to the specified output file but does not return a value
    """

    def _sortDict(d):
        return (d[1]["contig"], d[1]["location"][0])

    # open output for writing and write header
    with zopen(output, mode="w") as outfile:
        outfile.write("##gff-version 3\n")
        # sort the annotations by contig and start location
        sGenes = natsorted(iter(input.items()), key=_sortDict)
        sortedGenes = OrderedDict(sGenes)
        counter = 1
        for k, d in list(sortedGenes.items()):
            locusTag = "CGM_{}".format(str(counter).zfill(6))
            cds_coords = d.get("cds", d["coords"])
            if d["strand"] == "+":
                sortedCoords = sorted(d["coords"], key=lambda tup: tup[0])
                sortedCDS = sorted(cds_coords, key=lambda tup: tup[0])
            else:
                sortedCoords = sorted(d["coords"], key=lambda tup: tup[0], reverse=True)
                sortedCDS = sorted(cds_coords, key=lambda tup: tup[0], reverse=True)
            # Check if location is valid
            try:
                g_start, g_end = d["location"]
            except (ValueError, TypeError):
                # Skip this gene if location is invalid
                continue

            # Preserve the original source name
            source = d["source"]
            outfile.write(
                "{}\tGFFtk\tgene\t{}\t{}\t{:.4f}\t{}\t.\tID={};Note={} derived from {} model {};\n".format(
                    d["contig"],
                    g_start,
                    g_end,
                    d["score"],
                    d["strand"],
                    locusTag,
                    d["locus"],
                    source,
                    k,
                )
            )
            outfile.write(
                "{}\tGFFtk\tmRNA\t{}\t{}\t.\t{}\t.\tID={}.mrna;Parent={};\n".format(
                    d["contig"], g_start, g_end, d["strand"], locusTag, locusTag
                )
            )
            # now write exon and CDS features
            num_exons = len(sortedCoords)
            current_phase = d["codon_start"] - 1

            # Check if sortedCoords is valid
            valid_coords = []
            for coord in sortedCoords:
                if isinstance(coord, (list, tuple)) and len(coord) >= 2:
                    try:
                        start = int(coord[0])
                        end = int(coord[1])
                        valid_coords.append((start, end))
                    except (ValueError, TypeError):
                        pass

            # Use valid_coords instead of sortedCoords
            sortedCoords = valid_coords
            num_exons = len(sortedCoords)

            # if five_prime_utr then write here
            if "has_utrs" in d and d["has_utrs"] and "five_prime_utr" in d:
                for x in range(0, len(d["five_prime_utr"])):
                    futr_num = x + 1
                    exon = d["five_prime_utr"][x]
                    outfile.write(
                        "{}\tGFFtk\tfive_prime_UTR\t{}\t{}\t.\t{}\t.\tID={}.utr5p.{};Parent={}.mrna;\n".format(
                            d["contig"],
                            exon[0],
                            exon[1],
                            d["strand"],
                            locusTag,
                            futr_num,
                            locusTag,
                        )
                    )
            for x in range(0, num_exons):
                ex_num = x + 1
                outfile.write(
                    "{}\tGFFtk\texon\t{}\t{}\t.\t{}\t.\tID={}.exon{};Parent={}.mrna;\n".format(
                        d["contig"],
                        sortedCoords[x][0],
                        sortedCoords[x][1],
                        d["strand"],
                        locusTag,
                        ex_num,
                        locusTag,
                    )
                )
            # if three_prime_utr then write here
            if "has_utrs" in d and d["has_utrs"] and "three_prime_utr" in d:
                for x in range(0, len(d["three_prime_utr"])):
                    t_num = x + 1
                    exon = d["three_prime_utr"][x]
                    outfile.write(
                        "{}\tGFFtk\tthree_prime_UTR\t{}\t{}\t.\t{}\t.\tID={}.utr3p.{};Parent={}.mrna;\n".format(
                            d["contig"],
                            exon[0],
                            exon[1],
                            d["strand"],
                            locusTag,
                            t_num,
                            locusTag,
                        )
                    )
            # now write the cds features
            if sortedCDS:
                for x in range(0, len(sortedCDS)):
                    outfile.write(
                        "{}\tGFFtk\tCDS\t{}\t{}\t.\t{}\t{}\tID={}.cds;Parent={}.mrna;\n".format(
                            d["contig"],
                            sortedCDS[x][0],
                            sortedCDS[x][1],
                            d["strand"],
                            current_phase,
                            locusTag,
                            locusTag,
                        )
                    )
                    current_phase = (
                        current_phase - (int(sortedCDS[x][1]) - int(sortedCDS[x][0]) + 1)
                    ) % 3
                    if current_phase == 3:
                        current_phase = 0
            counter += 1


def safe_extract_coordinates(coords):
    """
    Safely extract min and max coordinates from a nested coordinate structure.

    This function handles various coordinate formats and structures, extracting the
    minimum and maximum coordinates while gracefully handling errors. It's designed
    to work with potentially malformed or inconsistent coordinate data.

    Parameters:
    -----------
    coords : list or tuple
        Nested coordinate structure (list of lists, tuples, etc.)

    Returns:
    --------
    tuple or None
        A tuple containing (min_coord, max_coord) if extraction succeeds,
        or None if extraction fails
    """
    try:
        # Handle different coordinate formats
        all_coords = []
        for coord_group in coords:
            if isinstance(coord_group, list):
                for coord in coord_group:
                    if isinstance(coord, tuple) or isinstance(coord, list):
                        if len(coord) >= 2:
                            try:
                                all_coords.append((int(coord[0]), int(coord[1])))
                            except (ValueError, TypeError):
                                pass
            elif isinstance(coord_group, tuple) or isinstance(coord_group, list):
                if len(coord_group) >= 2:
                    try:
                        all_coords.append((int(coord_group[0]), int(coord_group[1])))
                    except (ValueError, TypeError):
                        pass

        # Skip if no valid coordinates
        if not all_coords:
            return None

        # Get min and max coordinates
        min_coord = min(coord[0] for coord in all_coords)
        max_coord = max(coord[1] for coord in all_coords)

        return (min_coord, max_coord)
    except Exception:
        return None
