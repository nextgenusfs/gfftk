import concurrent.futures
import gzip
import io
import random
import re
import sys
from collections import OrderedDict
from urllib.parse import quote, unquote

from natsort import natsorted

from .fasta import RevComp, codon_table, fasta2dict, fasta2headers, getSeqRegions, translate
from .utils import zopen


def _open_input_stream(src):
    if isinstance(src, (io.BytesIO, io.StringIO)):
        src.seek(0)
        return src, False
    return zopen(src), True


def _decode_line(line):
    if isinstance(line, bytes):
        return line.decode("utf-8")
    return line


def _parse_gff_attributes(attributes):
    info = {}
    for field in attributes.split(";"):
        field = field.strip()
        if not field or "=" not in field:
            continue
        k, v = field.split("=", 1)
        info[unquote(k.strip())] = v.strip()
    return info


def _split_unquote(value):
    if not value:
        return []
    return [unquote(part.strip()) for part in value.split(",") if part.strip()]


def _parse_gtf_attributes(attributes):
    info = {}
    for field in attributes.split(";"):
        field = field.strip()
        if not field:
            continue
        parts = re.split(r"\s+", field, maxsplit=1)
        if len(parts) != 2:
            continue
        k = unquote(parts[0].strip())
        v = parts[1].strip()
        if len(v) >= 2 and v[0] == '"' and v[-1] == '"':
            v = v[1:-1]
        info[k] = unquote(v)
    return info


def _safe_phase(phase):
    try:
        return int(phase)
    except (ValueError, TypeError):
        return "?"


def _reconcile_stop_codons_for_transcript(g, i, stop_list):
    cds_list = g["CDS"][i]
    if not cds_list:
        return
    strand = g["strand"]
    indices = sorted(
        range(len(cds_list)),
        key=lambda idx: cds_list[idx],
        reverse=(strand == "-"),
    )
    g["CDS"][i] = [cds_list[idx] for idx in indices]
    if i < len(g["phase"]) and len(g["phase"][i]) == len(cds_list):
        g["phase"][i] = [g["phase"][i][idx] for idx in indices]
    for s_contig, s_strand, s_start, s_end in stop_list:
        if (
            s_contig != g["contig"]
            or s_strand != strand
            or s_start < 1
            or not (0 <= s_end - s_start <= 2)
        ):
            continue
        lo, hi = g["CDS"][i][-1]
        new_block = None
        if strand == "+":
            if lo <= s_start and s_end <= hi and s_end == hi:
                continue
            elif s_start == hi + 1:
                new_block = (lo, s_end)
        elif strand == "-":
            if lo <= s_start and s_end <= hi and s_start == lo:
                continue
            elif s_end + 1 == lo:
                new_block = (s_start, hi)
        if new_block is not None:
            g["CDS"][i][-1] = new_block
            if i < len(g["mRNA"]):
                matched = False
                for ex_idx, (ex_s, ex_e) in enumerate(g["mRNA"][i]):
                    if strand == "+" and ex_e == hi:
                        g["mRNA"][i][ex_idx] = (ex_s, new_block[1])
                        matched = True
                        break
                    elif strand == "-" and ex_s == lo:
                        g["mRNA"][i][ex_idx] = (new_block[0], ex_e)
                        matched = True
                        break
                if not matched and not g["mRNA"][i]:
                    g["mRNA"][i] = list(g["CDS"][i])
            if g.get("location") is not None:
                g["location"] = (
                    min(g["location"][0], new_block[0]),
                    max(g["location"][1], new_block[1]),
                )
            else:
                g["location"] = new_block


def is_combined_gff_fasta(filename):
    """Check if a file contains both GFF3 and FASTA data.

    Parameters
    ----------
    filename : str
        Path to the file to check

    Returns
    -------
    bool
        True if file contains ##FASTA directive, False otherwise
    """
    infile, should_close = _open_input_stream(filename)

    try:
        for line in infile:
            line = _decode_line(line)
            if line.startswith("##FASTA"):
                return True
            # Stop checking after we see the first FASTA header
            if line.startswith(">"):
                break
    finally:
        if should_close:
            infile.close()

    return False


def split_combined_gff_fasta(filename):
    """Split a combined GFF3+FASTA file into separate GFF3 and FASTA components.

    Parameters
    ----------
    filename : str
        Path to the combined file

    Returns
    -------
    tuple
        (gff_content, fasta_content) as file-like objects
    """
    gff_lines = []
    fasta_lines = []
    in_fasta_section = False

    infile, should_close = _open_input_stream(filename)

    try:
        for line in infile:
            line = _decode_line(line)
            if line.startswith("##FASTA"):
                in_fasta_section = True
                continue

            if in_fasta_section:
                fasta_lines.append(line)
            else:
                gff_lines.append(line)
    finally:
        if should_close:
            infile.close()

    # Create file-like objects from the content
    gff_content = io.StringIO("".join(gff_lines))
    fasta_content = io.StringIO("".join(fasta_lines))

    return gff_content, fasta_content


def start_end_gap(seq, coords, strand=None):
    """Trim leading and trailing N/n gap bases and adjust exon coordinates.

    ``seq`` is assumed to be in forward-strand genomic order (left-to-right),
    matching ``getSeqRegions``. When ``strand == "-"`` (or descending input
    coordinates when ``strand`` is omitted), the returned coordinate list keeps
    descending transcript order.
    """
    if not coords:
        return seq.strip("Nn"), []
    descending = (
        strand == "-" if strand is not None else (len(coords) > 1 and coords[0][0] > coords[-1][0])
    )
    asc_coords = sorted(coords, key=lambda tup: tup[0])

    left_stripped = len(seq) - len(seq.lstrip("Nn"))
    if left_stripped:
        seq = seq[left_stripped:]
        rem = left_stripped
        while rem > 0 and asc_coords:
            s, e = asc_coords[0]
            exon_len = e - s + 1
            if rem >= exon_len:
                asc_coords.pop(0)
                rem -= exon_len
            else:
                asc_coords[0] = (s + rem, e)
                rem = 0

    right_stripped = len(seq) - len(seq.rstrip("Nn"))
    if right_stripped:
        seq = seq[:-right_stripped]
        rem = right_stripped
        while rem > 0 and asc_coords:
            s, e = asc_coords[-1]
            exon_len = e - s + 1
            if rem >= exon_len:
                asc_coords.pop()
                rem -= exon_len
            else:
                asc_coords[-1] = (s, e - rem)
                rem = 0

    return seq, (list(reversed(asc_coords)) if descending else asc_coords)


def _process_introns_to_exons(Genes, introns_by_parent, idParent, mrna_coordinates=None):
    """Process intron features to generate exon coordinates.

    For each mRNA that has introns, calculate exon coordinates by:
    1. Finding the mRNA boundaries (start, end)
    2. Sorting introns by position
    3. Generating exon coordinates from non-intronic regions

    Parameters
    ----------
    Genes : dict
        The genes dictionary being built
    introns_by_parent : dict
        Dictionary mapping parent IDs to list of intron coordinates
    idParent : dict
        Dictionary mapping feature IDs to their parent gene IDs
    mrna_coordinates : dict, optional
        Dictionary mapping transcript IDs to their mRNA feature coordinates
    """
    if mrna_coordinates is None:
        mrna_coordinates = {}
    for parent_id, intron_coords in introns_by_parent.items():
        # Find the gene that contains this mRNA
        gene_id = idParent.get(parent_id)
        if not gene_id or gene_id not in Genes:
            continue

        # Find the transcript index for this parent_id
        try:
            transcript_idx = Genes[gene_id]["ids"].index(parent_id)
        except (ValueError, KeyError):
            continue

        # Skip overwriting if explicit multi-exon coordinates already exist
        if (
            transcript_idx < len(Genes[gene_id].get("mRNA", []))
            and len(Genes[gene_id]["mRNA"][transcript_idx]) > 1
        ):
            continue

        # Get the mRNA boundaries - we need to find the mRNA feature coordinates
        # For now, we'll calculate from the intron coordinates
        if not intron_coords:
            continue

        # We need to find the actual mRNA boundaries
        # Priority order: mRNA features > existing exon coordinates > gene boundaries
        transcript_start = None
        transcript_end = None

        # First check if we have mRNA coordinates from mRNA features
        if parent_id in mrna_coordinates:
            # Use mRNA feature boundaries (highest priority)
            transcript_start, transcript_end = mrna_coordinates[parent_id]
        elif (
            transcript_idx < len(Genes[gene_id]["mRNA"]) and Genes[gene_id]["mRNA"][transcript_idx]
        ):
            # Use existing mRNA exon boundaries
            mrna_coords = Genes[gene_id]["mRNA"][transcript_idx]
            transcript_start = min(coord[0] for coord in mrna_coords)
            transcript_end = max(coord[1] for coord in mrna_coords)
        else:
            # Fallback to gene location as mRNA boundaries
            transcript_start, transcript_end = Genes[gene_id]["location"]

        # Safety check - ensure we have valid boundaries
        if transcript_start is None or transcript_end is None:
            continue

        # Generate exon coordinates by excluding intron regions
        exon_coords = _subtract_introns_from_region(
            (transcript_start, transcript_end), intron_coords
        )

        # Store the calculated exon coordinates in the mRNA field
        # Ensure mRNA list exists and is properly sized
        if "mRNA" not in Genes[gene_id]:
            Genes[gene_id]["mRNA"] = []

        required_size = transcript_idx + 1
        current_size = len(Genes[gene_id]["mRNA"])
        if current_size < required_size:
            Genes[gene_id]["mRNA"].extend([[] for _ in range(required_size - current_size)])

        Genes[gene_id]["mRNA"][transcript_idx] = exon_coords


def _handle_mrna_without_exons(Genes, mrna_coordinates):
    """Handle SGD-style mRNA features without explicit exon features.

    For genes where mRNA coordinates are empty (no exon features were found),
    preserve multi-exon CDS structure (extending outer boundaries to mRNA
    coordinates when available so flanking UTRs are kept), otherwise use stored
    mRNA feature boundaries or gene location.
    """
    for gene_id, gene_data in Genes.items():
        cds_lists = gene_data.get("CDS", [])
        for i, transcript_coords in enumerate(gene_data.get("mRNA", [])):
            if not transcript_coords and i < len(gene_data.get("ids", [])):
                transcript_id = gene_data["ids"][i]
                has_cds = i < len(cds_lists) and bool(cds_lists[i])

                if transcript_id in mrna_coordinates:
                    mrna_start, mrna_end = mrna_coordinates[transcript_id]
                    if has_cds and len(cds_lists[i]) > 1:
                        exons = sorted(cds_lists[i], key=lambda c: c[0])
                        exons[0] = (min(exons[0][0], mrna_start), exons[0][1])
                        exons[-1] = (exons[-1][0], max(exons[-1][1], mrna_end))
                        gene_data["mRNA"][i] = exons
                    else:
                        gene_data["mRNA"][i] = [(mrna_start, mrna_end)]
                elif has_cds:
                    gene_data["mRNA"][i] = list(cds_lists[i])
                else:
                    gene_start, gene_end = gene_data.get("location", (0, 0))
                    if gene_start and gene_end:
                        gene_data["mRNA"][i] = [(gene_start, gene_end)]


def _subtract_introns_from_region(region, introns):
    """Subtract intron coordinates from a genomic region to get exonic parts.

    Parameters
    ----------
    region : tuple
        (start, end) coordinates of the region
    introns : list
        List of (start, end) intron coordinates

    Returns
    -------
    list
        List of (start, end) coordinates for exonic parts
    """
    if not introns:
        return [region]

    region_start, region_end = region
    exonic_parts = []

    # Sort introns by start position
    sorted_introns = sorted(introns, key=lambda x: x[0])

    current_pos = region_start

    for intron_start, intron_end in sorted_introns:
        # Skip introns that don't overlap with our region
        if intron_end < region_start or intron_start > region_end:
            continue

        # Adjust intron boundaries to region boundaries
        intron_start = max(intron_start, region_start)
        intron_end = min(intron_end, region_end)

        # Add exonic part before this intron
        if current_pos < intron_start:
            exonic_parts.append((current_pos, intron_start - 1))

        # Move past this intron
        current_pos = max(current_pos, intron_end + 1)

    # Add final exonic part after last intron
    if current_pos <= region_end:
        exonic_parts.append((current_pos, region_end))

    return exonic_parts


def _calculate_utrs_for_transcript(gene_data, transcript_idx, utr_introns=None):
    """Calculate and add UTR coordinates for a transcript.

    For SGD genes, UTRs are not explicitly annotated but can be calculated
    from the difference between mRNA and CDS coordinates. Accounts for introns
    within UTR regions.

    Parameters
    ----------
    gene_data : dict
        The gene data structure
    transcript_idx : int
        Index of the transcript to process
    utr_introns : dict, optional
        Dictionary with '5utr' and '3utr' keys containing intron coordinates
    """
    if utr_introns is None:
        utr_introns = {"5utr": [], "3utr": []}

    try:
        # Safety checks
        if (
            not gene_data
            or transcript_idx < 0
            or transcript_idx >= len(gene_data.get("mRNA", []))
            or transcript_idx >= len(gene_data.get("CDS", []))
        ):
            return

        mrna_coords = gene_data["mRNA"][transcript_idx]
        cds_coords = gene_data["CDS"][transcript_idx]

        if not mrna_coords or not cds_coords:
            return

        # Handle both single-exon and multi-exon transcripts
        if len(mrna_coords) >= 1 and len(cds_coords) >= 1:
            # Ensure UTR lists exist and are properly sized
            if "5UTR" not in gene_data:
                gene_data["5UTR"] = []
            if "3UTR" not in gene_data:
                gene_data["3UTR"] = []

            max_needed = transcript_idx + 1
            current_5utr_size = len(gene_data["5UTR"])
            if current_5utr_size < max_needed:
                gene_data["5UTR"].extend([[] for _ in range(max_needed - current_5utr_size)])

            current_3utr_size = len(gene_data["3UTR"])
            if current_3utr_size < max_needed:
                gene_data["3UTR"].extend([[] for _ in range(max_needed - current_3utr_size)])

            # Preserve explicit UTR annotations when already present
            has_5utr = bool(gene_data["5UTR"][transcript_idx])
            has_3utr = bool(gene_data["3UTR"][transcript_idx])
            if has_5utr and has_3utr:
                return

            # Find the overall CDS boundaries
            cds_start = min(coord[0] for coord in cds_coords)
            cds_end = max(coord[1] for coord in cds_coords)

            # Intersect each mRNA exon with the flanking regions outside CDS
            # so introns within multi-exon UTRs are preserved
            left_regions = []
            right_regions = []
            for ex_s, ex_e in sorted(mrna_coords, key=lambda coord: coord[0]):
                if ex_s < cds_start:
                    left_regions.append((ex_s, min(ex_e, cds_start - 1)))
                if ex_e > cds_end:
                    right_regions.append((max(ex_s, cds_end + 1), ex_e))

            strand = gene_data.get("strand", "+")
            if strand == "-":
                raw_5utr = right_regions
                raw_3utr = left_regions
            else:
                raw_5utr = left_regions
                raw_3utr = right_regions

            utr5_coords = []
            for region in raw_5utr:
                utr5_coords.extend(
                    _subtract_introns_from_region(region, utr_introns.get("5utr", []))
                )

            utr3_coords = []
            for region in raw_3utr:
                utr3_coords.extend(
                    _subtract_introns_from_region(region, utr_introns.get("3utr", []))
                )

            reverse_order = strand == "-"
            utr5_coords.sort(key=lambda coord: coord[0], reverse=reverse_order)
            utr3_coords.sort(key=lambda coord: coord[0], reverse=reverse_order)

            if not has_5utr:
                gene_data["5UTR"][transcript_idx] = utr5_coords
            if not has_3utr:
                gene_data["3UTR"][transcript_idx] = utr3_coords

    except Exception:
        # Silently fail to avoid breaking the parser
        pass


def _process_deferred_cds(Genes, deferred_cds, idParent):
    """Process CDS features that were deferred due to feature order issues.

    This handles SGD files where CDS features appear before their parent mRNA features.

    Parameters
    ----------
    Genes : dict
        The genes dictionary being built
    deferred_cds : list
        List of CDS feature data that was deferred
    idParent : dict
        Dictionary mapping feature IDs to their parent gene IDs
    """
    for cds_data in deferred_cds:
        Parent = cds_data["Parent"]
        start = cds_data["start"]
        end = cds_data["end"]
        phase = cds_data["phase"]

        # Process CDS with multiple parents
        if "," in Parent:
            parents = Parent.split(",")
        else:
            parents = [Parent]

        for p in parents:
            if p in idParent:
                GeneFeature = idParent.get(p)
                if GeneFeature and GeneFeature in Genes:
                    # Find the transcript index for this parent
                    try:
                        i = Genes[GeneFeature]["ids"].index(p)
                        Genes[GeneFeature]["CDS"][i].append((start, end))
                        # Add phase
                        Genes[GeneFeature]["phase"][i].append(_safe_phase(phase))

                        # UTR calculation moved to after mRNA coordinate handling

                    except (ValueError, IndexError):
                        # Transcript not found, skip this CDS
                        continue


def _transfer_sgd_functional_annotations(gene_data, gene_attrs):
    """Transfer functional annotations from SGD gene features to transcript level.

    SGD stores rich functional annotations (GO terms, notes, dbxrefs) at the gene level
    but these should be propagated to transcript-level features for proper annotation.

    Parameters
    ----------
    gene_data : dict
        The gene data structure to update
    gene_attrs : dict
        Dictionary of gene-level attributes from SGD
    """
    # Extract functional annotations from gene attributes
    ontology_terms = gene_attrs.get("Ontology_term", "")
    note = gene_attrs.get("Note", "")
    dbxref = gene_attrs.get("dbxref", "")

    # Parse ontology terms (GO terms, SO terms, etc.)
    go_terms = []
    if ontology_terms:
        terms = ontology_terms.split(",")
        for term in terms:
            term = term.strip()
            if term.startswith("GO:"):
                go_terms.append(term)

    # Parse database cross-references
    db_xrefs = []
    if dbxref:
        # Handle multiple dbxrefs separated by commas
        xrefs = dbxref.split(",")
        for xref in xrefs:
            xref = xref.strip()
            if xref:
                db_xrefs.append(xref)

    # Parse and clean note field (URL decode)
    notes = []
    if note:
        # URL decode the note field
        import urllib.parse

        decoded_note = urllib.parse.unquote(note)
        # Replace %20 with spaces and %3B with semicolons, etc.
        decoded_note = decoded_note.replace("%20", " ").replace("%3B", ";").replace("%2C", ",")
        notes.append(decoded_note)

    # Transfer annotations to all transcripts in this gene
    num_transcripts = len(gene_data.get("type", []))
    for i in range(num_transcripts):
        # Ensure lists exist and are properly sized
        for field in ["go_terms", "db_xref", "note"]:
            if field not in gene_data:
                gene_data[field] = []

            # Extend list safely without while loop
            required_size = i + 1
            current_size = len(gene_data[field])
            if current_size < required_size:
                gene_data[field].extend([[] for _ in range(required_size - current_size)])

        # Add GO terms
        if go_terms:
            gene_data["go_terms"][i].extend(go_terms)

        # Add database cross-references
        if db_xrefs:
            gene_data["db_xref"][i].extend(db_xrefs)

        # Add notes
        if notes:
            gene_data["note"][i].extend(notes)


def _validate_sgd_gene_models(Genes, gene_attributes):
    """Validate and correct SGD gene models using so_term_name attribute.

    Uses the so_term_name attribute from gene features to validate and correct
    transcript types and ensure proper CDS assignment for protein-coding genes.

    Parameters
    ----------
    Genes : dict
        The genes dictionary to process
    gene_attributes : dict
        Dictionary mapping gene IDs to their parsed attributes
    """
    for gene_id, gene_data in Genes.items():
        if gene_id not in gene_attributes:
            continue

        attrs = gene_attributes[gene_id]
        so_term = attrs.get("so_term_name", "")

        # Handle protein-coding genes
        if so_term == "protein_coding_gene":
            # Correct transcript types from ncRNA to mRNA
            for i, transcript_type in enumerate(gene_data.get("type", [])):
                if transcript_type in ["ncRNA", "transcript"]:
                    gene_data["type"][i] = "mRNA"

            # Update products for mRNA transcripts
            gene_symbol = attrs.get("gene", gene_data.get("name", gene_id))
            for i, product in enumerate(gene_data.get("product", [])):
                if len(gene_data.get("type", [])) > i and gene_data["type"][i] == "mRNA":
                    if gene_symbol and gene_symbol != gene_id:
                        gene_data["product"][i] = f"{gene_symbol} protein"
                    else:
                        gene_data["product"][i] = "hypothetical protein"

            # Transfer functional annotations from gene to transcript level
            _transfer_sgd_functional_annotations(gene_data, attrs)


def _gff_default_parser(gff, fasta, Genes):
    # this is the default general parser to populate the dictionary
    # idea is to go through line by line and parse the records and add to Genes dictionary
    errors = {
        "contig_name": [],
        "columns": [],
        "comments": [],
        "unparsed_attributes": [],
        "no_parent": [],
        "no_id": [],
    }
    idParent = {}
    # Collect introns to generate exon coordinates later
    introns_by_parent = {}  # {parent_id: [(start, end), ...]}
    # Collect UTR introns for proper UTR calculation
    utr_introns_by_parent = (
        {}
    )  # {parent_id: {'5utr': [(start, end), ...], '3utr': [(start, end), ...]}}
    # Collect mRNA feature coordinates for SGD-style parsing
    mrna_coordinates = {}  # {transcript_id: (start, end)}
    # Collect gene attributes for SGD validation
    gene_attributes = {}  # {gene_id: attributes_dict}
    # Collect CDS features for deferred processing (SGD feature order issue)
    deferred_cds = []  # [(line_data, info), ...]
    SeqRecords = fasta2headers(fasta)
    infile, should_close = _open_input_stream(gff)
    try:
        for line in infile:
            line = _decode_line(line)
            if line.startswith("##FASTA"):
                break
            if line.startswith("\n") or line.startswith("\r\n") or line.startswith("#"):
                continue
            line = line.rstrip("\r\n")
            if not line:
                continue
            # skip lines that aren't 9 columns
            if not line.count("\t") == 8:
                errors["columns"].append(line)
                continue
            (
                contig,
                source,
                feature,
                start,
                end,
                score,
                strand,
                phase,
                attributes,
            ) = line.split("\t")
            source = unquote(source)
            feature = unquote(feature)
            if feature not in [
                "gene",
                "pseudogene",
                "ncRNA_gene",
                "rRNA_gene",
                "snoRNA_gene",
                "snRNA_gene",
                "telomerase_RNA_gene",
                "transposable_element_gene",
                "tRNA_gene",
                "mRNA",
                "transcript",
                "exon",
                "CDS",
                "tRNA",
                "ncRNA",
                "snoRNA",
                "snRNA",
                "rRNA",
                "tmRNA",
                "telomerase_RNA",
                "five_prime_UTR",
                "five_prime_utr",
                "five_prime_UTR_intron",
                "three_prime_UTR",
                "three_prime_utr",
                "three_prime_UTR_intron",
                "intron",
                "noncoding_exon",
                "pseudogenic_exon",
            ]:
                continue

            if contig not in SeqRecords:
                errors["contig_name"].append(line)
                continue
            start = int(start)
            end = int(end)
            ID = None
            Parent = None
            Name = None
            Product = None
            GeneFeature = None
            gbkey = None
            info = _parse_gff_attributes(attributes)
            # now can lookup in info dict for values
            ID = unquote(info["ID"]) if "ID" in info else None
            Parent = info.get("Parent", None)
            Name = unquote(info["Name"]) if "Name" in info else None
            if "DBxref" in info:
                DBxref = info.get("DBxref", None)
            elif "Dbxref" in info:
                DBxref = info.get("Dbxref", None)
            elif "dbxref" in info:
                DBxref = info.get("dbxref", None)
            else:
                DBxref = None
            DBxref = _split_unquote(DBxref)
            GO = _split_unquote(info.get("Ontology_term", None))
            ECnum = _split_unquote(info.get("EC_number", None))
            raw_note = info.get("Note", None)
            if not raw_note and "note" in info:
                raw_note = info.get("note")
            Note = _split_unquote(raw_note)
            raw_prod = info.get("Product", None)
            if not raw_prod and "product" in info:
                raw_prod = info.get("product")
            if not raw_prod and "description" in info:
                raw_prod = info.get("description")
            Product = unquote(raw_prod) if raw_prod else None
            raw_syn = info.get("Alias", None)
            if not raw_syn and "gene_synonym" in info:
                raw_syn = info.get("gene_synonym")
            synonyms = _split_unquote(raw_syn)
            gbkey = unquote(info["gbkey"]) if "gbkey" in info else None
            # for error reporting capture unparsed keys
            for attr, value in info.items():
                if attr not in [
                    "ID",
                    "Parent",
                    "Name",
                    "DBxref",
                    "Dbxref",
                    "dbxref",
                    "Ontology_term",
                    "EC_number",
                    "Note",
                    "note",
                    "Product",
                    "product",
                    "description",
                    "Alias",
                    "gbkey",
                    "gene_synonym",
                ]:
                    if attr not in errors["unparsed_attributes"]:
                        errors["unparsed_attributes"].append(attr)
            # now we can do add to dictionary these parsed values
            # genbank gff files are incorrect for tRNA so check if gbkey exists and make up gene on the fly
            if feature in [
                "gene",
                "pseudogene",
                "ncRNA_gene",
                "rRNA_gene",
                "snoRNA_gene",
                "snRNA_gene",
                "telomerase_RNA_gene",
                "transposable_element_gene",
                "tRNA_gene",
            ]:
                if ID not in Genes:
                    if feature == "pseudogene":
                        pseudoFlag = True
                    else:
                        pseudoFlag = False
                    Genes[ID] = {
                        "name": Name,
                        "type": [],
                        "transcript": [],
                        "cds_transcript": [],
                        "protein": [],
                        "5UTR": [],
                        "3UTR": [],
                        "gene_synonym": synonyms,
                        "codon_start": [],
                        "ids": [],
                        "CDS": [],
                        "mRNA": [],
                        "strand": strand,
                        "EC_number": [],
                        "location": (start, end),
                        "contig": contig,
                        "product": [],
                        "source": source,
                        "phase": [],
                        "db_xref": [],
                        "go_terms": [],
                        "note": [],
                        "partialStart": [],
                        "partialStop": [],
                        "pseudo": pseudoFlag,
                    }
                else:
                    if start < Genes[ID]["location"][0]:
                        Genes[ID]["location"] = (start, Genes[ID]["location"][1])
                    if end > Genes[ID]["location"][1]:
                        Genes[ID]["location"] = (Genes[ID]["location"][0], end)
                # Store gene attributes for SGD validation
                gene_attributes[ID] = info
            else:
                if not Parent:
                    errors["no_parent"].append(line)
                    continue
                if feature in [
                    "mRNA",
                    "transcript",
                    "tRNA",
                    "ncRNA",
                    "rRNA",
                    "snRNA",
                    "snoRNA",
                    "tmRNA",
                    "telomerase_RNA",
                ]:
                    Parent = unquote(Parent)
                    # required that we have an ID here, else it not parsable
                    if not ID:
                        if Name:
                            ID = Name
                        else:
                            errors["no_id"].append(line)
                            continue
                    if gbkey and gbkey == "misc_RNA":
                        feature = "ncRNA"
                    if not Product:
                        if feature in ["mRNA", "transcript"]:
                            Product = "hypothetical protein"
                    if Parent not in Genes:
                        Genes[Parent] = {
                            "name": Name,
                            "type": [feature],
                            "transcript": [],
                            "cds_transcript": [],
                            "protein": [],
                            "5UTR": [[]],
                            "3UTR": [[]],
                            "codon_start": [[]],
                            "ids": [ID],
                            "CDS": [[]],
                            "mRNA": [[]],
                            "strand": strand,
                            "location": (start, end),
                            "contig": contig,
                            "product": [Product],
                            "source": source,
                            "phase": [[]],
                            "gene_synonym": synonyms,
                            "db_xref": [DBxref],
                            "go_terms": [GO],
                            "EC_number": [ECnum],
                            "note": [Note],
                            "partialStart": [False],
                            "partialStop": [False],
                            "pseudo": False,
                        }
                    else:
                        Genes[Parent]["ids"].append(ID)
                        Genes[Parent]["mRNA"].append([])
                        Genes[Parent]["CDS"].append([])
                        Genes[Parent]["phase"].append([])
                        Genes[Parent]["5UTR"].append([])
                        Genes[Parent]["3UTR"].append([])
                        Genes[Parent]["codon_start"].append([])
                        Genes[Parent]["partialStart"].append(False)
                        Genes[Parent]["partialStop"].append(False)
                        Genes[Parent]["product"].append(Product)
                        Genes[Parent]["db_xref"].append(DBxref)
                        Genes[Parent]["EC_number"].append(ECnum)
                        Genes[Parent]["gene_synonym"] += synonyms
                        Genes[Parent]["go_terms"].append(GO)
                        Genes[Parent]["note"].append(Note)
                        Genes[Parent]["type"].append(feature)
                        # double check mRNA features are contained in gene coordinates
                        if start < Genes[Parent]["location"][0]:
                            Genes[Parent]["location"] = (
                                start,
                                Genes[Parent]["location"][1],
                            )
                        if end > Genes[Parent]["location"][1]:
                            Genes[Parent]["location"] = (
                                Genes[Parent]["location"][0],
                                end,
                            )
                    if ID not in idParent:
                        idParent[ID] = Parent
                    # Store mRNA feature coordinates for SGD-style parsing
                    mrna_coordinates[ID] = (start, end)
                # treat exon features (including non-standard exon types)
                elif feature in ["exon", "noncoding_exon", "pseudogenic_exon"]:
                    parents = _split_unquote(Parent)
                    for p in parents:
                        GeneFeature = idParent.get(p)
                        if GeneFeature:
                            if GeneFeature not in Genes:
                                Genes[GeneFeature] = {
                                    "name": Name,
                                    "type": [],
                                    "transcript": [],
                                    "cds_transcript": [],
                                    "protein": [],
                                    "5UTR": [[]],
                                    "3UTR": [[]],
                                    "codon_start": [[]],
                                    "ids": [p],
                                    "CDS": [],
                                    "mRNA": [[(start, end)]],
                                    "strand": strand,
                                    "location": None,
                                    "contig": contig,
                                    "product": [],
                                    "source": source,
                                    "phase": [[]],
                                    "db_xref": [],
                                    "go_terms": [],
                                    "EC_number": [],
                                    "note": [],
                                    "partialStart": [False],
                                    "partialStop": [False],
                                    "pseudo": False,
                                    "gene_synonym": synonyms,
                                }
                            else:
                                # determine which transcript this is get index from id
                                i = Genes[GeneFeature]["ids"].index(p)
                                Genes[GeneFeature]["mRNA"][i].append((start, end))
                # treat codings sequence features
                elif feature == "CDS":
                    # Defer CDS processing to handle SGD feature order issues
                    # where CDS features appear before their parent mRNA features
                    deferred_cds.append(
                        {
                            "contig": contig,
                            "source": source,
                            "feature": feature,
                            "start": start,
                            "end": end,
                            "strand": strand,
                            "phase": phase,
                            "Parent": ",".join(_split_unquote(Parent)),
                            "Name": Name,
                            "info": info,
                        }
                    )
                    continue
                # treat 5' UTRs
                elif feature == "five_prime_UTR" or feature == "five_prime_utr":
                    parents = _split_unquote(Parent)
                    for p in parents:
                        GeneFeature = idParent.get(p)
                        if GeneFeature:
                            if GeneFeature not in Genes:
                                Genes[GeneFeature] = {
                                    "name": Name,
                                    "type": [],
                                    "transcript": [],
                                    "cds_transcript": [],
                                    "protein": [],
                                    "5UTR": [[(start, end)]],
                                    "3UTR": [[]],
                                    "codon_start": [[]],
                                    "ids": [p],
                                    "CDS": [],
                                    "mRNA": [[(start, end)]],
                                    "strand": strand,
                                    "location": None,
                                    "contig": contig,
                                    "product": [],
                                    "source": source,
                                    "phase": [[]],
                                    "db_xref": [],
                                    "go_terms": [],
                                    "EC_number": [],
                                    "note": [],
                                    "partialStart": [False],
                                    "partialStop": [False],
                                    "pseudo": False,
                                    "gene_synonym": synonyms,
                                }
                            else:
                                # determine which transcript this is get index from id
                                i = Genes[GeneFeature]["ids"].index(p)
                                Genes[GeneFeature]["5UTR"][i].append((start, end))
                # treat 3' UTR
                elif feature == "three_prime_UTR" or feature == "three_prime_utr":
                    parents = _split_unquote(Parent)
                    for p in parents:
                        GeneFeature = idParent.get(p)
                        if GeneFeature:
                            if GeneFeature not in Genes:
                                Genes[GeneFeature] = {
                                    "name": Name,
                                    "type": [],
                                    "transcript": [],
                                    "cds_transcript": [],
                                    "protein": [],
                                    "5UTR": [[]],
                                    "3UTR": [[(start, end)]],
                                    "codon_start": [[]],
                                    "ids": [p],
                                    "CDS": [],
                                    "mRNA": [[(start, end)]],
                                    "strand": strand,
                                    "location": None,
                                    "contig": contig,
                                    "product": [],
                                    "source": source,
                                    "phase": [[]],
                                    "db_xref": [],
                                    "go_terms": [],
                                    "EC_number": [],
                                    "note": [],
                                    "partialStart": [False],
                                    "partialStop": [False],
                                    "pseudo": False,
                                    "gene_synonym": synonyms,
                                }
                            else:
                                # determine which transcript this is get index from id
                                i = Genes[GeneFeature]["ids"].index(p)
                                Genes[GeneFeature]["3UTR"][i].append((start, end))
                # handle intron features - collect them for later processing
                elif feature == "intron":
                    if Parent:
                        for p in _split_unquote(Parent):
                            if p not in introns_by_parent:
                                introns_by_parent[p] = []
                            introns_by_parent[p].append((start, end))
                # handle UTR intron features - collect them for UTR calculation
                elif feature in ["five_prime_UTR_intron", "three_prime_UTR_intron"]:
                    if Parent:
                        for p in _split_unquote(Parent):
                            if p not in utr_introns_by_parent:
                                utr_introns_by_parent[p] = {"5utr": [], "3utr": []}

                            if feature == "five_prime_UTR_intron":
                                utr_introns_by_parent[p]["5utr"].append((start, end))
                            elif feature == "three_prime_UTR_intron":
                                utr_introns_by_parent[p]["3utr"].append((start, end))
    finally:
        if should_close:
            infile.close()

    # Process introns to generate exon coordinates
    _process_introns_to_exons(Genes, introns_by_parent, idParent, mrna_coordinates)

    # Process deferred CDS features (SGD feature order issue)
    _process_deferred_cds(Genes, deferred_cds, idParent)

    # Post-processing: Handle SGD-style mRNA features without explicit exons
    # If mRNA coordinates are empty but we have mRNA features, use mRNA boundaries as exon coordinates
    _handle_mrna_without_exons(Genes, mrna_coordinates)

    # Calculate UTRs for SGD genes (after mRNA coordinates are populated)
    for gene_id, gene_data in Genes.items():
        for i in range(len(gene_data.get("mRNA", []))):
            # Get transcript ID for this index
            transcript_id = (
                gene_data.get("ids", [None])[i] if i < len(gene_data.get("ids", [])) else None
            )
            utr_introns = utr_introns_by_parent.get(transcript_id, {})
            _calculate_utrs_for_transcript(gene_data, i, utr_introns)

    # SGD-specific validation and correction using so_term_name
    _validate_sgd_gene_models(Genes, gene_attributes)

    return Genes, errors


def _gff_miniprot_parser(gff, fasta, Genes):
    # this is a specific parser for lh3 miniprot gff3 format; contains only mRNA, CDS, and stop_codon
    # CDS features do not have ID=, just Parent; stop_codon just has Parent and Rank
    # idea is to go through line by line and parse the records and add to Genes dictionary
    errors = {
        "contig_name": [],
        "columns": [],
        "comments": [],
        "unparsed_attributes": [],
        "no_parent": [],
        "no_id": [],
    }
    SeqRecords = fasta2headers(fasta)
    parsed_ids = []
    parsed_id_set = set()
    stop_codons = {}
    infile, should_close = _open_input_stream(gff)
    try:
        for line in infile:
            line = _decode_line(line)
            if line.startswith("##FASTA"):
                break
            if line.startswith("\n") or line.startswith("\r\n") or line.startswith("#"):
                continue
            line = line.rstrip("\r\n")
            if not line:
                continue
            # skip lines that aren't 9 columns
            if not line.count("\t") == 8:
                errors["columns"].append(line)
                continue
            (
                contig,
                source,
                feature,
                start,
                end,
                score,
                strand,
                phase,
                attributes,
            ) = line.split("\t")
            source = unquote(source)
            feature = unquote(feature)
            if feature not in [
                "mRNA",
                "CDS",
                "stop_codon",
            ]:
                continue
            if contig not in SeqRecords:
                errors["contig_name"].append(line)
                continue
            start = int(start)
            end = int(end)
            ID = None
            Name = None
            info = _parse_gff_attributes(attributes)
            # now can lookup in info dict for values
            ID = unquote(info["ID"]) if "ID" in info else None
            Parent = unquote(info["Parent"]) if "Parent" in info else None
            Target = unquote(info["Target"]) if "Target" in info else None
            Identity = unquote(info["Identity"]) if "Identity" in info else None
            Positive = unquote(info["Positive"]) if "Positive" in info else None
            Rank = unquote(info["Rank"]) if "Rank" in info else None
            if Target:
                Name = Target.split()[0]
            # for error reporting capture unparsed keys
            for attr, value in info.items():
                if attr not in ["ID", "Parent", "Identity", "Rank", "Positive", "Target"]:
                    if attr not in errors["unparsed_attributes"]:
                        errors["unparsed_attributes"].append(attr)
            if feature in ["mRNA"]:
                if not ID:
                    errors["no_id"].append(line)
                    continue
                if ID not in Genes:
                    if ID not in parsed_id_set:
                        parsed_ids.append(ID)
                        parsed_id_set.add(ID)
                    Genes[ID] = {
                        "name": Name,
                        "type": ["mRNA"],
                        "transcript": [],
                        "cds_transcript": [],
                        "protein": [],
                        "5UTR": [[]],
                        "3UTR": [[]],
                        "gene_synonym": [],
                        "codon_start": [],
                        "ids": [ID],
                        "CDS": [[]],
                        "mRNA": [[]],
                        "strand": strand,
                        "EC_number": [[]],
                        "location": (start, end),
                        "contig": contig,
                        "product": ["miniprot alignment"],
                        "source": source,
                        "phase": [[]],
                        "db_xref": [[]],
                        "go_terms": [[]],
                        "note": [
                            [
                                f"IDENTITY:{Identity}",
                                f"RANK:{Rank}",
                                f"Positive:{Positive}",
                            ]
                        ],
                        "partialStart": [],
                        "partialStop": [],
                        "pseudo": False,
                        "score": [],
                        "target": [],
                    }
                else:
                    if start < Genes[ID]["location"][0]:
                        Genes[ID]["location"] = (start, Genes[ID]["location"][1])
                    if end > Genes[ID]["location"][1]:
                        Genes[ID]["location"] = (Genes[ID]["location"][0], end)
                    Genes[ID]["note"].append(
                        [
                            f"IDENTITY:{Identity}",
                            f"RANK:{Rank}",
                            f"Positive:{Positive}",
                        ]
                    )
            elif feature in ["CDS"]:
                if Parent and Parent in Genes:
                    # determine which transcript this is get index from id
                    i = Genes[Parent]["ids"].index(Parent)
                    Genes[Parent]["CDS"][i].append((start, end))
                    Genes[Parent]["mRNA"][i].append((start, end))
                    try:
                        id_score = round(float(Identity) * 100, 2)
                    except (ValueError, TypeError):
                        id_score = 0.0
                    Genes[Parent]["score"].append(id_score)
                    Genes[Parent]["target"].append(Target)
                    Genes[Parent]["phase"][i].append(_safe_phase(phase))
            elif feature in ["stop_codon"]:
                if Parent:
                    stop_codons.setdefault(Parent, []).append((contig, strand, start, end))
    finally:
        if should_close:
            infile.close()
    for parent in parsed_ids:
        g = Genes[parent]
        i = g["ids"].index(parent)
        cds_list = g["CDS"][i]
        if not cds_list:
            continue
        strand = g["strand"]
        indices = sorted(
            range(len(cds_list)),
            key=lambda idx: cds_list[idx],
            reverse=(strand == "-"),
        )
        g["CDS"][i] = [g["CDS"][i][idx] for idx in indices]
        g["mRNA"][i] = [g["mRNA"][i][idx] for idx in indices]
        g["phase"][i] = [g["phase"][i][idx] for idx in indices]
        if len(g["score"]) == len(cds_list):
            g["score"] = [g["score"][idx] for idx in indices]
        if len(g["target"]) == len(cds_list):
            g["target"] = [g["target"][idx] for idx in indices]
        for s_contig, s_strand, s_start, s_end in stop_codons.get(parent, []):
            if (
                s_contig != g["contig"]
                or s_strand != strand
                or s_start < 1
                or not (0 <= s_end - s_start <= 2)
            ):
                continue
            lo, hi = g["CDS"][i][-1]
            if strand == "+":
                if lo <= s_start and s_end <= hi and s_end == hi:
                    continue
                elif s_start == hi + 1:
                    g["CDS"][i][-1] = (lo, s_end)
                    g["mRNA"][i][-1] = (lo, s_end)
                    g["location"] = (g["location"][0], max(g["location"][1], s_end))
            elif strand == "-":
                if lo <= s_start and s_end <= hi and s_start == lo:
                    continue
                elif s_end + 1 == lo:
                    g["CDS"][i][-1] = (s_start, hi)
                    g["mRNA"][i][-1] = (s_start, hi)
                    g["location"] = (min(g["location"][0], s_start), g["location"][1])
    return Genes, errors


def _gff_alignment_parser(gff, fasta, Genes):
    # this is a specific parser for EVM-like alignment evidence
    # features are effectively mRNA coords linked by identical ID
    # idea is to go through line by line and parse the records and add to Genes dictionary
    errors = {
        "contig_name": [],
        "columns": [],
        "comments": [],
        "unparsed_attributes": [],
        "no_parent": [],
        "no_id": [],
    }
    SeqRecords = fasta2headers(fasta)
    infile, should_close = _open_input_stream(gff)
    try:
        for line in infile:
            line = _decode_line(line)
            if line.startswith("##FASTA"):
                break
            if line.startswith("\n") or line.startswith("\r\n") or line.startswith("#"):
                continue
            line = line.rstrip("\r\n")
            if not line:
                continue
            # skip lines that aren't 9 columns
            if not line.count("\t") == 8:
                errors["columns"].append(line)
                continue
            (
                contig,
                source,
                feature,
                start,
                end,
                score,
                strand,
                phase,
                attributes,
            ) = line.split("\t")
            if contig not in SeqRecords:
                errors["contig_name"].append(line)
                continue
            source = unquote(source)
            feature = unquote(feature)
            start = int(start)
            end = int(end)
            ID = None
            Name = None
            info = _parse_gff_attributes(attributes)
            # now can lookup in info dict for values
            ID = unquote(info["ID"]) if "ID" in info else None
            Target = unquote(info["Target"]) if "Target" in info else None
            if Target:
                Name = Target.split()[0]
            # for error reporting capture unparsed keys
            for attr, value in info.items():
                if attr not in ["ID", "Target"]:
                    if attr not in errors["unparsed_attributes"]:
                        errors["unparsed_attributes"].append(attr)
            if feature in ["cDNA_match", "EST_match", "nucleotide_to_protein_match"]:
                if not ID:
                    errors["no_id"].append(line)
                    continue
                try:
                    num_score = round(float(score), 2)
                except (ValueError, TypeError):
                    num_score = 0.0
                if feature == "nucleotide_to_protein_match":
                    product_name = "protein alignment"
                else:
                    product_name = "transcript alignment"
                if ID not in Genes:
                    Genes[ID] = {
                        "name": Name,
                        "type": ["ncRNA"],
                        "transcript": [],
                        "cds_transcript": [],
                        "protein": [],
                        "5UTR": [[]],
                        "3UTR": [[]],
                        "gene_synonym": [],
                        "codon_start": [],
                        "ids": [ID],
                        "CDS": [[]],
                        "mRNA": [[(start, end)]],
                        "strand": strand,
                        "EC_number": [[]],
                        "location": (start, end),
                        "contig": contig,
                        "product": [product_name],
                        "source": source,
                        "phase": [[]],
                        "db_xref": [[]],
                        "go_terms": [[]],
                        "note": [[]],
                        "partialStart": [],
                        "partialStop": [],
                        "pseudo": False,
                        "score": [num_score],
                        "target": [Target],
                    }
                else:
                    if start < Genes[ID]["location"][0]:
                        Genes[ID]["location"] = (start, Genes[ID]["location"][1])
                    if end > Genes[ID]["location"][1]:
                        Genes[ID]["location"] = (Genes[ID]["location"][0], end)
                    Genes[ID]["mRNA"][0].append((start, end))
                    Genes[ID]["score"].append(num_score)
                    Genes[ID]["target"].append(Target)
    finally:
        if should_close:
            infile.close()
    return Genes, errors


# SGD parser temporarily removed due to implementation issues
def _gff_ncbi_parser(gff, fasta, Genes):
    # this is the default general parser to populate the dictionary
    # idea is to go through line by line and parse the records and add to Genes dictionary
    errors = {
        "contig_name": [],
        "columns": [],
        "comments": [],
        "unparsed_attributes": [],
        "no_parent": [],
        "no_id": [],
    }
    idParent = {}
    # Collect introns to generate exon coordinates later
    introns_by_parent = {}  # {parent_id: [(start, end), ...]}
    SeqRecords = fasta2headers(fasta)
    infile, should_close = _open_input_stream(gff)
    try:
        for line in infile:
            line = _decode_line(line)
            if line.startswith("##FASTA"):
                break
            if line.startswith("\n") or line.startswith("\r\n") or line.startswith("#"):
                continue
            line = line.rstrip("\r\n")
            if not line:
                continue
            # skip lines that aren't 9 columns
            if not line.count("\t") == 8:
                errors["columns"].append(line)
                continue
            (
                contig,
                source,
                feature,
                start,
                end,
                score,
                strand,
                phase,
                attributes,
            ) = line.split("\t")
            source = unquote(source)
            feature = unquote(feature)
            if feature not in [
                "gene",
                "pseudogene",
                "ncRNA_gene",
                "rRNA_gene",
                "snoRNA_gene",
                "snRNA_gene",
                "telomerase_RNA_gene",
                "transposable_element_gene",
                "tRNA_gene",
                "mRNA",
                "transcript",
                "exon",
                "noncoding_exon",
                "pseudogenic_exon",
                "CDS",
                "tRNA",
                "ncRNA",
                "rRNA",
                "snoRNA",
                "snRNA",
                "telomerase_RNA",
                "five_prime_UTR",
                "five_prime_utr",
                "three_prime_UTR",
                "three_prime_utr",
                "intron",
            ]:
                continue
            if contig not in SeqRecords:
                errors["contig_name"].append(line)
                continue
            start = int(start)
            end = int(end)
            ID = None
            Parent = None
            Name = None
            Product = None
            GeneFeature = None
            gbkey = None
            info = _parse_gff_attributes(attributes)
            # now can lookup in info dict for values
            ID = unquote(info["ID"]) if "ID" in info else None
            if ID and ID.startswith(("gene-", "exon-", "rna-", "cds-")):
                ID = ID.split("-", 1)[1]
            Parent = info.get("Parent", None)
            Name = unquote(info["gene"]) if "gene" in info else None
            if "DBxref" in info:
                DBxref = info.get("DBxref", None)
            elif "Dbxref" in info:
                DBxref = info.get("Dbxref", None)
            elif "dbxref" in info:
                DBxref = info.get("dbxref", None)
            else:
                DBxref = None
            DBxref = _split_unquote(DBxref)
            GO = _split_unquote(info.get("Ontology_term", None))
            ECnum = _split_unquote(info.get("EC_number", None))
            raw_note = info.get("Note", None)
            if not raw_note and "note" in info:
                raw_note = info.get("note")
            Note = _split_unquote(raw_note)
            raw_prod = info.get("Product", None)
            if not raw_prod and "product" in info:
                raw_prod = info.get("product")
            if not raw_prod and "description" in info:
                raw_prod = info.get("description")
            Product = unquote(raw_prod) if raw_prod else None
            raw_syn = info.get("Alias", None)
            if not raw_syn and "gene_synonym" in info:
                raw_syn = info.get("gene_synonym")
            synonyms = _split_unquote(raw_syn)
            gbkey = unquote(info["gbkey"]) if "gbkey" in info else None
            # for error reporting capture unparsed keys
            for attr, value in info.items():
                if attr not in [
                    "ID",
                    "Parent",
                    "Name",
                    "DBxref",
                    "Dbxref",
                    "dbxref",
                    "Ontology_term",
                    "EC_number",
                    "Note",
                    "note",
                    "Product",
                    "product",
                    "description",
                    "Alias",
                    "gbkey",
                    "gene_synonym",
                ]:
                    if attr not in errors["unparsed_attributes"]:
                        errors["unparsed_attributes"].append(attr)
            if feature in [
                "gene",
                "pseudogene",
                "ncRNA_gene",
                "rRNA_gene",
                "snoRNA_gene",
                "snRNA_gene",
                "telomerase_RNA_gene",
                "transposable_element_gene",
                "tRNA_gene",
            ]:
                if ID not in Genes:
                    if feature == "pseudogene":
                        pseudoFlag = True
                    else:
                        pseudoFlag = False
                    Genes[ID] = {
                        "name": Name,
                        "type": [],
                        "transcript": [],
                        "cds_transcript": [],
                        "protein": [],
                        "5UTR": [],
                        "3UTR": [],
                        "gene_synonym": synonyms,
                        "codon_start": [],
                        "ids": [],
                        "CDS": [],
                        "mRNA": [],
                        "strand": strand,
                        "EC_number": [],
                        "location": (start, end),
                        "contig": contig,
                        "product": [],
                        "source": source,
                        "phase": [],
                        "db_xref": [],
                        "go_terms": [],
                        "note": [],
                        "partialStart": [],
                        "partialStop": [],
                        "pseudo": pseudoFlag,
                    }
                else:
                    if start < Genes[ID]["location"][0]:
                        Genes[ID]["location"] = (start, Genes[ID]["location"][1])
                    if end > Genes[ID]["location"][1]:
                        Genes[ID]["location"] = (Genes[ID]["location"][0], end)
            else:
                if not Parent:
                    errors["no_parent"].append(line)
                    continue
                parents = []
                for p in _split_unquote(Parent):
                    if p.startswith(("gene-", "rna-")):
                        p = p.split("-", 1)[1]
                    parents.append(p)
                if feature in [
                    "mRNA",
                    "transcript",
                    "tRNA",
                    "ncRNA",
                    "rRNA",
                    "snoRNA",
                    "snRNA",
                    "telomerase_RNA",
                ]:
                    if not ID:
                        if Name:
                            ID = Name
                        else:
                            errors["no_id"].append(line)
                            continue
                    parent_id = parents[0]
                    if gbkey and gbkey == "misc_RNA":
                        feature = "ncRNA"
                    if not Product:
                        if feature in ["mRNA", "transcript"]:
                            Product = "hypothetical protein"
                    if parent_id not in Genes:
                        Genes[parent_id] = {
                            "name": Name,
                            "type": [feature],
                            "transcript": [],
                            "cds_transcript": [],
                            "protein": [],
                            "5UTR": [[]],
                            "3UTR": [[]],
                            "codon_start": [[]],
                            "ids": [ID],
                            "CDS": [[]],
                            "mRNA": [[]],
                            "strand": strand,
                            "location": (start, end),
                            "contig": contig,
                            "product": [Product],
                            "source": source,
                            "phase": [[]],
                            "gene_synonym": synonyms,
                            "db_xref": [DBxref],
                            "go_terms": [GO],
                            "EC_number": [ECnum],
                            "note": [Note],
                            "partialStart": [False],
                            "partialStop": [False],
                            "pseudo": False,
                        }
                    else:
                        Genes[parent_id]["ids"].append(ID)
                        Genes[parent_id]["mRNA"].append([])
                        Genes[parent_id]["CDS"].append([])
                        Genes[parent_id]["phase"].append([])
                        Genes[parent_id]["5UTR"].append([])
                        Genes[parent_id]["3UTR"].append([])
                        Genes[parent_id]["codon_start"].append([])
                        Genes[parent_id]["partialStart"].append(False)
                        Genes[parent_id]["partialStop"].append(False)
                        Genes[parent_id]["product"].append(Product)
                        Genes[parent_id]["db_xref"].append(DBxref)
                        Genes[parent_id]["EC_number"].append(ECnum)
                        Genes[parent_id]["gene_synonym"] += synonyms
                        Genes[parent_id]["go_terms"].append(GO)
                        Genes[parent_id]["note"].append(Note)
                        Genes[parent_id]["type"].append(feature)
                        if start < Genes[parent_id]["location"][0]:
                            Genes[parent_id]["location"] = (
                                start,
                                Genes[parent_id]["location"][1],
                            )
                        if end > Genes[parent_id]["location"][1]:
                            Genes[parent_id]["location"] = (
                                Genes[parent_id]["location"][0],
                                end,
                            )
                    if ID not in idParent:
                        idParent[ID] = parent_id
                # treat exon features (including non-standard exon types)
                elif feature in ["exon", "noncoding_exon", "pseudogenic_exon"]:
                    for p in parents:
                        GeneFeature = idParent.get(p)
                        if GeneFeature:
                            if GeneFeature not in Genes:
                                Genes[GeneFeature] = {
                                    "name": Name,
                                    "type": [],
                                    "transcript": [],
                                    "cds_transcript": [],
                                    "protein": [],
                                    "5UTR": [[]],
                                    "3UTR": [[]],
                                    "codon_start": [[]],
                                    "ids": [p],
                                    "CDS": [],
                                    "mRNA": [[(start, end)]],
                                    "strand": strand,
                                    "location": None,
                                    "contig": contig,
                                    "product": [],
                                    "source": source,
                                    "phase": [[]],
                                    "db_xref": [],
                                    "go_terms": [],
                                    "EC_number": [],
                                    "note": [],
                                    "partialStart": [False],
                                    "partialStop": [False],
                                    "pseudo": False,
                                    "gene_synonym": synonyms,
                                }
                            else:
                                i = Genes[GeneFeature]["ids"].index(p)
                                Genes[GeneFeature]["mRNA"][i].append((start, end))
                # treat coding sequence features
                elif feature == "CDS":
                    for p in parents:
                        GeneFeature = idParent.get(p)
                        if GeneFeature:
                            if GeneFeature not in Genes:
                                Genes[GeneFeature] = {
                                    "name": Name,
                                    "type": [],
                                    "transcript": [],
                                    "cds_transcript": [],
                                    "protein": [],
                                    "5UTR": [[]],
                                    "3UTR": [[]],
                                    "codon_start": [[]],
                                    "ids": [p],
                                    "CDS": [[(start, end)]],
                                    "mRNA": [],
                                    "strand": strand,
                                    "location": None,
                                    "contig": contig,
                                    "product": [],
                                    "source": source,
                                    "phase": [[_safe_phase(phase)]],
                                    "db_xref": [DBxref],
                                    "go_terms": [],
                                    "EC_number": [],
                                    "note": [],
                                    "partialStart": [False],
                                    "partialStop": [False],
                                    "pseudo": False,
                                    "gene_synonym": synonyms,
                                }
                            else:
                                i = Genes[GeneFeature]["ids"].index(p)
                                Genes[GeneFeature]["CDS"][i].append((start, end))
                                if DBxref:
                                    for dbx in DBxref:
                                        if dbx not in Genes[GeneFeature]["db_xref"][i]:
                                            Genes[GeneFeature]["db_xref"][i].append(dbx)
                                Genes[GeneFeature]["phase"][i].append(_safe_phase(phase))
                # treat 5' UTRs
                elif feature == "five_prime_UTR" or feature == "five_prime_utr":
                    for p in parents:
                        GeneFeature = idParent.get(p)
                        if GeneFeature:
                            if GeneFeature not in Genes:
                                Genes[GeneFeature] = {
                                    "name": Name,
                                    "type": [],
                                    "transcript": [],
                                    "cds_transcript": [],
                                    "protein": [],
                                    "5UTR": [[(start, end)]],
                                    "3UTR": [[]],
                                    "codon_start": [[]],
                                    "ids": [p],
                                    "CDS": [],
                                    "mRNA": [[(start, end)]],
                                    "strand": strand,
                                    "location": None,
                                    "contig": contig,
                                    "product": [],
                                    "source": source,
                                    "phase": [[]],
                                    "db_xref": [],
                                    "go_terms": [],
                                    "EC_number": [],
                                    "note": [],
                                    "partialStart": [False],
                                    "partialStop": [False],
                                    "pseudo": False,
                                    "gene_synonym": synonyms,
                                }
                            else:
                                i = Genes[GeneFeature]["ids"].index(p)
                                Genes[GeneFeature]["5UTR"][i].append((start, end))
                # treat 3' UTR
                elif feature == "three_prime_UTR" or feature == "three_prime_utr":
                    for p in parents:
                        GeneFeature = idParent.get(p)
                        if GeneFeature:
                            if GeneFeature not in Genes:
                                Genes[GeneFeature] = {
                                    "name": Name,
                                    "type": [],
                                    "transcript": [],
                                    "cds_transcript": [],
                                    "protein": [],
                                    "5UTR": [[]],
                                    "3UTR": [[(start, end)]],
                                    "codon_start": [[]],
                                    "ids": [p],
                                    "CDS": [],
                                    "mRNA": [[(start, end)]],
                                    "strand": strand,
                                    "location": None,
                                    "contig": contig,
                                    "product": [],
                                    "source": source,
                                    "phase": [[]],
                                    "db_xref": [],
                                    "go_terms": [],
                                    "EC_number": [],
                                    "note": [],
                                    "partialStart": [False],
                                    "partialStop": [False],
                                    "pseudo": False,
                                    "gene_synonym": synonyms,
                                }
                            else:
                                i = Genes[GeneFeature]["ids"].index(p)
                                Genes[GeneFeature]["3UTR"][i].append((start, end))
                # handle intron features - collect them for later processing
                elif feature == "intron":
                    for p in parents:
                        introns_by_parent.setdefault(p, []).append((start, end))
    finally:
        if should_close:
            infile.close()

    # Process introns to generate exon coordinates
    _process_introns_to_exons(Genes, introns_by_parent, idParent, {})

    return Genes, errors


def validate_models(annotation, fadict, logger=sys.stderr.write, table=1, gap_filter=False):
    if hasattr(logger, "info"):
        log = logger.info
    elif callable(logger):
        log = logger
    else:
        log = sys.stderr.write
    # loop through and make sure CDS and exons are properly sorted and codon_start is correct, translate to protein space
    # try to use multithreading here, not sure its necessary but new syntax for me with concurrent
    results = []
    with concurrent.futures.ThreadPoolExecutor() as executor:
        for k, v in list(annotation.items()):
            results.append(
                executor.submit(
                    validate_and_translate_models,
                    k,
                    v,
                    fadict,
                    gap_filter=gap_filter,
                    table=table,
                    logger=logger,
                )
            )
            # check, update = validate_and_translate_models(v, SeqRecords, gap_filter=gap_filter, table=table, logger=logger)
    # pass the updates back to the main dictionary
    for r in results:
        gene, update = r.result()
        for key, value in update.items():
            annotation[gene][key] = value
        # some assertion statements here to ensure parsing is correct
        assert_lengths_fail = []
        for z in [
            "type",
            "mRNA",
            "CDS",
            "codon_start",
            "phase",
            "5UTR",
            "3UTR",
            "protein",
            "transcript",
            "cds_transcript",
            "partialStart",
            "partialStop",
            "product",
        ]:
            if len(annotation[gene]["ids"]) != len(annotation[gene][z]):
                assert_lengths_fail.append((z, annotation[gene][z], len(annotation[gene][z])))
        if len(assert_lengths_fail) > 0:
            log(
                "ERROR in parsing gene {}\n{}\n{}\n".format(
                    gene, assert_lengths_fail, annotation[gene]
                )
            )
            raise SystemExit(1)
    return annotation


def validate_and_translate_models(
    k, v, SeqRecords, gap_filter=False, table=1, logger=sys.stderr.write
):
    if hasattr(logger, "info"):
        log = logger.info
    elif callable(logger):
        log = logger
    else:
        log = sys.stderr.write
    # take the Genes dictionary and validate gene models
    # loop through and make sure CDS and exons are properly sorted and codon_start is correct, translate to protein space
    # return sorted mRNA, sorted CDS, transcripts, translations, proper phase
    results = {
        "gene_synonym": [],
        "location": v["location"],
        "mRNA": [],
        "CDS": [],
        "protein": [],
        "transcript": [],
        "cds_transcript": [],
        "codon_start": [],
        "partialStart": [],
        "partialStop": [],
        "type": [],
        "phase": [],
    }
    assert len(v["ids"]) == len(v["type"])
    for i in range(0, len(v["ids"])):
        if v["type"][i] in [
            "mRNA",
            "tRNA",
            "ncRNA",
            "rRNA",
            "transcript",
            "snoRNA",
            "snRNA",
            "tmRNA",
            "telomerase_RNA",
        ]:
            exon_indices = sorted(
                range(len(v["mRNA"][i])),
                key=lambda idx: v["mRNA"][i][idx][0],
                reverse=(v["strand"] != "+"),
            )
            sortedExons = [v["mRNA"][i][idx] for idx in exon_indices]
            if i == 0 and len(v["ids"]) == 1:
                if (
                    "target" in v
                    and isinstance(v["target"], list)
                    and len(v["target"]) == len(v["mRNA"][0])
                ):
                    results["target"] = [v["target"][idx] for idx in exon_indices]
                if (
                    "score" in v
                    and isinstance(v["score"], list)
                    and len(v["score"]) == len(v["mRNA"][0])
                ):
                    results["score"] = [v["score"][idx] for idx in exon_indices]
            mrnaSeq = getSeqRegions(SeqRecords, v["contig"], sortedExons)
            if gap_filter:
                mrnaSeq, sortedExons = start_end_gap(mrnaSeq, sortedExons, strand=v["strand"])
            results["mRNA"].append(sortedExons)
            results["transcript"].append(mrnaSeq)
        if v["type"][i] in ["mRNA", "transcript"]:
            if not v["CDS"][i]:
                results["CDS"].append([])
                results["type"].append("ncRNA")
                results["protein"].append(None)
                results["cds_transcript"].append(None)
                results["codon_start"].append(None)
                results["partialStart"].append(None)
                results["partialStop"].append(None)
                results["phase"].append([])
            else:
                # Sort CDS and phase together to maintain correspondence
                results["type"].append("mRNA")
                cds_phase_pairs = list(zip(v["CDS"][i], v["phase"][i]))
                if v["strand"] == "+":
                    sorted_pairs = sorted(cds_phase_pairs, key=lambda pair: pair[0][0])
                else:
                    sorted_pairs = sorted(
                        cds_phase_pairs, key=lambda pair: pair[0][0], reverse=True
                    )

                # Unzip the sorted pairs
                sortedCDS = [pair[0] for pair in sorted_pairs]
                sortedPhase = [pair[1] for pair in sorted_pairs]

                # get the codon_start from the first CDS phase + 1
                cdsSeq = getSeqRegions(SeqRecords, v["contig"], sortedCDS)
                if gap_filter:
                    orig_cds_len = len(sortedCDS)
                    orig_phase0 = sortedPhase[0] if sortedPhase else 0
                    left_n = len(cdsSeq) - len(cdsSeq.lstrip("Nn"))
                    trimmed_left_seq = cdsSeq[left_n:]
                    right_n = len(trimmed_left_seq) - len(trimmed_left_seq.rstrip("Nn"))
                    cdsSeq, trimmedCDS = start_end_gap(cdsSeq, sortedCDS, strand=v["strand"])
                    if len(trimmedCDS) != orig_cds_len:
                        asc_orig = sorted(sortedCDS, key=lambda tup: tup[0])
                        rem_l = left_n
                        drop_left = 0
                        for s, e in asc_orig:
                            el = e - s + 1
                            if rem_l >= el:
                                drop_left += 1
                                rem_l -= el
                            else:
                                break
                        rem_r = right_n
                        drop_right = 0
                        for s, e in reversed(asc_orig):
                            el = e - s + 1
                            if rem_r >= el:
                                drop_right += 1
                                rem_r -= el
                            else:
                                break
                        if v["strand"] == "-":
                            drop_5p, drop_3p = drop_right, drop_left
                        else:
                            drop_5p, drop_3p = drop_left, drop_right
                        end_idx = len(sortedPhase) - drop_3p if drop_3p else len(sortedPhase)
                        sortedPhase = sortedPhase[drop_5p:end_idx]
                    stripped_5p = right_n if v["strand"] == "-" else left_n
                    if stripped_5p and sortedPhase and sortedPhase[0] != "?":
                        sortedPhase = [(int(orig_phase0) - stripped_5p) % 3] + sortedPhase[1:]
                    sortedCDS = trimmedCDS
                protSeq, codon_start = (None,) * 2
                if (
                    "?" in sortedPhase
                ):  # dont know the phase -- malformed GFF3, try to find best CDS
                    translateResults = []
                    for y in [1, 2, 3]:
                        protSeq = translate(cdsSeq, v["strand"], y - 1, table=table)
                        numStops = protSeq.count("*")
                        if protSeq and protSeq[-1] == "*":
                            numStops -= 1
                        translateResults.append((y, numStops, protSeq))
                    sortedResults = sorted(translateResults, key=lambda tup: tup[1])
                    codon_start = sortedResults[0][0]
                    protSeq = sortedResults[0][2]
                    resolved_phase = codon_start - 1
                    new_phases = []
                    for s, e in sortedCDS:
                        new_phases.append(resolved_phase)
                        resolved_phase = (resolved_phase - (e - s + 1)) % 3
                    sortedPhase = new_phases
                else:
                    try:
                        codon_start = int(sortedPhase[0]) + 1
                    except IndexError:
                        # Default to 1 if index is out of range
                        codon_start = 1
                    # translate and get protein sequence
                    protSeq = translate(cdsSeq, v["strand"], codon_start - 1, table=table)
                results["codon_start"].append(codon_start)
                if codon_start > 1:
                    if v["strand"] == "+":
                        cdsSeq = cdsSeq[codon_start - 1 :]
                    elif v["strand"] == "-":
                        endTrunc = len(cdsSeq) - (codon_start - 1)
                        cdsSeq = cdsSeq[0:endTrunc]
                    else:
                        log(f"ERROR nonsensical strand ({v['strand']}) for gene {v['ids'][i]}")
                results["cds_transcript"].append(cdsSeq)
                results["CDS"].append(sortedCDS)
                results["phase"].append(sortedPhase)
                results["protein"].append(protSeq)
                if protSeq:
                    if protSeq.endswith("*"):
                        results["partialStop"].append(False)
                    else:
                        results["partialStop"].append(True)
                    if codon_start == 1 and protSeq.startswith("M"):
                        results["partialStart"].append(False)
                    else:
                        results["partialStart"].append(True)
                    if protSeq.rstrip("*").count("*") > 0:
                        results["pseudo"] = True
                else:
                    results["partialStop"].append(True)
                    results["partialStart"].append(True)
        else:
            results["CDS"].append([])
            results["phase"].append([])
            results["type"].append(v["type"][i])
            results["codon_start"].append(None)
            results["partialStart"].append(None)
            results["partialStop"].append(None)
            results["protein"].append(None)
            results["cds_transcript"].append(None)
    # since its possible updated the mRNA/CDS fields, double check that gene coordinates are ok
    all_mRNA_coords = [item for sublist in results["mRNA"] for item in sublist]
    if all_mRNA_coords:
        results["location"] = (
            min(all_mRNA_coords, key=lambda item: item[0])[0],
            max(all_mRNA_coords, key=lambda item: item[1])[1],
        )
    # preserve and deduplicate gene synonyms (including single-entry lists)
    if v.get("gene_synonym"):
        results["gene_synonym"] = list(dict.fromkeys(v["gene_synonym"]))
    return (k, results)


def _detect_format(gff):
    # this is incomplete search, but sniff if this is an NCBI GFF3 record
    parser = _gff_default_parser
    _format = "default"
    infile, should_close = _open_input_stream(gff)
    try:
        for line in infile:
            line = _decode_line(line)
            if not line.strip():
                continue
            if line.startswith("#"):
                if "!processor NCBI annotwriter" in line:
                    parser = _gff_ncbi_parser
                    _format = "ncbi"
            else:
                break
    finally:
        if should_close:
            infile.close()
    return parser, _format


def _detect_gtf_format(gff):
    # Detect GTF flavor (default, genemark, jgi)
    parser = _gtf_default_parser
    _format = "default"
    infile, should_close = _open_input_stream(gff)
    features = set()
    has_jgi_attrs = False
    has_std_attrs = False
    try:
        seen = 0
        for line in infile:
            line = _decode_line(line)
            if line.startswith("#") or not line.strip():
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) != 9:
                continue
            features.add(cols[2])
            attrs = _parse_gtf_attributes(cols[8])
            if "transcriptId" in attrs or "proteinId" in attrs:
                has_jgi_attrs = True
            if "gene_id" in attrs or "transcript_id" in attrs:
                has_std_attrs = True
            if "name" in attrs and not has_std_attrs:
                has_jgi_attrs = True
            seen += 1
            if seen >= 1000:
                break
    finally:
        if should_close:
            infile.close()
    if has_jgi_attrs and not has_std_attrs:
        parser = _gtf_jgi_parser
        _format = "jgi"
    elif "exon" not in features and "CDS" in features:
        parser = _gtf_genemark_parser
        _format = "genemark"
    return parser, _format


def _clean_ncbi_names(annot):
    Clean = {}
    for k, v in annot.items():
        new_ids = []
        for i, x in enumerate(v["ids"]):
            new_ids.append("{}-T{}".format(k, i + 1))
        v["ids"] = new_ids
        Clean[k] = v
    return Clean


def _longest_orf(annot, fadict, minlen=50, table=1):
    # this is for alignment phasing, where we go through each gene
    # and see if can find full length coding region
    start_codons = set(codon_table[table]["start"])
    stop_codons = {codon for codon, aa in codon_table[table]["table"].items() if aa == "*"}
    Clean = {}
    for k, v in annot.items():
        if not v.get("mRNA") or not v["mRNA"][0]:
            v["partialStart"] = [False]
            v["partialStop"] = [False]
            Clean[k] = v
            continue
        if v["strand"] == "+":
            sortedExons = sorted(v["mRNA"][0], key=lambda tup: tup[0])
        else:
            sortedExons = sorted(v["mRNA"][0], key=lambda tup: tup[0], reverse=True)
        mrnaSeq = getSeqRegions(fadict, v["contig"], sortedExons)
        if v["strand"] == "-":
            searchSeq = RevComp(mrnaSeq).upper()
        else:
            searchSeq = mrnaSeq.upper()
        # Frame-wise linear scan finds overlapping ORFs across all 3 frames in O(L)
        seq_len = len(searchSeq)
        best_start = None
        best_end = None
        best_len = 0
        for frame in (0, 1, 2):
            orf_start = None
            for pos in range(frame, seq_len - 2, 3):
                codon = searchSeq[pos : pos + 3]
                if orf_start is None:
                    if codon in start_codons:
                        orf_start = pos
                elif codon in stop_codons:
                    orf_end = pos + 3
                    orf_len = orf_end - orf_start
                    if orf_len > best_len:
                        best_start = orf_start
                        best_end = orf_end
                        best_len = orf_len
                    orf_start = None
        # Check if longest ORF meets minimum protein length criterion
        if best_start is not None and best_len > minlen * 3:
            longestORF = searchSeq[best_start:best_end]
            if v["strand"] == "-":
                longestORF = RevComp(longestORF)
                sortedExons = sorted(v["mRNA"][0], key=lambda tup: tup[0])
                left_pos = seq_len - best_end
            else:
                left_pos = best_start
            # map the coords
            CDS = []
            cov = 0
            lenOrf = len(longestORF)
            c = 0
            start_pos = None
            for s, e in sortedExons:
                gap_len = e - s + 1
                last = c
                c += gap_len
                if c > left_pos:
                    start_pos = s + left_pos - last
                    break
            if start_pos is not None:
                for s, f in sortedExons:
                    if s <= start_pos <= f:
                        if (start_pos + lenOrf - 1) <= f:
                            CDS.append((start_pos, (start_pos + lenOrf - 1)))
                            break
                        else:
                            CDS.append((start_pos, f))
                            cov += f - start_pos + 1
                    elif len(CDS) > 0:
                        if cov < lenOrf:
                            remainder = lenOrf - cov
                            if (f - s + 1) <= remainder:
                                CDS.append((s, f))
                                cov += f - s + 1
                            else:
                                CDS.append((s, s + remainder - 1))
                                break
            cdsSeq = getSeqRegions(fadict, v["contig"], CDS) if CDS else ""
            if CDS and cdsSeq.upper() == longestORF.upper():
                v["type"] = ["mRNA"]
                if v["strand"] == "+":
                    sorted_cds = sorted(CDS, key=lambda tup: tup[0])
                else:
                    sorted_cds = sorted(CDS, key=lambda tup: tup[0], reverse=True)
                v["CDS"] = [sorted_cds]
                phases = []
                cur_phase = 0
                for cs, ce in sorted_cds:
                    phases.append(cur_phase)
                    cur_phase = (cur_phase - (ce - cs + 1)) % 3
                v["phase"] = [phases]
                v["partialStart"] = [False]
                v["partialStop"] = [False]
                Clean[k] = v
            else:
                v["partialStart"] = [False]
                v["partialStop"] = [False]
                Clean[k] = v
        else:
            v["partialStart"] = [False]
            v["partialStop"] = [False]
            Clean[k] = v
    return Clean


def _gtf_default_parser(gtf, fasta, Genes, gtf_format="default"):
    # General GTF parser supporting standard gene/transcript/exon/CDS/UTR/stop_codon records
    errors = {
        "contig_name": [],
        "columns": [],
        "comments": [],
        "unparsed_attributes": [],
        "no_parent": [],
        "no_id": [],
    }
    idParent = {}
    stop_codons = {}
    SeqRecords = fasta2headers(fasta)
    infile, should_close = _open_input_stream(gtf)
    try:
        for line in infile:
            line = _decode_line(line)
            if line.startswith("##FASTA"):
                break
            if line.startswith("\n") or line.startswith("\r\n") or line.startswith("#"):
                continue
            line = line.rstrip("\r\n")
            if not line:
                continue
            if not line.count("\t") == 8:
                errors["columns"].append(line)
                continue
            (
                contig,
                source,
                feature,
                start,
                end,
                score,
                strand,
                phase,
                attributes,
            ) = line.split("\t")
            source = unquote(source)
            feature = unquote(feature)
            if feature not in [
                "gene",
                "transcript",
                "mRNA",
                "exon",
                "noncoding_exon",
                "pseudogenic_exon",
                "CDS",
                "stop_codon",
                "three_prime_utr",
                "five_prime_utr",
                "5UTR",
                "3UTR",
            ]:
                continue
            if contig not in SeqRecords:
                errors["contig_name"].append(line)
                continue
            start = int(start)
            end = int(end)
            info = _parse_gtf_attributes(attributes)

            def _ensure_gtf_transcript(gene_id, tx_id, tx_type="mRNA", product=None, name=None):
                if gene_id not in Genes:
                    Genes[gene_id] = {
                        "name": name,
                        "type": [tx_type],
                        "transcript": [],
                        "cds_transcript": [],
                        "protein": [],
                        "5UTR": [[]],
                        "3UTR": [[]],
                        "codon_start": [[]],
                        "ids": [tx_id],
                        "CDS": [[]],
                        "mRNA": [[]],
                        "strand": strand,
                        "location": (start, end),
                        "contig": contig,
                        "product": [product],
                        "source": source,
                        "phase": [[]],
                        "gene_synonym": [],
                        "db_xref": [[]],
                        "go_terms": [[]],
                        "EC_number": [[]],
                        "note": [[]],
                        "partialStart": [False],
                        "partialStop": [False],
                        "pseudo": False,
                    }
                    idParent[tx_id] = gene_id
                    return 0
                if tx_id not in Genes[gene_id]["ids"]:
                    Genes[gene_id]["ids"].append(tx_id)
                    Genes[gene_id]["mRNA"].append([])
                    Genes[gene_id]["CDS"].append([])
                    Genes[gene_id]["phase"].append([])
                    Genes[gene_id]["5UTR"].append([])
                    Genes[gene_id]["3UTR"].append([])
                    Genes[gene_id]["codon_start"].append([])
                    Genes[gene_id]["partialStart"].append(False)
                    Genes[gene_id]["partialStop"].append(False)
                    Genes[gene_id]["product"].append(product)
                    Genes[gene_id]["db_xref"].append([])
                    Genes[gene_id]["EC_number"].append([])
                    Genes[gene_id]["go_terms"].append([])
                    Genes[gene_id]["note"].append([])
                    Genes[gene_id]["type"].append(tx_type)
                    idParent[tx_id] = gene_id
                loc = Genes[gene_id].get("location")
                if loc is None:
                    Genes[gene_id]["location"] = (start, end)
                else:
                    Genes[gene_id]["location"] = (min(loc[0], start), max(loc[1], end))
                return Genes[gene_id]["ids"].index(tx_id)

            if feature == "gene":
                ID = info.get("gene_id", None)
                Name = info.get("gene_name", None)
                feature_type = info.get("gene_biotype", None)
                if not ID:
                    errors["no_id"].append(line)
                    continue
                if ID not in Genes:
                    Genes[ID] = {
                        "name": Name,
                        "type": [],
                        "transcript": [],
                        "cds_transcript": [],
                        "protein": [],
                        "5UTR": [],
                        "3UTR": [],
                        "gene_synonym": [],
                        "codon_start": [],
                        "ids": [],
                        "CDS": [],
                        "mRNA": [],
                        "strand": strand,
                        "EC_number": [],
                        "location": (start, end),
                        "contig": contig,
                        "product": [],
                        "source": source,
                        "phase": [],
                        "db_xref": [],
                        "go_terms": [],
                        "note": [],
                        "partialStart": [],
                        "partialStop": [],
                        "pseudo": feature_type == "pseudogene",
                    }
                else:
                    loc = Genes[ID]["location"]
                    Genes[ID]["location"] = (min(loc[0], start), max(loc[1], end))
            elif feature in ["mRNA", "transcript"]:
                ID = info.get("transcript_id", None)
                Parent = info.get("gene_id", None)
                Name = info.get("transcript_name", None)
                feature_type = info.get("transcript_biotype", None)
                if not ID or not Parent:
                    errors["no_id" if not ID else "no_parent"].append(line)
                    continue
                if feature_type == "protein_coding":
                    Product = "hypothetical protein"
                    display_feature = "mRNA"
                elif feature_type in ["ncRNA", "tRNA"]:
                    display_feature = feature_type
                    Product = "hypothetical {}".format(feature_type)
                else:
                    display_feature = feature
                    Product = "hypothetical protein" if feature == "mRNA" else None
                _ensure_gtf_transcript(
                    Parent, ID, tx_type=display_feature, product=Product, name=Name
                )
            elif feature in ["exon", "noncoding_exon", "pseudogenic_exon"]:
                Parent = info.get("transcript_id", None)
                if not Parent:
                    continue
                for p in [x.strip() for x in Parent.split(",") if x.strip()]:
                    GeneFeature = idParent.get(p) or info.get("gene_id") or info.get("name")
                    if GeneFeature:
                        idx = _ensure_gtf_transcript(
                            GeneFeature,
                            p,
                            tx_type="mRNA",
                            product="hypothetical protein",
                            name=info.get("gene_name"),
                        )
                        Genes[GeneFeature]["mRNA"][idx].append((start, end))
            elif feature == "CDS":
                Parent = info.get("transcript_id", None)
                if not Parent:
                    continue
                for p in [x.strip() for x in Parent.split(",") if x.strip()]:
                    GeneFeature = idParent.get(p) or info.get("gene_id") or info.get("name")
                    if GeneFeature:
                        idx = _ensure_gtf_transcript(
                            GeneFeature,
                            p,
                            tx_type="mRNA",
                            product="hypothetical protein",
                            name=info.get("gene_name"),
                        )
                        Genes[GeneFeature]["CDS"][idx].append((start, end))
                        Genes[GeneFeature]["phase"][idx].append(_safe_phase(phase))
            elif feature in ["five_prime_utr", "5UTR"]:
                Parent = info.get("transcript_id", None)
                if not Parent:
                    continue
                for p in [x.strip() for x in Parent.split(",") if x.strip()]:
                    GeneFeature = idParent.get(p) or info.get("gene_id") or info.get("name")
                    if GeneFeature:
                        idx = _ensure_gtf_transcript(
                            GeneFeature,
                            p,
                            tx_type="mRNA",
                            product="hypothetical protein",
                            name=info.get("gene_name"),
                        )
                        Genes[GeneFeature]["5UTR"][idx].append((start, end))
            elif feature in ["three_prime_utr", "3UTR"]:
                Parent = info.get("transcript_id", None)
                if not Parent:
                    continue
                for p in [x.strip() for x in Parent.split(",") if x.strip()]:
                    GeneFeature = idParent.get(p) or info.get("gene_id") or info.get("name")
                    if GeneFeature:
                        idx = _ensure_gtf_transcript(
                            GeneFeature,
                            p,
                            tx_type="mRNA",
                            product="hypothetical protein",
                            name=info.get("gene_name"),
                        )
                        Genes[GeneFeature]["3UTR"][idx].append((start, end))
            elif feature == "stop_codon":
                Parent = info.get("transcript_id", None)
                if Parent:
                    for p in [x.strip() for x in Parent.split(",") if x.strip()]:
                        stop_codons.setdefault(p, []).append((contig, strand, start, end))
    finally:
        if should_close:
            infile.close()

    # Reconcile stop_codon rows and ensure mRNA exons exist when only CDS rows were present
    for tx_id, gene_id in idParent.items():
        if gene_id not in Genes:
            continue
        g = Genes[gene_id]
        if tx_id not in g["ids"]:
            continue
        idx = g["ids"].index(tx_id)
        if not g["mRNA"][idx] and g["CDS"][idx]:
            g["mRNA"][idx] = list(g["CDS"][idx])
        if tx_id in stop_codons:
            _reconcile_stop_codons_for_transcript(g, idx, stop_codons[tx_id])
        # Append UTR exons if transcript had only CDS+UTR rows (e.g. dict2gtf output)
        if g["CDS"][idx]:
            all_utrs = g["5UTR"][idx] + g["3UTR"][idx]
            if all_utrs and len(g["mRNA"][idx]) == len(g["CDS"][idx]):
                g["mRNA"][idx] = list(g["CDS"][idx]) + list(all_utrs)
                loc = g["location"]
                u_min = min(u[0] for u in all_utrs)
                u_max = max(u[1] for u in all_utrs)
                g["location"] = (min(loc[0], u_min), max(loc[1], u_max))

    return Genes, errors


def _gtf_genemark_parser(gtf, fasta, Genes, gtf_format="genemark"):
    # Parser for GeneMark GTF (and CDS-only GTF files such as dict2gtf output)
    errors = {
        "contig_name": [],
        "columns": [],
        "comments": [],
        "unparsed_attributes": [],
        "no_parent": [],
        "no_id": [],
    }
    idParent = {}
    stop_codons = {}
    SeqRecords = fasta2headers(fasta)
    infile, should_close = _open_input_stream(gtf)
    try:
        for line in infile:
            line = _decode_line(line)
            if line.startswith("##FASTA"):
                break
            if line.startswith("\n") or line.startswith("\r\n") or line.startswith("#"):
                continue
            line = line.rstrip("\r\n")
            if not line:
                continue
            if not line.count("\t") == 8:
                errors["columns"].append(line)
                continue
            (
                contig,
                source,
                feature,
                start,
                end,
                score,
                strand,
                phase,
                attributes,
            ) = line.split("\t")
            source = unquote(source)
            if source == "GeneMark.hmm3":
                source = "genemark"
            feature = unquote(feature)
            if feature not in [
                "gene",
                "transcript",
                "mRNA",
                "exon",
                "CDS",
                "start_codon",
                "stop_codon",
                "three_prime_utr",
                "five_prime_utr",
                "5UTR",
                "3UTR",
            ]:
                continue
            if contig not in SeqRecords:
                errors["contig_name"].append(line)
                continue
            start = int(start)
            end = int(end)
            info = _parse_gtf_attributes(attributes)

            def _ensure_gm_transcript(gene_id, tx_id, display_feature="mRNA", name=None):
                product = "hypothetical protein"
                if gene_id not in Genes:
                    Genes[gene_id] = {
                        "name": name,
                        "type": [display_feature],
                        "transcript": [],
                        "cds_transcript": [],
                        "protein": [],
                        "5UTR": [[]],
                        "3UTR": [[]],
                        "codon_start": [[]],
                        "ids": [tx_id],
                        "CDS": [[]],
                        "mRNA": [[]],
                        "strand": strand,
                        "location": (start, end),
                        "contig": contig,
                        "product": [product],
                        "source": source,
                        "phase": [[]],
                        "gene_synonym": [],
                        "db_xref": [[]],
                        "go_terms": [[]],
                        "EC_number": [[]],
                        "note": [[]],
                        "partialStart": [False],
                        "partialStop": [False],
                        "pseudo": False,
                    }
                    idParent[tx_id] = gene_id
                    return 0
                if tx_id not in Genes[gene_id]["ids"]:
                    Genes[gene_id]["ids"].append(tx_id)
                    Genes[gene_id]["mRNA"].append([])
                    Genes[gene_id]["CDS"].append([])
                    Genes[gene_id]["phase"].append([])
                    Genes[gene_id]["5UTR"].append([])
                    Genes[gene_id]["3UTR"].append([])
                    Genes[gene_id]["codon_start"].append([])
                    Genes[gene_id]["partialStart"].append(False)
                    Genes[gene_id]["partialStop"].append(False)
                    Genes[gene_id]["product"].append(product)
                    Genes[gene_id]["db_xref"].append([])
                    Genes[gene_id]["EC_number"].append([])
                    Genes[gene_id]["go_terms"].append([])
                    Genes[gene_id]["note"].append([])
                    Genes[gene_id]["type"].append(display_feature)
                    idParent[tx_id] = gene_id
                loc = Genes[gene_id].get("location")
                if loc is None:
                    Genes[gene_id]["location"] = (start, end)
                else:
                    Genes[gene_id]["location"] = (min(loc[0], start), max(loc[1], end))
                return Genes[gene_id]["ids"].index(tx_id)

            if feature == "gene":
                ID = info.get("gene_id", None)
                Name = info.get("gene_name", None)
                feature_type = info.get("gene_biotype", None)
                if not ID:
                    errors["no_id"].append(line)
                    continue
                if ID not in Genes:
                    Genes[ID] = {
                        "name": Name,
                        "type": [],
                        "transcript": [],
                        "cds_transcript": [],
                        "protein": [],
                        "5UTR": [],
                        "3UTR": [],
                        "gene_synonym": [],
                        "codon_start": [],
                        "ids": [],
                        "CDS": [],
                        "mRNA": [],
                        "strand": strand,
                        "EC_number": [],
                        "location": (start, end),
                        "contig": contig,
                        "product": [],
                        "source": source,
                        "phase": [],
                        "db_xref": [],
                        "go_terms": [],
                        "note": [],
                        "partialStart": [],
                        "partialStop": [],
                        "pseudo": feature_type == "pseudogene",
                    }
                else:
                    loc = Genes[ID]["location"]
                    Genes[ID]["location"] = (min(loc[0], start), max(loc[1], end))
            elif feature in ["mRNA", "transcript"]:
                ID = info.get("transcript_id", None)
                Parent = info.get("gene_id", None)
                Name = info.get("transcript_name", None)
                if not ID or not Parent:
                    errors["no_id" if not ID else "no_parent"].append(line)
                    continue
                _ensure_gm_transcript(Parent, ID, display_feature="mRNA", name=Name)
            elif feature == "CDS":
                Parent = info.get("transcript_id", None)
                if not Parent:
                    continue
                for p in [x.strip() for x in Parent.split(",") if x.strip()]:
                    GeneFeature = idParent.get(p) or info.get("gene_id")
                    if GeneFeature:
                        idx = _ensure_gm_transcript(
                            GeneFeature, p, display_feature="mRNA", name=info.get("transcript_name")
                        )
                        Genes[GeneFeature]["CDS"][idx].append((start, end))
                        Genes[GeneFeature]["mRNA"][idx].append((start, end))
                        Genes[GeneFeature]["phase"][idx].append(_safe_phase(phase))
            elif feature in ["five_prime_utr", "5UTR"]:
                Parent = info.get("transcript_id", None)
                if not Parent:
                    continue
                for p in [x.strip() for x in Parent.split(",") if x.strip()]:
                    GeneFeature = idParent.get(p) or info.get("gene_id")
                    if GeneFeature:
                        idx = _ensure_gm_transcript(
                            GeneFeature, p, display_feature="mRNA", name=info.get("transcript_name")
                        )
                        Genes[GeneFeature]["5UTR"][idx].append((start, end))
            elif feature in ["three_prime_utr", "3UTR"]:
                Parent = info.get("transcript_id", None)
                if not Parent:
                    continue
                for p in [x.strip() for x in Parent.split(",") if x.strip()]:
                    GeneFeature = idParent.get(p) or info.get("gene_id")
                    if GeneFeature:
                        idx = _ensure_gm_transcript(
                            GeneFeature, p, display_feature="mRNA", name=info.get("transcript_name")
                        )
                        Genes[GeneFeature]["3UTR"][idx].append((start, end))
            elif feature == "stop_codon":
                Parent = info.get("transcript_id", None)
                if Parent:
                    for p in [x.strip() for x in Parent.split(",") if x.strip()]:
                        stop_codons.setdefault(p, []).append((contig, strand, start, end))
    finally:
        if should_close:
            infile.close()

    for tx_id, gene_id in idParent.items():
        if gene_id not in Genes:
            continue
        g = Genes[gene_id]
        if tx_id not in g["ids"]:
            continue
        idx = g["ids"].index(tx_id)
        if tx_id in stop_codons:
            _reconcile_stop_codons_for_transcript(g, idx, stop_codons[tx_id])
        all_utrs = g["5UTR"][idx] + g["3UTR"][idx]
        if all_utrs and len(g["mRNA"][idx]) == len(g["CDS"][idx]):
            g["mRNA"][idx] = list(g["CDS"][idx]) + list(all_utrs)
            loc = g["location"]
            u_min = min(u[0] for u in all_utrs)
            u_max = max(u[1] for u in all_utrs)
            g["location"] = (min(loc[0], u_min), max(loc[1], u_max))

    return Genes, errors


def _gtf_jgi_parser(gtf, fasta, Genes, gtf_format="jgi"):
    # Parser for legacy JGI GTF format preserving distinct isoforms per transcriptId/proteinId
    errors = {
        "contig_name": [],
        "columns": [],
        "comments": [],
        "unparsed_attributes": [],
        "no_parent": [],
        "no_id": [],
    }
    tx_index_map = {}  # {(gene_id, tx_key): transcript_idx}
    SeqRecords = fasta2headers(fasta)
    infile, should_close = _open_input_stream(gtf)
    try:
        for line in infile:
            line = _decode_line(line)
            if line.startswith("##FASTA"):
                break
            if line.startswith("\n") or line.startswith("\r\n") or line.startswith("#"):
                continue
            line = line.rstrip("\r\n")
            if not line:
                continue
            if not line.count("\t") == 8:
                errors["columns"].append(line)
                continue
            (
                contig,
                source,
                feature,
                start,
                end,
                score,
                strand,
                phase,
                attributes,
            ) = line.split("\t")
            source = unquote(source)
            feature = unquote(feature)
            if feature not in [
                "exon",
                "CDS",
            ]:
                continue
            if contig not in SeqRecords:
                errors["contig_name"].append(line)
                continue
            start = int(start)
            end = int(end)
            info = _parse_gtf_attributes(attributes)
            ID = info.get("name", None)
            if ID is None:
                ID = info.get("gene_name", None)
            if ID is None:
                continue
            if feature == "exon":
                Parent = info.get("transcriptId", None)
                if Parent is None:
                    Parent = info.get("transcript_id", None)
            else:
                Parent = info.get("proteinId", None)
                if Parent is None:
                    Parent = info.get("protein_id", None)
            if Parent is None:
                continue
            tx_key = (ID, str(Parent))
            if ID not in Genes:
                tx_id = f"{ID}-T1"
                Genes[ID] = {
                    "name": None,
                    "type": ["mRNA" if feature == "CDS" else None],
                    "transcript": [],
                    "cds_transcript": [],
                    "protein": [],
                    "5UTR": [[]],
                    "3UTR": [[]],
                    "gene_synonym": [],
                    "codon_start": [[]],
                    "ids": [tx_id],
                    "CDS": [[(start, end)] if feature == "CDS" else []],
                    "mRNA": [[(start, end)] if feature == "exon" else []],
                    "strand": strand,
                    "EC_number": [[]],
                    "location": (start, end),
                    "contig": contig,
                    "product": ["hypothetical protein" if feature == "CDS" else None],
                    "source": source,
                    "phase": [[_safe_phase(phase)] if feature == "CDS" else []],
                    "db_xref": [[]],
                    "go_terms": [[]],
                    "note": [[]],
                    "partialStart": [False],
                    "partialStop": [False],
                    "pseudo": False,
                }
                tx_index_map[tx_key] = 0
            else:
                if tx_key not in tx_index_map:
                    idx = len(Genes[ID]["ids"])
                    tx_id = f"{ID}-T{idx + 1}"
                    Genes[ID]["ids"].append(tx_id)
                    Genes[ID]["type"].append("mRNA" if feature == "CDS" else None)
                    Genes[ID]["5UTR"].append([])
                    Genes[ID]["3UTR"].append([])
                    Genes[ID]["codon_start"].append([])
                    Genes[ID]["CDS"].append([])
                    Genes[ID]["mRNA"].append([])
                    Genes[ID]["EC_number"].append([])
                    Genes[ID]["product"].append(
                        "hypothetical protein" if feature == "CDS" else None
                    )
                    Genes[ID]["phase"].append([])
                    Genes[ID]["db_xref"].append([])
                    Genes[ID]["go_terms"].append([])
                    Genes[ID]["note"].append([])
                    Genes[ID]["partialStart"].append(False)
                    Genes[ID]["partialStop"].append(False)
                    tx_index_map[tx_key] = idx
                idx = tx_index_map[tx_key]
                loc = Genes[ID]["location"]
                Genes[ID]["location"] = (min(loc[0], start), max(loc[1], end))
                if feature == "exon":
                    Genes[ID]["mRNA"][idx].append((start, end))
                else:
                    Genes[ID]["CDS"][idx].append((start, end))
                    Genes[ID]["type"][idx] = "mRNA"
                    if not Genes[ID]["product"][idx]:
                        Genes[ID]["product"][idx] = "hypothetical protein"
                    Genes[ID]["phase"][idx].append(_safe_phase(phase))
    finally:
        if should_close:
            infile.close()

    # Finalize JGI transcripts: copy CDS to mRNA when no exons present; mark exon-only as ncRNA
    for gene_data in Genes.values():
        for idx in range(len(gene_data["ids"])):
            if not gene_data["mRNA"][idx] and gene_data["CDS"][idx]:
                gene_data["mRNA"][idx] = list(gene_data["CDS"][idx])
            if gene_data["type"][idx] is None:
                gene_data["type"][idx] = "ncRNA"
                if gene_data["product"][idx] is None:
                    gene_data["product"][idx] = "hypothetical ncRNA"

    return Genes, errors


def gtf2dict(
    gtf,
    fasta,
    annotation=False,
    table=1,
    debug=False,
    gap_filter=False,
    gtf_format="auto",
    logger=sys.stderr.write,
):
    """Convert GTF and FASTA to standardized GFFtk dictionary format."""
    if not annotation:
        annotation = {}
    if hasattr(logger, "info"):
        log = logger.info
    elif callable(logger):
        log = logger
    else:
        log = sys.stderr.write

    if gtf_format == "auto":
        gtf_parser, _format = _detect_gtf_format(gtf)
    elif gtf_format == "genemark":
        gtf_parser = _gtf_genemark_parser
        _format = "genemark"
    elif gtf_format == "jgi":
        gtf_parser = _gtf_jgi_parser
        _format = "jgi"
    else:
        gtf_parser = _gtf_default_parser
        _format = "default"

    annotation, parse_errors = gtf_parser(gtf, fasta, annotation, gtf_format=_format)
    SeqRecords = fasta2dict(fasta)
    if debug:
        for err, err_v in parse_errors.items():
            if len(err_v) > 0:
                if err == "comments":
                    continue
                if err == "unparsed_attributes":
                    print_errors = list(err_v)
                    log(
                        "Found {} attribute keys that were not parsed: {}\n".format(
                            len(err_v), print_errors
                        )
                    )
                else:
                    log(
                        "Found {} errors in {}: showing up to 10 randomly selected lines/records\n".format(
                            len(err_v), err
                        )
                    )
                    print_errors = random.sample(err_v, min(10, len(err_v)))
                    log("{}\n".format("\n".join(print_errors)))
        log(
            "Parsed {} contigs containing {} gene models\n".format(len(SeqRecords), len(annotation))
        )
    annotation = validate_models(
        annotation, SeqRecords, logger=logger, table=table, gap_filter=gap_filter
    )

    return annotation


def gff2dict(
    gff,
    fasta,
    annotation=False,
    table=1,
    debug=False,
    gap_filter=False,
    gff_format="auto",
    logger=sys.stderr.write,
):
    """Convert GFF3 and FASTA to standardized GFFtk dictionary format.

    Annotation file in GFF3 format and genome FASTA file are parsed. The result is a dictionary that is keyed
    by locus_tag (gene name) and the value is a nested dictionary containing feature information.

    Parameters
    ----------
    gff : filename : str
        annotation text file in GFF3 format
    fasta : filename : str
        genome text file in FASTA format
    annotation : dict of str
        existing annotation dictionary
    table : int, default=1
        codon table [1]
    debug : bool, default=False
        print debug information to stderr
    gap_filter : bool, default=False
        remove gene models that span gaps in sequence
    logger : handle, default=sys.stderr.write
        where to log messages to

    Returns
    -------
    annotation : dict of dict
        standardized annotation dictionary (OrderedDict) keyed by locus_tag

    """
    # some logic here to predict format eventually
    if not annotation:
        annotation = {}

    # Check if this is a combined GFF3+FASTA file
    # This happens when fasta is None/False and the gff file contains both GFF3 and FASTA data
    if (fasta is None or fasta is False or gff == fasta) and is_combined_gff_fasta(gff):
        if debug:
            logger("Detected combined GFF3+FASTA file, splitting content\n")
        gff_content, fasta_content = split_combined_gff_fasta(gff)
        gff = gff_content
        fasta = fasta_content

    # autodetect format
    if gff_format == "auto":
        gff_parser, _format = _detect_format(gff)
    elif gff_format == "ncbi-euk":
        gff_parser = _gff_ncbi_parser
        _format = "ncbi"
    elif gff_format == "miniprot":
        gff_parser = _gff_miniprot_parser
        _format = "miniprot"
    elif gff_format == "alignment":
        gff_parser = _gff_alignment_parser
        _format = "alignment"
    # elif gff_format == "sgd":
    #     gff_parser = _gff_sgd_parser
    #     _format = "sgd"
    else:
        gff_parser = _gff_default_parser
        _format = "default"
    annotation, parse_errors = gff_parser(gff, fasta, annotation)
    SeqRecords = fasta2dict(fasta)
    if _format == "ncbi":  # clean up identifer names
        annotation = _clean_ncbi_names(annotation)
    if _format == "alignment":
        annotation = _longest_orf(annotation, SeqRecords, table=table)
    if hasattr(logger, "info"):
        log = logger.info
    elif callable(logger):
        log = logger
    else:
        log = sys.stderr.write
    if debug:
        for err, err_v in parse_errors.items():
            if len(err_v) > 0:  # then tell user
                if err == "comments":
                    continue
                if err == "unparsed_attributes":
                    print_errors = list(err_v)
                    log(
                        "Found {} attribute keys that were not parsed: {}\n".format(
                            len(err_v), print_errors
                        )
                    )
                else:
                    log(
                        "Found {} errors in {}: showing 10 randomly generated lines/records\n".format(
                            len(err_v), err
                        )
                    )
                    print_errors = random.sample(err_v, min(10, len(err_v)))
                    log("{}\n".format("\n".join(print_errors)))
    if debug:
        log(
            "Parsed {} contigs containing {} gene models\n".format(len(SeqRecords), len(annotation))
        )
    # loop through and make sure CDS and exons are properly sorted and codon_start is correct, translate to protein space
    annotation = validate_models(
        annotation, SeqRecords, logger=logger, table=table, gap_filter=gap_filter
    )

    return annotation


def simplifyGO(inputList):
    simple = []
    for x in inputList:
        m = re.search(r"GO:\d+", str(x))
        if m:
            simple.append(m.group(0))
    return simple


def dict2gff3(infile, output=False, debug=False, source=False, newline=False, url_encode=False):
    """Convert GFFtk standardized annotation dictionary to GFF3 file.

    Annotation dictionary generated by gff2dict or tbl2dict passed as input. This function then write to GFF3 format

    Parameters
    ----------
    infile : dict of dict
        standardized annotation dictionary keyed by locus_tag
    output : str, default=sys.stdout
        annotation file in GFF3 format
    debug : bool, default=False
        print debug information to stderr
    source : str, default=False
        override source field in GFF3 output
    newline : bool, default=False
        add newline after each gene
    url_encode : bool, default=False
        URL encode attribute values for downstream tool compatibility

    """

    def _sortDict(d):
        return (d[1]["contig"], d[1]["location"][0])

    # sort the annotations by contig and start location
    sGenes = natsorted(iter(infile.items()), key=_sortDict)
    sortedGenes = OrderedDict(sGenes)
    # then loop through and write GFF3 format
    if output:
        if hasattr(output, "write"):  # It's a file-like object (StringIO, etc.)
            gffout = output
        elif output.endswith(".gz"):
            copen = gzip.open
            mopen = "wt"
            gffout = copen(output, mopen)
        else:
            copen = open
            mopen = "w"
            gffout = copen(output, mopen)
    else:
        gffout = sys.stdout
    try:
        gffout.write("##gff-version 3\n")
        for k, v in list(sortedGenes.items()):
            genefeature = "gene"
            if "pseudo" in v:
                if v["pseudo"]:
                    genefeature = "pseudogene"
            # option to update/modify/change the source
            if source:
                new_source = source
            else:
                new_source = v["source"]
            if v["name"]:
                if "gene_synonym" in v and len(v["gene_synonym"]) > 0:
                    gffout.write(
                        "{:}\t{:}\t{:}\t{:}\t{:}\t.\t{:}\t.\tID={:};Name={:};Alias={:};\n".format(
                            v["contig"],
                            new_source,
                            genefeature,
                            v["location"][0],
                            v["location"][1],
                            v["strand"],
                            k,
                            v["name"],
                            ",".join(v["gene_synonym"]),
                        )
                    )
                else:
                    gffout.write(
                        "{:}\t{:}\t{:}\t{:}\t{:}\t.\t{:}\t.\tID={:};Name={:};\n".format(
                            v["contig"],
                            new_source,
                            genefeature,
                            v["location"][0],
                            v["location"][1],
                            v["strand"],
                            k,
                            v["name"],
                        )
                    )
            else:
                if "gene_synonym" in v and len(v["gene_synonym"]) > 0:
                    gffout.write(
                        "{:}\t{:}\t{:}\t{:}\t{:}\t.\t{:}\t.\tID={:};Alias={:};\n".format(
                            v["contig"],
                            new_source,
                            genefeature,
                            v["location"][0],
                            v["location"][1],
                            v["strand"],
                            k,
                            ",".join(v["gene_synonym"]),
                        )
                    )
                else:
                    gffout.write(
                        "{:}\t{:}\t{:}\t{:}\t{:}\t.\t{:}\t.\tID={:};\n".format(
                            v["contig"],
                            new_source,
                            genefeature,
                            v["location"][0],
                            v["location"][1],
                            v["strand"],
                            k,
                        )
                    )

            for i in range(0, len(v["ids"])):
                # make sure coordinates are sorted
                if v["strand"] == "+":
                    sortedExons = sorted(v["mRNA"][i], key=lambda tup: tup[0])
                    if v["type"][i] == "mRNA":
                        sortedCDS = sorted(v["CDS"][i], key=lambda tup: tup[0])
                    if "5UTR" in v and v["5UTR"][i]:
                        sortedFive = sorted(v["5UTR"][i], key=lambda tup: tup[0])
                    if "3UTR" in v and v["3UTR"][i]:
                        sortedThree = sorted(v["3UTR"][i], key=lambda tup: tup[0])
                else:
                    sortedExons = sorted(v["mRNA"][i], key=lambda tup: tup[0], reverse=True)
                    if v["type"][i] == "mRNA":
                        sortedCDS = sorted(v["CDS"][i], key=lambda tup: tup[0], reverse=True)
                    if "5UTR" in v and v["5UTR"][i]:
                        sortedFive = sorted(v["5UTR"][i], key=lambda tup: tup[0], reverse=True)
                    if "3UTR" in v and v["3UTR"][i]:
                        sortedThree = sorted(v["3UTR"][i], key=lambda tup: tup[0], reverse=True)
                # build extra annotations for each transcript if applicable
                extraAnnotations = ""
                if "gene_synonym" in v and len(v["gene_synonym"]) > 0:
                    extraAnnotations = extraAnnotations + "Alias={:};".format(
                        ",".join(v["gene_synonym"])
                    )
                if len(v["go_terms"][i]) > 0:
                    go_annotations = simplifyGO(v["go_terms"][i])
                    extraAnnotations = extraAnnotations + "Ontology_term={:};".format(
                        ",".join(go_annotations)
                    )
                if len(v["db_xref"][i]) > 0:
                    extraAnnotations = extraAnnotations + "Dbxref={:};".format(
                        ",".join(v["db_xref"][i])
                    )
                if "EC_number" in v and len(v["EC_number"][i]) > 0:
                    extraAnnotations = extraAnnotations + "EC_number={:};".format(
                        ",".join(v["EC_number"][i])
                    )
                if len(v["note"][i]) > 0:
                    CleanedNote = []
                    for x in v["note"][i]:
                        if ";" in x:
                            x = x.replace(";", ".")
                        if ":" in x:
                            base, values = x.split(":", 1)
                            if "," not in values:
                                CleanedNote.append(base + ":" + values)
                            elif " " not in values:
                                for y in values.split(","):
                                    CleanedNote.append(base + ":" + y)
                            else:
                                CleanedNote.append(base + ":" + values.replace(",", ""))
                        else:
                            CleanedNote.append(x.replace(",", ""))
                    extraAnnotations = extraAnnotations + "Note={:};".format(",".join(CleanedNote))
                # Calculate mRNA boundaries from exon coordinates for this transcript
                if v["mRNA"][i] and len(v["mRNA"][i]) > 0:
                    try:
                        mrna_start = min(coord[0] for coord in v["mRNA"][i] if len(coord) >= 2)
                        mrna_end = max(coord[1] for coord in v["mRNA"][i] if len(coord) >= 2)
                    except (ValueError, TypeError):
                        mrna_start = v["location"][0]
                        mrna_end = v["location"][1]
                else:
                    mrna_start = v["location"][0]
                    mrna_end = v["location"][1]

                product_value = v["product"][i]
                extra_annotations = extraAnnotations
                if url_encode:
                    if product_value is not None:
                        product_value = quote(str(product_value), safe="")
                    if extra_annotations:
                        encoded_parts = []
                        for part in extra_annotations.split(";"):
                            if "=" in part and part.strip():
                                key, value = part.split("=", 1)
                                encoded_value = ",".join(
                                    quote(str(item), safe="") for item in value.split(",")
                                )
                                encoded_parts.append(f"{key}={encoded_value}")
                            elif part.strip():
                                encoded_parts.append(part)
                        extra_annotations = ";".join(encoded_parts) + ";"

                product_attr = f"product={product_value};" if product_value is not None else ""
                gffout.write(
                    "{:}\t{:}\t{:}\t{:}\t{:}\t.\t{:}\t.\tID={:};Parent={:};{:}{:}\n".format(
                        v["contig"],
                        new_source,
                        v["type"][i],
                        mrna_start,
                        mrna_end,
                        v["strand"],
                        v["ids"][i],
                        k,
                        product_attr,
                        extra_annotations,
                    )
                )
                if v["type"][i] in [
                    "mRNA",
                    "tRNA",
                    "ncRNA",
                    "rRNA",
                    "tmRNA",
                    "snRNA",
                    "snoRNA",
                    "telomerase_RNA",
                    "transcript",
                ]:
                    if "5UTR" in v and v["5UTR"][i]:
                        num_5utrs = len(v["5UTR"][i])
                        if num_5utrs > 0:
                            for z in range(0, num_5utrs):
                                u_num = z + 1
                                gffout.write(
                                    "{:}\t{:}\tfive_prime_UTR\t{:}\t{:}\t.\t{:}\t.\tID={:}.utr5p{:};Parent={:};\n".format(
                                        v["contig"],
                                        new_source,
                                        sortedFive[z][0],
                                        sortedFive[z][1],
                                        v["strand"],
                                        v["ids"][i],
                                        u_num,
                                        v["ids"][i],
                                    )
                                )
                    num_exons = len(v["mRNA"][i])
                    for x in range(0, num_exons):
                        ex_num = x + 1
                        gffout.write(
                            "{:}\t{:}\texon\t{:}\t{:}\t.\t{:}\t.\tID={:}.exon{:};Parent={:};\n".format(
                                v["contig"],
                                new_source,
                                sortedExons[x][0],
                                sortedExons[x][1],
                                v["strand"],
                                v["ids"][i],
                                ex_num,
                                v["ids"][i],
                            )
                        )
                    if "3UTR" in v and v["3UTR"][i]:
                        num_3utrs = len(v["3UTR"][i])
                        if num_3utrs > 0:
                            for z in range(0, num_3utrs):
                                u_num = z + 1
                                gffout.write(
                                    "{:}\t{:}\tthree_prime_UTR\t{:}\t{:}\t.\t{:}\t.\tID={:}.utr3p{:};Parent={:};\n".format(
                                        v["contig"],
                                        new_source,
                                        sortedThree[z][0],
                                        sortedThree[z][1],
                                        v["strand"],
                                        v["ids"][i],
                                        u_num,
                                        v["ids"][i],
                                    )
                                )
                if v["type"][i] == "mRNA":
                    if "pseudo" in v:
                        if v["pseudo"]:
                            continue
                    num_cds = len(v["CDS"][i])
                    cs = v["codon_start"][i] if i < len(v.get("codon_start", [])) else 1
                    current_phase = int(cs) - 1 if cs else 0
                    for y in range(0, num_cds):
                        gffout.write(
                            "{:}\t{:}\tCDS\t{:}\t{:}\t.\t{:}\t{:}\tID={:}.cds;Parent={:};\n".format(
                                v["contig"],
                                new_source,
                                sortedCDS[y][0],
                                sortedCDS[y][1],
                                v["strand"],
                                current_phase,
                                v["ids"][i],
                                v["ids"][i],
                            )
                        )
                        current_phase = (
                            current_phase - (int(sortedCDS[y][1]) - int(sortedCDS[y][0]) + 1)
                        ) % 3
                        if current_phase == 3:
                            current_phase = 0
            if newline:
                gffout.write("\n")
    finally:
        if output and not hasattr(output, "write"):
            gffout.close()


def dict2gtf(infile, output=False, source=False):
    """Convert GFFtk standardized annotation dictionary to GTF file.

    Annotation dictionary generated by gff2dict or tbl2dict passed as input. This function
    then write to GTF format, notably this function only writes protein coding CDS features.

    Parameters
    ----------
    infile : dict of dict
        standardized annotation dictionary keyed by locus_tag
    output : str, default=sys.stdout
        annotation in GTF format

    """

    def _sortDict(d):
        return (d[1]["contig"], d[1]["location"][0])

    # sort the annotations by contig and start location
    sGenes = natsorted(iter(infile.items()), key=_sortDict)
    sortedGenes = OrderedDict(sGenes)
    if output:
        if hasattr(output, "write"):
            gtfout = output
        elif output.endswith(".gz"):
            gtfout = gzip.open(output, "wt")
        else:
            gtfout = open(output, "w")
    else:
        gtfout = sys.stdout
    try:
        for k, v in list(sortedGenes.items()):
            for i in range(0, len(v["ids"])):
                if len(v["CDS"][i]) < 1:
                    continue
                # option to change source
                if source:
                    new_source = source
                else:
                    new_source = v["source"]
                # create attributes string
                attributes = 'gene_id "{:}"; transcript_id "{:}";'.format(k, v["ids"][i])
                if len(v["5UTR"][i]) > 0:
                    for utr in v["5UTR"][i]:
                        gtfout.write(
                            "{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\n".format(
                                v["contig"],
                                new_source,
                                "5UTR",
                                utr[0],
                                utr[1],
                                0,
                                v["strand"],
                                0,
                                attributes,
                            )
                        )
                if not v["partialStart"][i]:
                    cds0 = v["CDS"][i][0]
                    if v["strand"] == "+":
                        startCodon = (cds0[0], min(cds0[0] + 2, cds0[1]))
                    else:
                        startCodon = (max(cds0[1] - 2, cds0[0]), cds0[1])
                    gtfout.write(
                        "{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\n".format(
                            v["contig"],
                            new_source,
                            "start_codon",
                            startCodon[0],
                            startCodon[1],
                            0,
                            v["strand"],
                            0,
                            attributes,
                        )
                    )
                current_phase = v["codon_start"][i] - 1
                for x, cds in enumerate(v["CDS"][i]):
                    cds_len = int(cds[1]) - int(cds[0]) + 1
                    if v["partialStop"][i]:
                        gtfout.write(
                            "{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\n".format(
                                v["contig"],
                                new_source,
                                "CDS",
                                cds[0],
                                cds[1],
                                0,
                                v["strand"],
                                current_phase,
                                attributes,
                            )
                        )
                    else:
                        is_last = x == len(v["CDS"][i]) - 1
                        if v["strand"] == "+":
                            if is_last:
                                if cds_len > 3:
                                    gtfout.write(
                                        "{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\n".format(
                                            v["contig"],
                                            new_source,
                                            "CDS",
                                            cds[0],
                                            cds[1] - 3,
                                            0,
                                            v["strand"],
                                            current_phase,
                                            attributes,
                                        )
                                    )
                                    gtfout.write(
                                        "{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\n".format(
                                            v["contig"],
                                            new_source,
                                            "stop_codon",
                                            cds[1] - 2,
                                            cds[1],
                                            0,
                                            v["strand"],
                                            0,
                                            attributes,
                                        )
                                    )
                                else:
                                    gtfout.write(
                                        "{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\n".format(
                                            v["contig"],
                                            new_source,
                                            "stop_codon",
                                            cds[0],
                                            cds[1],
                                            0,
                                            v["strand"],
                                            0,
                                            attributes,
                                        )
                                    )
                            else:
                                gtfout.write(
                                    "{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\n".format(
                                        v["contig"],
                                        new_source,
                                        "CDS",
                                        cds[0],
                                        cds[1],
                                        0,
                                        v["strand"],
                                        current_phase,
                                        attributes,
                                    )
                                )
                        else:
                            if is_last:
                                if cds_len > 3:
                                    gtfout.write(
                                        "{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\n".format(
                                            v["contig"],
                                            new_source,
                                            "CDS",
                                            cds[0] + 3,
                                            cds[1],
                                            0,
                                            v["strand"],
                                            current_phase,
                                            attributes,
                                        )
                                    )
                                    gtfout.write(
                                        "{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\n".format(
                                            v["contig"],
                                            new_source,
                                            "stop_codon",
                                            cds[0],
                                            cds[0] + 2,
                                            0,
                                            v["strand"],
                                            0,
                                            attributes,
                                        )
                                    )
                                else:
                                    gtfout.write(
                                        "{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\n".format(
                                            v["contig"],
                                            new_source,
                                            "stop_codon",
                                            cds[0],
                                            cds[1],
                                            0,
                                            v["strand"],
                                            0,
                                            attributes,
                                        )
                                    )
                            else:
                                gtfout.write(
                                    "{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\n".format(
                                        v["contig"],
                                        new_source,
                                        "CDS",
                                        cds[0],
                                        cds[1],
                                        0,
                                        v["strand"],
                                        current_phase,
                                        attributes,
                                    )
                                )
                    current_phase = (current_phase - cds_len) % 3
                if len(v["3UTR"][i]) > 0:
                    for utr in v["3UTR"][i]:
                        gtfout.write(
                            "{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\t{:}\n".format(
                                v["contig"],
                                new_source,
                                "3UTR",
                                utr[0],
                                utr[1],
                                0,
                                v["strand"],
                                0,
                                attributes,
                            )
                        )
                if i == len(v["ids"]) - 1:
                    gtfout.write("\n")
    finally:
        if output and not hasattr(output, "write"):
            gtfout.close()


def dict2combined_gff_fasta(annotation_dict, fasta_dict, output=False, debug=False, source=False):
    """Write GFFtk annotation dictionary and FASTA sequences to combined GFF3+FASTA format.

    Parameters
    ----------
    annotation_dict : dict
        GFFtk standardized annotation dictionary
    fasta_dict : dict
        Dictionary of sequences keyed by contig name
    output : str or file handle, default=False
        Output file path or handle. If False, writes to stdout
    debug : bool, default=False
        Print debug information
    source : str, default=False
        Override source field in GFF3 output

    Returns
    -------
    None
    """
    # First write the GFF3 part
    should_close = False
    if output:
        if hasattr(output, "write"):
            outfile = output
        elif output.endswith(".gz"):
            outfile = gzip.open(output, "wt")
            should_close = True
        else:
            outfile = open(output, "w")
            should_close = True
    else:
        outfile = sys.stdout

    try:
        outfile.write("##gff-version 3\n")
        if fasta_dict:
            for contig, seq in fasta_dict.items():
                outfile.write(f"##sequence-region {contig} 1 {len(seq)}\n")

        gff_buffer = io.StringIO()
        dict2gff3(annotation_dict, output=gff_buffer, debug=debug, source=source)
        for line in gff_buffer.getvalue().split("\n"):
            if line.startswith("##gff-version"):
                continue
            if line.strip():
                outfile.write(line + "\n")
        gff_buffer.close()

        if fasta_dict:
            outfile.write("##FASTA\n")
            for contig, seq in fasta_dict.items():
                outfile.write(f">{contig}\n")
                for i in range(0, len(seq), 80):
                    outfile.write(seq[i : i + 80] + "\n")
    finally:
        if should_close:
            outfile.close()


def dict2gff3alignments(
    infile,
    output=False,
    debug=False,
    alignments="transcript",
    source=False,
    newline=False,
):
    """Convert GFFtk standardized annotation dictionary to GFF3 alignments file.

    Annotation dictionary generated by gff2dict or tbl2dict passed as input. Output format is GFF3-alignment, aka EVM evidence format

    Parameters
    ----------
    infile : dict of dict
        standardized annotation dictionary keyed by locus_tag
    output : str, default=sys.stdout
        annotation file in GFF3 format
    debug : bool, default=False
        print debug information to stderr

    """

    def _sortDict(d):
        return (d[1]["contig"], d[1]["location"][0])

    # sort the annotations by contig and start location
    sGenes = natsorted(iter(infile.items()), key=_sortDict)
    sortedGenes = OrderedDict(sGenes)
    # then loop through and write GFF3 format
    if output:
        if hasattr(output, "write"):
            gffout = output
        elif output.endswith(".gz"):
            gffout = gzip.open(output, "wt")
        else:
            gffout = open(output, "w")
    else:
        gffout = sys.stdout
    # set the feature type
    feature_type = "EST_match"
    if alignments == "protein":
        feature_type = "nucleotide_to_protein_match"
    try:
        gffout.write("##gff-version 3\n")
        for k, v in list(sortedGenes.items()):
            new_source = source if source else v["source"]
            for i in range(0, len(v["mRNA"][0])):
                gffout.write(
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}\t.\tID={};Target={};\n".format(
                        v["contig"],
                        new_source,
                        feature_type,
                        v["mRNA"][0][i][0],
                        v["mRNA"][0][i][1],
                        v["score"][i],
                        v["strand"],
                        k,
                        v["target"][i],
                    )
                )
            if newline:
                gffout.write("\n")
    finally:
        if output and not hasattr(output, "write"):
            gffout.close()
