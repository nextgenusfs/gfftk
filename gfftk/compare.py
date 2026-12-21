import sys
from collections import OrderedDict, defaultdict

from natsort import natsorted

from .consensus import getAED
from .gff import gff2dict
from .interlap import InterLap
from .utils import zopen


def compare(args):
    compareAnnotations(
        args.reference,
        args.query,
        args.fasta,
        output=args.out,
        debug=getattr(args, "debug", False),
    )


def gff2interlap(input, fasta, debug=False):
    """
    function to parse GFF3 file, construct scaffold/gene interlap dictionary and funannotate standard annotation dictionary
    """
    inter = defaultdict(InterLap)
    Genes = gff2dict(input, fasta, debug=debug)
    for k, v in Genes.items():
        inter[v["contig"]].add((v["location"][0], v["location"][1], k))
    return inter, Genes


def countFeatures(input):
    # given funannotate dictionary, count up some general features
    mRNAg, mRNAt, tRNAg, tRNAt = (0,) * 4
    for k, v in input.items():
        types = v["type"] if isinstance(v["type"], list) else [v["type"]]
        if "mRNA" in types:
            mRNAg += 1
            mRNAt += sum(1 for t in types if t == "mRNA")
        elif "tRNA" in types:
            tRNAg += 1
            tRNAt += sum(1 for t in types if t == "tRNA")
    return len(input), mRNAg, mRNAt, tRNAg, tRNAt


def pairwiseAED(query, reference):
    """
    takes a multiple transcripts and sums AED from lowest pairwise comparison and then calculates
    the average based on number of transcripts in the query
    """
    if not query or not reference:
        return "1.000"
    AEDsum = [min(float(getAED(a, b)) for b in reference) for a in query]
    AEDavg = sum(AEDsum) / len(query)
    return "{:.3f}".format(AEDavg)


def compareAnnotations(old, new, fasta, output=False, debug=False):
    """
    function takes two GFF annotated genomes and compares gene models
    output is a tsv file for each locus and a description of what is different
    can handle multiple transcripts per locus
    """
    if output:
        out = zopen(output, mode="w")
    else:
        out = sys.stdout
    try:
        result = {}
        no_change, identicalCDS, refUnique, queryUnique, totalmatches, totallength = (0,) * 6
        oldInter, oldGenes = gff2interlap(old, fasta, debug=debug)
        NumOldLoci, NumOldGenes, NumOldmRNA, NumOldtRNALoci, NumOldtRNA = countFeatures(oldGenes)
        sys.stderr.write("Reference: {} contigs {} genes\n".format(len(oldInter), len(oldGenes)))
        sys.stderr.write(
            "{}\n".format([NumOldLoci, NumOldGenes, NumOldmRNA, NumOldtRNALoci, NumOldtRNA])
        )
        newInter, newGenes = gff2interlap(new, fasta, debug=debug)
        sys.stderr.write("Query: {} contigs {} genes\n".format(len(newInter), len(newGenes)))
        NumNewLoci, NumNewGenes, NumNewmRNA, NumNewtRNALoci, NumNewtRNA = countFeatures(newGenes)
        sys.stderr.write(
            "{}\n".format([NumNewLoci, NumNewGenes, NumNewmRNA, NumNewtRNALoci, NumNewtRNA])
        )

        # now go through the updated annotation, comparing to old annot
        ref_seen = set()
        for contig in newInter:
            for gene in newInter[contig]:
                # means this is a new model, so add it
                hitList = list(oldInter[contig].find((gene[0], gene[1])))
                if len(hitList) < 1:
                    queryUnique += 1
                    result[("query", gene[2])] = {
                        "contig": newGenes[gene[2]]["contig"],
                        "location": newGenes[gene[2]]["location"],
                        "ref_type": None,
                        "ref_location": None,
                        "query_location": newGenes[gene[2]]["location"],
                        "query_id": gene[2],
                        "query_type": newGenes[gene[2]]["type"],
                        "ref_id": None,
                        "cdsAED": "1.000",
                        "exonAED": "1.000",
                        "ref_transcripts": 0,
                        "query_transcripts": len(newGenes[gene[2]]["ids"]),
                        "ref_strand": None,
                        "query_strand": newGenes[gene[2]]["strand"],
                    }
                    continue
                # find closest overlapping reference gene
                hit = []
                for z in hitList:
                    totaldiffs = abs(gene[0] - z[0]) + abs(gene[1] - z[1])
                    hit.append((totaldiffs, z[2]))
                besthit = min(hit)

                # get the old annotation
                hitInfo = oldGenes.get(besthit[1])
                ref_seen.add(besthit[1])

                # calculate AED
                exonAED = pairwiseAED(newGenes[gene[2]]["mRNA"], hitInfo["mRNA"])
                q_is_mrna = "mRNA" in newGenes[gene[2]]["type"]
                r_is_mrna = "mRNA" in hitInfo["type"]
                if q_is_mrna and r_is_mrna:
                    cdsAED = pairwiseAED(newGenes[gene[2]]["CDS"], hitInfo["CDS"])
                elif q_is_mrna or r_is_mrna:
                    cdsAED = "1.000"
                else:
                    cdsAED = exonAED

                result[("match", besthit[1], gene[2])] = {
                    "contig": newGenes[gene[2]]["contig"],
                    "location": hitInfo["location"],
                    "ref_type": hitInfo["type"],
                    "ref_location": hitInfo["location"],
                    "query_location": newGenes[gene[2]]["location"],
                    "query_id": gene[2],
                    "query_type": newGenes[gene[2]]["type"],
                    "cdsAED": cdsAED,
                    "exonAED": exonAED,
                    "ref_transcripts": len(hitInfo["ids"]),
                    "query_transcripts": len(newGenes[gene[2]]["ids"]),
                    "ref_strand": hitInfo["strand"],
                    "query_strand": newGenes[gene[2]]["strand"],
                    "ref_id": besthit[1],
                }
                # get some summary stats as you loop through
                if float(exonAED) == 0 and float(cdsAED) == 0:
                    no_change += 1
                elif q_is_mrna and r_is_mrna and float(cdsAED) == 0:
                    identicalCDS += 1
        # now add old genes that did not have overlaps
        for contig in oldInter:
            for gene in oldInter[contig]:
                if gene[2] not in ref_seen:
                    refUnique += 1
                    ref_types = oldGenes[gene[2]]["type"]
                    result[("ref", gene[2])] = {
                        "contig": oldGenes[gene[2]]["contig"],
                        "location": oldGenes[gene[2]]["location"],
                        "ref_type": ref_types[0] if ref_types else None,
                        "ref_location": oldGenes[gene[2]]["location"],
                        "query_location": None,
                        "query_id": None,
                        "query_type": None,
                        "ref_id": gene[2],
                        "cdsAED": "1.000",
                        "exonAED": "1.000",
                        "ref_transcripts": len(oldGenes[gene[2]]["ids"]),
                        "query_transcripts": 0,
                        "ref_strand": oldGenes[gene[2]]["strand"],
                        "query_strand": None,
                    }
        total_cdsAED = []
        total_exonAED = []

        def _sortDict(d):
            return (d[1]["contig"], d[1]["location"][0])

        # sort the annotations by contig and start location
        sGenes = natsorted(iter(result.items()), key=_sortDict)
        sortedGenes = OrderedDict(sGenes)
        out.write(
            "Reference_Location\tReference_ID\tRef_strand\tRef_Num_Transcripts\tQuery_Location\tQuery_ID\tQuery_strand\tQuery_Num_Transcripts\tmRNA_AED\tCDS_AED\n"
        )
        for k, v in list(sortedGenes.items()):
            if v["ref_id"]:
                Rstart = str(v["ref_location"][0])
                Rend = str(v["ref_location"][1])
            else:
                Rstart = "None"
                Rend = "None"
            if v["query_id"]:
                Qstart = str(v["query_location"][0])
                Qend = str(v["query_location"][1])
            else:
                Qstart = "None"
                Qend = "None"
            total_cdsAED.append(float(v["cdsAED"]))
            total_exonAED.append(float(v["exonAED"]))
            out.write(
                "{:}:{:}-{:}\t{:}\t{:}\t{:}\t{:}:{:}-{:}\t{:}\t{:}\t{:}\t{:}\t{:}\n".format(
                    v["contig"],
                    Rstart,
                    Rend,
                    v["ref_id"],
                    v["ref_strand"],
                    v["ref_transcripts"],
                    v["contig"],
                    Qstart,
                    Qend,
                    v["query_id"],
                    v["query_strand"],
                    v["query_transcripts"],
                    v["exonAED"],
                    v["cdsAED"],
                )
            )
        Avg_cdsAED = sum(total_cdsAED) / float(len(total_cdsAED)) if total_cdsAED else 0.0
        Avg_exonAED = sum(total_exonAED) / float(len(total_exonAED)) if total_exonAED else 0.0
        totalPident = 0.00
        if totalmatches > 0:
            totalPident = totalmatches / totallength
    finally:
        if output:
            out.close()
    return [
        NumOldLoci,
        NumOldGenes,
        NumOldmRNA,
        NumOldtRNALoci,
        NumOldtRNA,
        refUnique,
        no_change,
        identicalCDS,
        0.000,
        0.000,
        1,
        NumNewLoci,
        NumNewGenes,
        NumNewmRNA,
        NumNewtRNALoci,
        NumNewtRNA,
        queryUnique,
        no_change,
        identicalCDS,
        Avg_exonAED,
        Avg_cdsAED,
        totalPident,
    ]
