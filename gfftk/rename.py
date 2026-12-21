from collections import OrderedDict

from natsort import natsorted

from .gff import dict2gff3, gff2dict
from .utils import check_inputs


def rename(args):
    check_inputs([args.gff3, args.fasta])
    # load into dictionary
    Genes = gff2dict(args.gff3, args.fasta)

    # now create ordered dictionary and sort by contig and position
    def _sortDict(d):
        return (d[1]["contig"], d[1]["location"][0])

    sGenes = natsorted(iter(Genes.items()), key=_sortDict)
    sortedGenes = OrderedDict(sGenes)
    renamedGenes = {}
    counter = args.numbering
    args.locus_tag = args.locus_tag.rstrip("_")
    transcripts = 0
    for k, v in list(sortedGenes.items()):
        locusTag = args.locus_tag + "_" + str(counter).zfill(6)
        renamedGenes[locusTag] = v
        syns = renamedGenes[locusTag].setdefault("gene_synonym", [])
        if k not in syns:
            syns.append(k)
        newIds = []
        for i in range(0, len(v["ids"])):
            newIds.append("{}-T{}".format(locusTag, i + 1))
            transcripts += 1
        renamedGenes[locusTag]["ids"] = newIds
        counter += 1

    # write to gff3
    dict2gff3(renamedGenes, output=args.out)
