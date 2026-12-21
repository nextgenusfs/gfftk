import sys

from natsort import natsort_keygen

from .utils import zopen


def sort(args):
    sortGFF3(args.gff3, output=args.out)


def _parse_attrs(attr_str):
    attrs = {}
    for field in attr_str.split(";"):
        if "=" in field:
            k, v = field.split("=", 1)
            attrs[k.strip()] = v.strip()
    return attrs


def sortGFF3(input, output=False):
    # function to sort GFF3 file while maintaining gene -> mRNA -> exon/CDS grouping
    data = []
    features = set()
    comments = []
    fasta_lines = []
    in_fasta = False
    id_to_parent = {}
    id_to_start = {}

    with zopen(input) as infile:
        for line in infile:
            if in_fasta:
                fasta_lines.append(line.rstrip("\r\n") + "\n")
                continue
            if line.startswith("##FASTA"):
                in_fasta = True
                fasta_lines.append("##FASTA\n")
                continue
            if not line.strip():
                continue
            if line.startswith("#"):
                if line.strip() == "###":
                    continue
                comments.append(line.rstrip("\r\n") + "\n")
                continue
            line = line.rstrip("\r\n")
            cols = line.split("\t")
            if len(cols) < 9:
                continue
            data.append(cols)
            features.add(cols[2])
            attrs = _parse_attrs(cols[8])
            fid = attrs.get("ID")
            parent = attrs.get("Parent")
            if fid:
                id_to_start.setdefault(fid, int(cols[3]))
                if parent:
                    id_to_parent[fid] = parent.split(",")[0].strip()

    # build deterministic sort order dictionary for features
    order_map = {
        "gene": 0,
        "mRNA": 1,
        "transcript": 2,
        "tRNA": 3,
        "ncRNA": 4,
        "rRNA": 5,
        "pseudogene": 6,
        "five_prime_utr": 7,
        "five_prime_UTR": 8,
        "exon": 9,
        "CDS": 10,
        "three_prime_utr": 11,
        "three_prime_UTR": 12,
    }
    idx = len(order_map)
    for x in sorted(features):
        if x not in order_map:
            order_map[x] = idx
            idx += 1

    def _root_info(cols):
        attrs = _parse_attrs(cols[8])
        fid = attrs.get("ID")
        parent = attrs.get("Parent")
        cur = fid if fid else (parent.split(",")[0].strip() if parent else None)
        visited = set()
        while cur and cur in id_to_parent and cur not in visited:
            visited.add(cur)
            cur = id_to_parent[cur]
        if cur:
            root_start = id_to_start.get(cur, int(cols[3]))
            root_id = cur
        else:
            root_start = int(cols[3])
            root_id = ""
        return root_start, root_id

    nat_key = natsort_keygen()

    def _sort_key(cols):
        root_start, root_id = _root_info(cols)
        return (
            nat_key(cols[0]),
            root_start,
            root_id,
            order_map[cols[2]],
            int(cols[3]),
            int(cols[4]),
        )

    sort_data = sorted(data, key=_sort_key)

    def _write(outfile):
        for y in comments:
            outfile.write(y)
        for x in sort_data:
            outfile.write("{}\n".format("\t".join(x)))
        for fl in fasta_lines:
            outfile.write(fl)

    if output:
        with zopen(output, mode="w") as outfile:
            _write(outfile)
    else:
        _write(sys.stdout)
