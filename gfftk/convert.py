import os
import sys
import uuid
from collections import OrderedDict

from natsort import natsorted

from .fasta import RevComp, fasta2lengths, softwrap
from .genbank import dict2tbl, table2asn, tbl2dict
from .gff import (
    dict2combined_gff_fasta,
    dict2gff3,
    dict2gff3alignments,
    dict2gtf,
    gff2dict,
    gtf2dict,
)
from .utils import check_inputs, filter_annotations, test_table2asn_functional, which2, zopen


def convert(args):
    # Check inputs, but allow fasta to be None for combined files
    inputs_to_check = [args.input]
    if args.fasta:
        inputs_to_check.append(args.fasta)
    check_inputs(inputs_to_check)
    if not args.input_format:  # we have to guess
        if args.input.endswith((".tbl", ".tbl.gz")):
            args.input_format = "tbl"
        elif args.input.endswith((".gff", ".gff3", ".gff.gz", ".gff3.gz")):
            args.input_format = "gff3"
        elif args.input.endswith((".gtf")):
            args.input_format = "gtf"
        else:
            sys.stderr.write("Error: unable to determine -i,--input format: {}".format(args.input))
            raise SystemExit(1)
    if not args.output_format:  # guess again
        if args.out and args.out.endswith((".tbl", ".tbl.gz")):
            args.output_format = "tbl"
        elif args.out and args.out.endswith((".combined.gff", ".combined.gff3")):
            args.output_format = "combined"
        elif args.out and args.out.endswith((".gff", ".gff3", ".gff.gz", ".gff3.gz")):
            args.output_format = "gff3"
        elif args.out and args.out.endswith((".gtf")):
            args.output_format = "gtf"
        elif args.out and args.out.endswith((".gbk", ".gb", ".gbf", ".gbff", ".gbk")):
            args.output_format = "gbff"
            if not which2("table2asn"):
                sys.stderr.write(
                    "ERROR: table2asn is not in PATH and is required to generate genbank output\n"
                )
                raise SystemExit(1)
            # Test if table2asn is functional
            if not test_table2asn_functional():
                sys.stderr.write(
                    "ERROR: table2asn binary found but is not functional. "
                    "This may be due to OS compatibility issues or a corrupted installation.\n"
                    "Please reinstall table2asn or check system requirements.\n"
                )
                raise SystemExit(1)
        elif args.out:
            sys.stderr.write("Error: unable to determine -o,--output format: {}".format(args.out))
            raise SystemExit(1)
        else:
            # No output file specified, default to stdout with gff3 format
            args.output_format = "gff3"
    # okay now we can load and convert
    if args.input_format == "tbl":
        if args.output_format == "gff3":
            tbl2gff3(
                args.input,
                args.fasta,
                output=args.out,
                table=args.table,
                grep=args.grep,
                grepv=args.grepv,
            )
        elif args.output_format == "proteins":
            tbl2proteins(
                args.input,
                args.fasta,
                output=args.out,
                table=args.table,
                strip_stop=args.strip_stop,
                grep=args.grep,
                grepv=args.grepv,
            )
        elif args.output_format == "gtf":
            tbl2gtf(
                args.input,
                args.fasta,
                output=args.out,
                table=args.table,
                grep=args.grep,
                grepv=args.grepv,
            )
        elif args.output_format == "transcripts":
            tbl2transcripts(
                args.input,
                args.fasta,
                output=args.out,
                table=args.table,
                grep=args.grep,
                grepv=args.grepv,
            )
        elif args.output_format == "cds-transcripts":
            tbl2cdstranscripts(
                args.input,
                args.fasta,
                output=args.out,
                table=args.table,
                grep=args.grep,
                grepv=args.grepv,
            )
        elif args.output_format == "gbff":
            tbl2gbff(
                args.input,
                args.fasta,
                output=args.out,
                table=args.table,
                organism=args.organism,
                strain=args.strain,
                grep=args.grep,
                grepv=args.grepv,
            )
        else:
            sys.stderr.write(
                f"ERROR: unsupported output format '{args.output_format}' for input format 'tbl'\n"
            )
            raise SystemExit(1)
    elif args.input_format == "gff3":
        if args.output_format == "gff3":
            gff2gff3(
                args.input,
                args.fasta,
                output=args.out,
                table=args.table,
                debug=args.debug,
                grep=args.grep,
                grepv=args.grepv,
                url_encode=getattr(args, "url_encode", False),
            )
        elif args.output_format == "tbl":
            gff2tbl(
                args.input,
                args.fasta,
                output=args.out,
                table=args.table,
                debug=args.debug,
                grep=args.grep,
                grepv=args.grepv,
            )
        elif args.output_format == "proteins":
            gff2proteins(
                args.input,
                args.fasta,
                output=args.out,
                table=args.table,
                strip_stop=args.strip_stop,
                debug=args.debug,
                grep=args.grep,
                grepv=args.grepv,
            )
        elif args.output_format == "gtf":
            gff2gtf(
                args.input,
                args.fasta,
                output=args.out,
                table=args.table,
                debug=args.debug,
                grep=args.grep,
                grepv=args.grepv,
            )
        elif args.output_format == "combined":
            gff2combined(
                args.input,
                args.fasta,
                output=args.out,
                table=args.table,
                debug=args.debug,
                grep=args.grep,
                grepv=args.grepv,
            )
        elif args.output_format == "transcripts":
            gff2transcripts(
                args.input,
                args.fasta,
                output=args.out,
                table=args.table,
                debug=args.debug,
                grep=args.grep,
                grepv=args.grepv,
            )
        elif args.output_format == "cds-transcripts":
            gff2cdstranscripts(
                args.input,
                args.fasta,
                output=args.out,
                table=args.table,
                debug=args.debug,
                grep=args.grep,
                grepv=args.grepv,
            )
        elif args.output_format == "gbff":
            gff2gbff(
                args.input,
                args.fasta,
                output=args.out,
                table=args.table,
                debug=args.debug,
                organism=args.organism,
                strain=args.strain,
                grep=args.grep,
                grepv=args.grepv,
            )
        else:
            sys.stderr.write(
                f"ERROR: unsupported output format '{args.output_format}' for input format 'gff3'\n"
            )
            raise SystemExit(1)
    elif args.input_format == "gtf":
        if args.output_format == "tbl":
            gtf2tbl(
                args.input,
                args.fasta,
                output=args.out,
                table=args.table,
                debug=args.debug,
                grep=args.grep,
                grepv=args.grepv,
            )
        elif args.output_format == "gff3":
            gtf2gff(
                args.input,
                args.fasta,
                output=args.out,
                table=args.table,
                debug=args.debug,
                grep=args.grep,
                grepv=args.grepv,
            )
        elif args.output_format == "proteins":
            gtf2proteins(
                args.input,
                args.fasta,
                output=args.out,
                table=args.table,
                strip_stop=args.strip_stop,
                debug=args.debug,
                grep=args.grep,
                grepv=args.grepv,
            )
        elif args.output_format == "transcripts":
            gtf2transcripts(
                args.input,
                args.fasta,
                output=args.out,
                table=args.table,
                debug=args.debug,
                grep=args.grep,
                grepv=args.grepv,
            )
        elif args.output_format == "cds-transcripts":
            gtf2cdstranscripts(
                args.input,
                args.fasta,
                output=args.out,
                table=args.table,
                debug=args.debug,
                grep=args.grep,
                grepv=args.grepv,
            )
        elif args.output_format == "gbff":
            gtf2gbff(
                args.input,
                args.fasta,
                output=args.out,
                table=args.table,
                debug=args.debug,
                organism=args.organism,
                strain=args.strain,
                grep=args.grep,
                grepv=args.grepv,
            )
        else:
            sys.stderr.write(
                f"ERROR: unsupported output format '{args.output_format}' for input format 'gtf'\n"
            )
            raise SystemExit(1)

    elif args.input_format == "miniprot":
        Genes = gff2dict(
            args.input,
            args.fasta,
            gff_format="miniprot",
            table=args.table,
            debug=args.debug,
        )
        Genes = filter_annotations(Genes, grep=args.grep, grepv=args.grepv)
        if args.output_format == "gff3":
            dict2gff3(
                Genes,
                output=args.out,
                debug=args.debug,
                url_encode=getattr(args, "url_encode", False),
            )
        elif args.output_format == "proteins":
            _dict2proteins(Genes, output=args.out, strip_stop=args.strip_stop)
        elif args.output_format == "gtf":
            dict2gtf(Genes, output=args.out)
        elif args.output_format == "transcripts":
            _dict2transcripts(Genes, output=args.out)
        elif args.output_format == "cds-transcripts":
            _dict2cdstranscripts(Genes, output=args.out)
        elif args.output_format == "alignments":
            dict2gff3alignments(Genes, output=args.out, debug=args.debug, alignments="protein")
        elif args.output_format == "combined":
            from .fasta import fasta2dict

            dict2combined_gff_fasta(
                Genes, fasta2dict(args.fasta), output=args.out, debug=args.debug
            )
        elif args.output_format == "tbl":
            dict2tbl(Genes, _resolve_fasta_lengths(args.input, args.fasta), output=args.out)
        else:
            sys.stderr.write(
                f"ERROR: unsupported output format '{args.output_format}' for input format 'miniprot'\n"
            )
            raise SystemExit(1)
    else:
        sys.stderr.write(f"ERROR: unsupported input format '{args.input_format}'\n")
        raise SystemExit(1)


def _dict2proteins(input, output=False, strip_stop=False):
    if output:
        protout = zopen(output, "w")
    else:
        protout = sys.stdout
    try:
        for k, v in natsorted(list(input.items())):
            if "pseudo" in v and v["pseudo"]:
                continue
            for i in range(0, len(v["ids"])):
                if v["type"][i] == "mRNA" and not v["CDS"][i]:
                    continue
                if v["type"][i] == "mRNA" and not len(v["ids"]) == len(v["mRNA"]) == len(v["CDS"]):
                    continue
                if v["type"][i] == "mRNA":
                    try:
                        Prot = v["protein"][i]
                    except IndexError:
                        print(k, v)
                        raise SystemExit(1)
                    if not Prot:
                        continue
                    if strip_stop:
                        Prot = Prot.rstrip("*")
                    protout.write(">{:} {:}\n{:}\n".format(v["ids"][i], k, softwrap(Prot)))
    finally:
        if output:
            protout.close()


def _dict2transcripts(input, output=False):
    """
    function to generate transcripts from dictionary
    """
    if output:
        tranout = zopen(output, "w")
    else:
        tranout = sys.stdout
    try:
        for k, v in natsorted(list(input.items())):
            for i, x in enumerate(v["ids"]):
                try:
                    raw = v["transcript"][i]
                except IndexError:
                    continue
                if not raw:
                    continue
                Transcript = str(raw)
                if v["strand"] == "-":
                    Transcript = RevComp(Transcript)
                tranout.write(">{:} {:}\n{:}\n".format(x, k, softwrap(Transcript)))
    finally:
        if output:
            tranout.close()


def _dict2cdstranscripts(input, output=False):
    """
    function to generate CDS transcripts from dictionary
    """
    if output:
        tranout = zopen(output, "w")
    else:
        tranout = sys.stdout
    try:
        for k, v in natsorted(list(input.items())):
            for i, x in enumerate(v["ids"]):
                try:
                    raw = v["cds_transcript"][i]
                except IndexError:
                    continue
                if not raw:
                    continue
                Transcript = str(raw)
                if v["strand"] == "-":
                    Transcript = RevComp(Transcript)
                tranout.write(">{:} {:}\n{:}\n".format(x, k, softwrap(Transcript)))
    finally:
        if output:
            tranout.close()


def tbl2gff3(tbl, fasta, output=False, table=1, grep=[], grepv=[]):
    """Convert NCBI TBL format to GFF3 format.

    Will parse NCBI TBL format into GFFtk annotation dictionary and then write to GFF3 output. Default is to write to stdout.

    Parameters
    ----------
    tbl : filename
        genome annotation text file in NCBI tbl format
    fasta : filename
        genome sequence in FASTA format
    table : int, default=1
        codon table [1]
    output : str, default=sys.stdout
        annotation file in GFF3 format
    grep : list, default=[]
        Filter gene models, keep matches. [key:value]
    grepv : list, default=[]
        Filter gene models, remove matches [key:value]

    """
    from .utils import filter_annotations

    # load into dictionary
    Genes, parse_errors = tbl2dict(tbl, fasta, table=table)
    # apply filtering
    Genes = filter_annotations(Genes, grep=grep, grepv=grepv)
    # write to GenBank format
    dict2gff3(Genes, output=output)


def tbl2gbff(
    tbl,
    fasta,
    output=False,
    table=1,
    organism=False,
    strain=False,
    tmpdir="/tmp",
    cleanup=True,
    grep=[],
    grepv=[],
):
    """Convert NCBI TBL format to GenBank format.

    Will parse NCBI TBL format into GFFtk annotation dictionary and then write to GenBank output.

    Parameters
    ----------
    tbl : filename
        genome annotation text file in NCBI tbl format
    fasta : filename
        genome sequence in FASTA format
    table : int, default=1
        codon table [1]
    output : str, default=sys.stdout
        annotation file in GenBank format

    """
    # write to Genbank format via table2asn
    table2asn(
        tbl,
        fasta,
        output=output,
        table=table,
        organism=organism,
        strain=strain,
        tmpdir=tmpdir,
        cleanup=cleanup,
    )


def tbl2gtf(tbl, fasta, output=False, table=1, grep=[], grepv=[]):
    """Convert NCBI TBL format to GTF format.

    Will parse NCBI TBL format into GFFtk annotation dictionary and then write to GTF output.
    Only coding genes are output with this method. Default is to write to stdout.

    Parameters
    ----------
    tbl : filename
        genome annotation text file in NCBI tbl format
    fasta : filename
        genome sequence in FASTA format
    table : int, default=1
        codon table [1]
    output : str, default=sys.stdout
        annotation file in GTF format
    grep : list, default=[]
        Filter gene models, keep matches. [key:value]
    grepv : list, default=[]
        Filter gene models, remove matches [key:value]

    """
    from .utils import filter_annotations

    # load annotation
    Genes, parse_errors = tbl2dict(tbl, fasta, table=table)
    # apply filtering
    Genes = filter_annotations(Genes, grep=grep, grepv=grepv)
    # write to GTF format
    dict2gtf(Genes, output=output)


def tbl2proteins(tbl, fasta, output=False, table=1, strip_stop=False, grep=[], grepv=[]):
    """Convert NCBI TBL format to translated protein FASTA format.

    Will parse NCBI TBL format into GFFtk annotation dictionary and then write protein coding
    translations to FASTA format.

    Parameters
    ----------
    tbl : filename
        genome annotation text file in NCBI tbl format
    fasta : filename
        genome sequence in FASTA format
    table : int, default=1
        codon table [1]
    strip_stop : bool, default=False
        remove stop codons (*) from translation
    output : str, default=sys.stdout
        translated amino acids (proteins) in FASTA format

    """
    from .utils import filter_annotations

    # load annotation
    Genes, parse_errors = tbl2dict(tbl, fasta, table=table)
    Genes = filter_annotations(Genes, grep=grep, grepv=grepv)
    # write to protein fasta
    _dict2proteins(Genes, output=output, strip_stop=strip_stop)


def gff2proteins(
    gff, fasta, output=False, table=1, strip_stop=False, debug=False, grep=[], grepv=[]
):
    """Convert GFF3 format to translated protein FASTA format.

    Will parse GFF3 format into GFFtk annotation dictionary and then write protein coding
    translations to FASTA format.

    Parameters
    ----------
    gff : filename
        genome annotation text file in GFF3 format
    fasta : filename
        genome sequence in FASTA format
    table : int, default=1
        codon table [1]
    strip_stop : bool, default=False
        remove stop codons (*) from translation
    debug : bool, default=False
        print debug information to stderr
    output : str, default=sys.stdout
        translated amino acids (proteins) in FASTA format

    """
    from .utils import filter_annotations

    # load gff into dictionary
    Genes = gff2dict(gff, fasta, table=table, debug=debug)
    Genes = filter_annotations(Genes, grep=grep, grepv=grepv)
    # write to protein fasta
    _dict2proteins(Genes, output=output, strip_stop=strip_stop)


def gff2transcripts(gff, fasta, output=False, table=1, debug=False, grep=[], grepv=[]):
    """Convert GFF3 format to transcript FASTA format.

    Will parse GFF3 format into GFFtk annotation dictionary and then write
    transcripts in FASTA format.

    Parameters
    ----------
    gff : filename
        genome annotation text file in GFF3 format
    fasta : filename
        genome sequence in FASTA format
    table : int, default=1
        codon table [1]
    debug : bool, default=False
        print debug information to stderr
    output : str, default=sys.stdout
        translated amino acids (proteins) in FASTA format
    grep : list, default=[]
        Filter gene models, keep matches. [key:value]
    grepv : list, default=[]
        Filter gene models, remove matches [key:value]

    """
    from .utils import filter_annotations

    # load gff into dictionary
    Genes = gff2dict(gff, fasta, table=table, debug=debug)
    # apply filtering
    Genes = filter_annotations(Genes, grep=grep, grepv=grepv)
    # write to protein fasta
    _dict2transcripts(Genes, output=output)


def gff2cdstranscripts(gff, fasta, output=False, table=1, debug=False, grep=[], grepv=[]):
    """Convert GFF3 format to CDS transcript [no UTRs] FASTA format.

    Will parse GFF3 format into GFFtk annotation dictionary and then write
    CDS transcripts in FASTA format.

    Parameters
    ----------
    gff : filename
        genome annotation text file in GFF3 format
    fasta : filename
        genome sequence in FASTA format
    table : int, default=1
        codon table [1]
    debug : bool, default=False
        print debug information to stderr
    output : str, default=sys.stdout
        translated amino acids (proteins) in FASTA format
    grep : list, default=[]
        Filter gene models, keep matches. [key:value]
    grepv : list, default=[]
        Filter gene models, remove matches [key:value]

    """
    from .utils import filter_annotations

    # load gff into dictionary
    Genes = gff2dict(gff, fasta, table=table, debug=debug)
    # apply filtering
    Genes = filter_annotations(Genes, grep=grep, grepv=grepv)
    # write to protein fasta
    _dict2cdstranscripts(Genes, output=output)


def tbl2transcripts(tbl, fasta, output=False, table=1, grep=[], grepv=[]):
    """Convert NCBI TBL format to transcript FASTA format.

    Will parse NCBI TBL format into GFFtk annotation dictionary and then write
    transcripts in FASTA format.

    Parameters
    ----------
    tbl : filename
        genome annotation text file in NCBI tbl format
    fasta : filename
        genome sequence in FASTA format
    table : int, default=1
        codon table [1]
    output : str, default=sys.stdout
        translated amino acids (proteins) in FASTA format

    """
    from .utils import filter_annotations

    # load annotation
    Genes, parse_errors = tbl2dict(tbl, fasta, table=table)
    Genes = filter_annotations(Genes, grep=grep, grepv=grepv)
    # write to transcript fasta
    _dict2transcripts(Genes, output=output)


def tbl2cdstranscripts(tbl, fasta, output=False, table=1, grep=[], grepv=[]):
    """Convert NCBI TBL format to CDS transcript [no UTRS] in FASTA format.

    Will parse NCBI TBL format into GFFtk annotation dictionary and then write
    CDS transcripts in FASTA format.

    Parameters
    ----------
    tbl : filename
        genome annotation text file in NCBI tbl format
    fasta : filename
        genome sequence in FASTA format
    table : int, default=1
        codon table [1]
    output : str, default=sys.stdout
        translated amino acids (proteins) in FASTA format

    """
    from .utils import filter_annotations

    # load annotation
    Genes, parse_errors = tbl2dict(tbl, fasta, table=table)
    Genes = filter_annotations(Genes, grep=grep, grepv=grepv)
    # write to CDS transcript fasta
    _dict2cdstranscripts(Genes, output=output)


def gff2gff3(gff, fasta, output=False, table=1, debug=False, grep=[], grepv=[], url_encode=False):
    """Convert GFF3 format to GFF3 format with filtering.

    Will parse GFF3 format into GFFtk annotation dictionary, apply filtering, and then write to GFF3 output.
    This is useful for filtering GFF3 files. Default is to write to stdout.

    Parameters
    ----------
    gff : filename
        genome annotation text file in GFF3 format
    fasta : filename
        genome sequence in FASTA format
    table : int, default=1
        codon table [1]
    debug : bool, default=False
        print debug information to stderr
    output : str, default=sys.stdout
        annotation file in GFF3 format
    grep : list, default=[]
        Filter gene models, keep matches. [key:value]
    grepv : list, default=[]
        Filter gene models, remove matches [key:value]

    """
    from .utils import filter_annotations

    # load annotation
    Genes = gff2dict(gff, fasta, table=table, debug=debug)
    # apply filtering
    Genes = filter_annotations(Genes, grep=grep, grepv=grepv)
    # write to GFF3 format
    dict2gff3(Genes, output=output, url_encode=url_encode)


def gff2gtf(gff, fasta, output=False, table=1, debug=False, grep=[], grepv=[]):
    """Convert GFF3 format to GTF format.

    Will parse GFF3 format into GFFtk annotation dictionary and then write to GTF output.
    Only coding genes are output with this method. Default is to write to stdout.

    Parameters
    ----------
    gff : filename
        genome annotation text file in NCBI tbl format
    fasta : filename
        genome sequence in FASTA format
    table : int, default=1
        codon table [1]
    debug : bool, default=False
        print debug information to stderr
    output : str, default=sys.stdout
        annotation file in GTF format
    grep : list, default=[]
        Filter gene models, keep matches. [key:value]
    grepv : list, default=[]
        Filter gene models, remove matches [key:value]

    """
    from .utils import filter_annotations

    # load annotation
    Genes = gff2dict(gff, fasta, table=table, debug=debug)
    # apply filtering
    Genes = filter_annotations(Genes, grep=grep, grepv=grepv)
    # write to GTF format
    dict2gtf(Genes, output=output)


def _resolve_fasta_lengths(gff, fasta):
    if fasta is None or fasta is False:
        from .gff import is_combined_gff_fasta, split_combined_gff_fasta

        if is_combined_gff_fasta(gff):
            _, fasta_content = split_combined_gff_fasta(gff)
            return fasta2lengths(fasta_content)
    return fasta2lengths(fasta)


def gff2gbff(
    gff,
    fasta,
    output=False,
    table=1,
    organism=False,
    strain=False,
    debug=False,
    tmpdir="/tmp",
    cleanup=True,
    grep=[],
    grepv=[],
):
    """Convert GFF3 format to GenBank format.

    Will parse GFF3 format into GFFtk annotation dictionary and then write to GenBank output.

    Parameters
    ----------
    gff : filename
        genome annotation text file in NCBI tbl format
    fasta : filename
        genome sequence in FASTA format
    table : int, default=1
        codon table [1]
    output : str, default=sys.stdout
        annotation file in GenBank format

    """
    from .utils import filter_annotations

    os.makedirs(tmpdir, exist_ok=True)
    tmpTbl = os.path.join(tmpdir, f"{uuid.uuid4()}.tbl")
    tmpFasta = None

    def _sortDict(d):
        return (d[1]["location"][0], d[1]["location"][1])

    try:
        # load gff into dictionary
        Genes = gff2dict(gff, fasta, table=table, debug=debug)
        Genes = filter_annotations(Genes, grep=grep, grepv=grepv)
        # now sort the dictionary
        sGenes = sorted(iter(Genes.items()), key=_sortDict)
        sortedGenes = OrderedDict(sGenes)
        scaff2genes = {}
        for k, v in list(sortedGenes.items()):
            scaff2genes.setdefault(v["contig"], []).append(k)
        # get contig lengths and genome fasta path
        fasta_for_asn = fasta
        if fasta is None or fasta is False:
            from .gff import is_combined_gff_fasta, split_combined_gff_fasta

            if is_combined_gff_fasta(gff):
                _, fasta_content = split_combined_gff_fasta(gff)
                tmpFasta = os.path.join(tmpdir, f"{uuid.uuid4()}.fa")
                with open(tmpFasta, "w") as out_fa:
                    out_fa.write(fasta_content.getvalue())
                fasta_for_asn = tmpFasta
        scaffLen = fasta2lengths(fasta_for_asn)
        # finally write output
        dict2tbl(
            sortedGenes,
            scaff2genes,
            scaffLen,
            "CFMR",
            "12345",
            [],
            output=tmpTbl,
            annotations=True,
            external=True,
        )
        # write to Genbank format via table2asn
        table2asn(
            tmpTbl,
            fasta_for_asn,
            output=output,
            table=table,
            organism=organism,
            strain=strain,
            tmpdir=tmpdir,
            cleanup=cleanup,
        )
    finally:
        if os.path.exists(tmpTbl):
            os.remove(tmpTbl)
        if tmpFasta and os.path.exists(tmpFasta):
            os.remove(tmpFasta)


def gtf2gff(gff, fasta, output=False, table=1, debug=False, grep=[], grepv=[]):
    """Convert GTF format to GFF format.

    Will parse GTF format into GFFtk annotation dictionary and then write to GFF3 output.
    Only coding genes are output with this method. Default is to write to stdout.

    Parameters
    ----------
    gff : filename
        genome annotation text file in NCBI tbl format
    fasta : filename
        genome sequence in FASTA format
    table : int, default=1
        codon table [1]
    debug : bool, default=False
        print debug information to stderr
    output : str, default=sys.stdout
        annotation file in GTF format

    """
    from .utils import filter_annotations

    # load annotation
    Genes = gtf2dict(gff, fasta, table=table, debug=debug)
    Genes = filter_annotations(Genes, grep=grep, grepv=grepv)
    # write to GFF3 format
    dict2gff3(Genes, output=output)


def gtf2gbff(
    gtf,
    fasta,
    output=False,
    table=1,
    organism=False,
    strain=False,
    debug=False,
    tmpdir="/tmp",
    cleanup=True,
    grep=[],
    grepv=[],
):
    """Convert GTF format to GenBank format.

    Will parse GTF format into GFFtk annotation dictionary and then write to GenBank output.

    Parameters
    ----------
    gtf : filename
        genome annotation text file in NCBI tbl format
    fasta : filename
        genome sequence in FASTA format
    table : int, default=1
        codon table [1]
    output : str, default=sys.stdout
        annotation file in GenBank format

    """
    from .utils import filter_annotations

    os.makedirs(tmpdir, exist_ok=True)
    tmpTbl = os.path.join(tmpdir, f"{uuid.uuid4()}.tbl")

    def _sortDict(d):
        return (d[1]["location"][0], d[1]["location"][1])

    try:
        # load gtf into dictionary
        Genes = gtf2dict(gtf, fasta, table=table, debug=debug)
        Genes = filter_annotations(Genes, grep=grep, grepv=grepv)
        # now sort the dictionary
        sGenes = sorted(iter(Genes.items()), key=_sortDict)
        sortedGenes = OrderedDict(sGenes)
        scaff2genes = {}
        for k, v in list(sortedGenes.items()):
            scaff2genes.setdefault(v["contig"], []).append(k)
        # get contig lengths
        scaffLen = fasta2lengths(fasta)
        # finally write output
        dict2tbl(
            sortedGenes,
            scaff2genes,
            scaffLen,
            "CFMR",
            "12345",
            [],
            output=tmpTbl,
            annotations=True,
            external=True,
        )
        # write to Genbank format via table2asn
        table2asn(
            tmpTbl,
            fasta,
            output=output,
            table=table,
            organism=organism,
            strain=strain,
            tmpdir=tmpdir,
            cleanup=cleanup,
        )
    finally:
        if os.path.exists(tmpTbl):
            os.remove(tmpTbl)


def gff2tbl(gff, fasta, output=False, table=1, debug=False, grep=[], grepv=[]):
    """Convert GFF3 format to NCBI TBL format .

    Will parse GFF3 annotation format into GFFtk annotation dictionary and then write to
    NCBI TBL output. Default is to write to stdout.

    Parameters
    ----------
    gff : filename
        genome annotation text file in GFF3 format
    fasta : filename
        genome sequence in FASTA format
    table : int, default=1
        codon table [1]
    debug : bool, default=False
        print debug information to stderr
    output : str, default=sys.stdout
        annotation file in NCBI TBL format

    """
    from .utils import filter_annotations

    def _sortDict(d):
        return (d[1]["location"][0], d[1]["location"][1])

    # load gff into dictionary
    Genes = gff2dict(gff, fasta, table=table, debug=debug)
    Genes = filter_annotations(Genes, grep=grep, grepv=grepv)
    # now sort the dictionary
    sGenes = sorted(iter(Genes.items()), key=_sortDict)
    sortedGenes = OrderedDict(sGenes)
    scaff2genes = {}
    for k, v in list(sortedGenes.items()):
        scaff2genes.setdefault(v["contig"], []).append(k)
    # get contig lengths
    scaffLen = _resolve_fasta_lengths(gff, fasta)
    # finally write output
    errors, duplicates, pseudo, nocds = dict2tbl(
        sortedGenes,
        scaff2genes,
        scaffLen,
        "CFMR",
        "12345",
        [],
        output=output,
        annotations=True,
        external=True,
    )


def gtf2tbl(gff, fasta, output=False, table=1, debug=False, grep=[], grepv=[]):
    """Convert GTF format to NCBI TBL format .

    Will parse GTF annotation format into GFFtk annotation dictionary and then write to
    NCBI TBL output. Default is to write to stdout.

    Parameters
    ----------
    gff : filename
        genome annotation text file in GTF format
    fasta : filename
        genome sequence in FASTA format
    table : int, default=1
        codon table [1]
    debug : bool, default=False
        print debug information to stderr
    output : str, default=sys.stdout
        annotation file in NCBI TBL format

    """
    from .utils import filter_annotations

    def _sortDict(d):
        return (d[1]["location"][0], d[1]["location"][1])

    # load gtf into dictionary
    Genes = gtf2dict(gff, fasta, table=table, debug=debug)
    Genes = filter_annotations(Genes, grep=grep, grepv=grepv)
    # now sort the dictionary
    sGenes = sorted(iter(Genes.items()), key=_sortDict)
    sortedGenes = OrderedDict(sGenes)
    scaff2genes = {}
    for k, v in list(sortedGenes.items()):
        scaff2genes.setdefault(v["contig"], []).append(k)
    # get contig lengths
    scaffLen = fasta2lengths(fasta)
    # finally write output
    errors, duplicates, pseudo, nocds = dict2tbl(
        sortedGenes,
        scaff2genes,
        scaffLen,
        "CFMR",
        "12345",
        [],
        output=output,
        annotations=True,
        external=True,
    )


def gtf2proteins(
    gff, fasta, output=False, table=1, strip_stop=False, debug=False, grep=[], grepv=[]
):
    """Convert GTF format to translated protein FASTA format.

    Will parse GTF format into GFFtk annotation dictionary and then write protein coding
    translations to FASTA format.

    Parameters
    ----------
    gff : filename
        genome annotation text file in GTF format
    fasta : filename
        genome sequence in FASTA format
    table : int, default=1
        codon table [1]
    strip_stop : bool, default=False
        remove stop codons (*) from translation
    debug : bool, default=False
        print debug information to stderr
    output : str, default=sys.stdout
        translated amino acids (proteins) in FASTA format

    """
    from .utils import filter_annotations

    # load gtf into dictionary
    Genes = gtf2dict(gff, fasta, table=table, debug=debug)
    Genes = filter_annotations(Genes, grep=grep, grepv=grepv)
    # write to protein fasta
    _dict2proteins(Genes, output=output, strip_stop=strip_stop)


def gtf2transcripts(gff, fasta, output=False, table=1, debug=False, grep=[], grepv=[]):
    """Convert GTF format to transcript FASTA format.

    Will parse GTF format into GFFtk annotation dictionary and then write
    transcripts in FASTA format.

    Parameters
    ----------
    gff : filename
        genome annotation text file in GTF format
    fasta : filename
        genome sequence in FASTA format
    table : int, default=1
        codon table [1]
    debug : bool, default=False
        print debug information to stderr
    output : str, default=sys.stdout
        translated amino acids (proteins) in FASTA format

    """
    from .utils import filter_annotations

    # load gtf into dictionary
    Genes = gtf2dict(gff, fasta, table=table, debug=debug)
    Genes = filter_annotations(Genes, grep=grep, grepv=grepv)
    # write to transcript fasta
    _dict2transcripts(Genes, output=output)


def gtf2cdstranscripts(gff, fasta, output=False, table=1, debug=False, grep=[], grepv=[]):
    """Convert GTF format to CDS transcript [no UTRs] FASTA format.

    Will parse GFF3 format into GFFtk annotation dictionary and then write
    CDS transcripts in FASTA format.

    Parameters
    ----------
    gff : filename
        genome annotation text file in GTF format
    fasta : filename
        genome sequence in FASTA format
    table : int, default=1
        codon table [1]
    debug : bool, default=False
        print debug information to stderr
    output : str, default=sys.stdout
        translated amino acids (proteins) in FASTA format

    """
    from .utils import filter_annotations

    # load gtf into dictionary
    Genes = gtf2dict(gff, fasta, table=table, debug=debug)
    Genes = filter_annotations(Genes, grep=grep, grepv=grepv)
    # write to CDS transcript fasta
    _dict2cdstranscripts(Genes, output=output)


def gff2combined(gff, fasta, output=False, table=1, debug=False, grep=[], grepv=[]):
    """Convert GFF3 and FASTA to combined GFF3+FASTA format.

    Will parse GFF3 format into GFFtk annotation dictionary and then write
    to combined GFF3+FASTA format with both annotations and sequences.

    Parameters
    ----------
    gff : filename
        genome annotation text file in GFF3 format
    fasta : filename
        genome sequence in FASTA format
    table : int, default=1
        codon table [1]
    debug : bool, default=False
        print debug information to stderr
    output : str, default=sys.stdout
        combined GFF3+FASTA format file
    grep : list, default=[]
        filter results to only include gene models with locus_tag matching grep
    grepv : list, default=[]
        filter results to exclude gene models with locus_tag matching grepv

    """
    from .fasta import fasta2dict
    from .utils import filter_annotations

    # Handle combined input file case
    if fasta is None or fasta is False:
        fasta = gff

    # load gff into dictionary
    Genes = gff2dict(gff, fasta, table=table, debug=debug)

    # load fasta sequences
    SeqRecords = fasta2dict(fasta)

    # apply filters if specified
    Genes = filter_annotations(Genes, grep=grep, grepv=grepv)

    # write to combined format
    dict2combined_gff_fasta(Genes, SeqRecords, output=output, debug=debug)
