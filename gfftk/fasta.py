import io
import os
from collections import OrderedDict

from .utils import zopen


class FASTA:
    """Class for handling FASTA files."""

    def __init__(self, fasta_file):
        """Initialize the FASTA object.

        Args:
            fasta_file (str): Path to the FASTA file
        """
        self.fasta_file = fasta_file
        self.sequences = {}
        self._load_sequences()

    def _load_sequences(self):
        """Load sequences from the FASTA file."""
        if not os.path.isfile(self.fasta_file):
            raise FileNotFoundError(f"FASTA file not found: {self.fasta_file}")

        with zopen(self.fasta_file) as f:
            for title, seq in fastaparser(f):
                # Extract the contig name from the title
                contig = title.split()[0]
                self.sequences[contig] = seq

    def get_seq(self, contig):
        """Get the sequence for a contig.

        Args:
            contig (str): Contig name

        Returns:
            str: Sequence for the contig
        """
        return self.sequences.get(contig, "")


codon_table = {
    1: {
        "start": ["ATG"],
        "table": {
            "TTT": "F",
            "TTC": "F",
            "TTA": "L",
            "TTG": "L",
            "TCT": "S",
            "TCC": "S",
            "TCA": "S",
            "TCG": "S",
            "TAT": "Y",
            "TAC": "Y",
            "TGT": "C",
            "TGC": "C",
            "TGG": "W",
            "CTT": "L",
            "CTC": "L",
            "CTA": "L",
            "CTG": "L",
            "CCT": "P",
            "CCC": "P",
            "CCA": "P",
            "CCG": "P",
            "CAT": "H",
            "CAC": "H",
            "CAA": "Q",
            "CAG": "Q",
            "CGT": "R",
            "CGC": "R",
            "CGA": "R",
            "CGG": "R",
            "ATT": "I",
            "ATC": "I",
            "ATA": "I",
            "ATG": "M",
            "ACT": "T",
            "ACC": "T",
            "ACA": "T",
            "ACG": "T",
            "AAT": "N",
            "AAC": "N",
            "AAA": "K",
            "AAG": "K",
            "AGT": "S",
            "AGC": "S",
            "AGA": "R",
            "AGG": "R",
            "GTT": "V",
            "GTC": "V",
            "GTA": "V",
            "GTG": "V",
            "GCT": "A",
            "GCC": "A",
            "GCA": "A",
            "GCG": "A",
            "GAT": "D",
            "GAC": "D",
            "GAA": "E",
            "GAG": "E",
            "GGT": "G",
            "GGC": "G",
            "GGA": "G",
            "GGG": "G",
            "TAA": "*",
            "TAG": "*",
            "TGA": "*",
        },
    },
    11: {
        "start": ["TTG", "CTG", "ATT", "ATC", "ATA", "ATG", "GTG"],
        "table": {
            "TTT": "F",
            "TTC": "F",
            "TTA": "L",
            "TTG": "L",
            "TCT": "S",
            "TCC": "S",
            "TCA": "S",
            "TCG": "S",
            "TAT": "Y",
            "TAC": "Y",
            "TGT": "C",
            "TGC": "C",
            "TGG": "W",
            "CTT": "L",
            "CTC": "L",
            "CTA": "L",
            "CTG": "L",
            "CCT": "P",
            "CCC": "P",
            "CCA": "P",
            "CCG": "P",
            "CAT": "H",
            "CAC": "H",
            "CAA": "Q",
            "CAG": "Q",
            "CGT": "R",
            "CGC": "R",
            "CGA": "R",
            "CGG": "R",
            "ATT": "I",
            "ATC": "I",
            "ATA": "I",
            "ATG": "M",
            "ACT": "T",
            "ACC": "T",
            "ACA": "T",
            "ACG": "T",
            "AAT": "N",
            "AAC": "N",
            "AAA": "K",
            "AAG": "K",
            "AGT": "S",
            "AGC": "S",
            "AGA": "R",
            "AGG": "R",
            "GTT": "V",
            "GTC": "V",
            "GTA": "V",
            "GTG": "V",
            "GCT": "A",
            "GCC": "A",
            "GCA": "A",
            "GCG": "A",
            "GAT": "D",
            "GAC": "D",
            "GAA": "E",
            "GAG": "E",
            "GGT": "G",
            "GGC": "G",
            "GGA": "G",
            "GGG": "G",
            "TAA": "*",
            "TAG": "*",
            "TGA": "*",
        },
    },
}


_REVCOMP_MAP = {
    "A": "T",
    "C": "G",
    "G": "C",
    "T": "A",
    "U": "A",
    "M": "K",
    "R": "Y",
    "W": "W",
    "S": "S",
    "Y": "R",
    "K": "M",
    "V": "B",
    "H": "D",
    "D": "H",
    "B": "V",
    "X": "X",
    "N": "N",
}
_REVCOMP_TABLE = {i: "N" for i in range(128)}
for _src, _dst in _REVCOMP_MAP.items():
    _REVCOMP_TABLE[ord(_src)] = _dst
    _REVCOMP_TABLE[ord(_src.lower())] = _dst


def RevComp(s):
    if not s:
        return ""
    return (
        s.translate(_REVCOMP_TABLE)[::-1]
        if s.isascii()
        else "".join(_REVCOMP_MAP.get(ch, "N") for ch in s.upper()[::-1])
    )


def translate(dna, strand, phase, table=1):
    """Translates DNA sequence into proteins.

    Takes DNA (or rather cDNA sequence) and translates to proteins/amino acids.
    It requires the DNA sequence, the strand, translation phase, and translation
    table.

    Parameters
    ----------
    dna : str
        DNA (cDNA) sequence as nucleotides
    strand : str, (+/-)
        strand to translate (+ or -)
    phase : int
        phase to start translation [0,1,2]
    table : int, default=1
        translation table [1]

    Returns
    -------
    protSeq : str
        string of translated amino acid sequence

    """
    if strand == "-" or strand == -1:
        seq = RevComp(dna)
    else:
        seq = dna.upper().replace("U", "T")
    if phase:
        seq = seq[phase:]

    tbl_entry = codon_table[table]
    start_codons = tbl_entry["start"]
    trans_map = tbl_entry["table"]
    n_usable = len(seq) - 2
    if n_usable <= 0:
        return ""

    protSeq = []
    # Only treat codon 0 as an initiation codon when phase == 0
    first_codon = seq[0:3]
    if phase == 0 and first_codon in start_codons:
        protSeq.append("M")
    else:
        protSeq.append(trans_map.get(first_codon, "X"))
    for idx in range(3, n_usable, 3):
        protSeq.append(trans_map.get(seq[idx : idx + 3], "X"))
    return "".join(protSeq)


def fastaparser(handle):
    # Skip any text before the first record (e.g. blank lines, comments)
    for line in handle:
        if isinstance(line, bytes):
            line = line.decode()
        if line.startswith(">"):
            title = line[1:].rstrip()
            break
    else:
        # no break encountered - probably an empty file
        return
    lines = []
    for line in handle:
        if isinstance(line, bytes):
            line = line.decode()
        if line.startswith(">"):
            yield title, "".join(lines).replace(" ", "").replace("\r", "")
            lines = []
            title = line[1:].rstrip()
            continue
        lines.append(line.rstrip())
    yield title, "".join(lines).replace(" ", "").replace("\r", "")


def fasta2dict(fasta, full_header=False):
    """Read FASTA file to dictionary.

    This is same as biopython SeqIO.to_dict(), return dictionary
    keyed by contig name and value is the sequence string.

    Parameters
    ----------
    fasta : filename
        FASTA input file (can be gzipped)
    full_header : bool, default=False
        return full header for contig names, default is split at first space

    Returns
    -------
    seqs : dict
        returns OrderedDict() of header: seq

    """
    seqs = OrderedDict()
    is_stream = isinstance(fasta, (io.BytesIO, io.StringIO))
    if is_stream:
        fasta.seek(0)
        infile = fasta
    else:
        infile = zopen(fasta)
    try:
        for title, seq in fastaparser(infile):
            if not full_header:
                parts = title.split()
                if not parts:
                    continue
                title = parts[0]
            seqs[title] = seq
    finally:
        if not is_stream:
            infile.close()
    return seqs


def fasta2headers(fasta, full_header=False):
    """Read FASTA file set of headers.

    Simple function to read FASTA file and return set of contig names

    Parameters
    ----------
    fasta : filename
        FASTA input file (can be gzipped)
    full_header : bool, default=False
        return full header for contig names, default is split at first space

    Returns
    -------
    headers : set
        returns set() of header names

    """
    headers = set()
    is_stream = isinstance(fasta, (io.BytesIO, io.StringIO))
    if is_stream:
        fasta.seek(0)
        infile = fasta
    else:
        infile = zopen(fasta)
    try:
        for line in infile:
            if isinstance(line, bytes):
                line = line.decode()
            if line.startswith(">"):
                title = line[1:].rstrip()
                if not full_header:
                    parts = title.split()
                    if not parts:
                        continue
                    title = parts[0]
                headers.add(title)
    finally:
        if not is_stream:
            infile.close()
    return headers


def fasta2lengths(fasta, full_header=False):
    """Read FASTA file to dictionary of sequence lengths.

    Reads FASTA file (optionally gzipped) and returns dictionary of
    contig header names as keys with length of sequences as values

    Parameters
    ----------
    fasta : filename
        FASTA input file (can be gzipped)
    full_header : bool, default=False
        return full header for contig names, default is split at first space

    Returns
    -------
    seqs : dict
        returns dictionary of header: len(seq)

    """
    seqs = {}
    is_stream = isinstance(fasta, (io.BytesIO, io.StringIO))
    if is_stream:
        fasta.seek(0)
        infile = fasta
    else:
        infile = zopen(fasta)
    try:
        title = None
        length = 0
        for line in infile:
            if isinstance(line, bytes):
                line = line.decode()
            if line.startswith(">"):
                if title is not None:
                    seqs[title] = length
                raw_title = line[1:].rstrip()
                if full_header:
                    title = raw_title
                else:
                    parts = raw_title.split()
                    title = parts[0] if parts else None
                length = 0
            elif title is not None:
                length += len(line.rstrip().replace(" ", "").replace("\r", ""))
        if title is not None:
            seqs[title] = length
    finally:
        if not is_stream:
            infile.close()
    return seqs


def getSeqRegions(seqs, header, coordinates, coords=False):
    """From sequence dictionary return spliced coordinates.

    Takes a sequence dictionary (ie from fasta2dict), the contig name (header)
    and the coordinates to fetch (list of tuples)

    Parameters
    ----------
    seqs : dict
        dictionary of sequences keyed by contig name/ header
    header : str
        contig name (header) for sequence in seqs dictionary
    coordinates : list of tuples
        list of tuples of sequence coordinates to return [(1,10), (20,30)]

    Returns
    -------
    result : str
        returns spliced DNA sequence

    """
    # takes SeqRecord dictionary or Index, returns sequence string
    # coordinates is a list of tuples [(1,10), (20,30)]
    result = []
    sorted_coordinates = sorted(coordinates, key=lambda tup: tup[0])
    for x in sorted_coordinates:
        result.append(seqs[header][x[0] - 1 : x[1]])
    if coords:
        return "".join(result), result
    else:
        return "".join(result)


def softwrap(string, every=80):
    lines = []
    for i in range(0, len(string), every):
        lines.append(string[i : i + every])
    return "\n".join(lines)
