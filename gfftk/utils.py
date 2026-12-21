import errno
import os
import re


def readBlocks(source, pattern):
    buffer = []
    for line in source:
        if isinstance(line, bytes):
            line = line.decode("utf-8")
        if line.startswith(pattern):
            if buffer:
                yield buffer
            buffer = [line]
        else:
            buffer.append(line)
    if buffer:
        yield buffer


def readBlocks2(source, startpattern, endpattern):
    buffer = []
    for line in source:
        if isinstance(line, bytes):
            line = line.decode("utf-8")
        if line.startswith(startpattern) or line.endswith(endpattern):
            if buffer:
                yield buffer
            buffer = [line]
        else:
            buffer.append(line)
    if buffer:
        yield buffer


def check_inputs(inputs):
    for filename in inputs:
        if filename is not None and not is_file(filename):
            raise FileNotFoundError(errno.ENOENT, os.strerror(errno.ENOENT), filename)


def is_file(f):
    if os.path.isfile(f):
        return True
    else:
        return False


def is_gzipped(filepath):
    """Checks if a file is gzipped."""
    with open(filepath, "rb") as f:
        return f.read(2) == b"\x1f\x8b"


def is_text_file(filepath):
    """Checks if a file is likely a text file (rejects NUL bytes and invalid UTF-8)."""
    try:
        with open(filepath, "rb") as f:
            chunk = f.read(4096)
        if b"\x00" in chunk:
            return False
        chunk.decode("utf-8")
        return True
    except UnicodeDecodeError:
        return False


def check_file_type(filepath):
    """Checks if a file is text, gzipped binary, or other binary."""
    if is_gzipped(filepath):
        return "gzipped binary"
    elif is_text_file(filepath):
        return "text"
    else:
        return "binary"


def which2(program):
    def is_exe(fpath):
        return os.path.isfile(fpath) and os.access(fpath, os.X_OK)

    fpath, fname = os.path.split(program)
    if fpath:
        if is_exe(program):
            return program
    else:
        for path in os.environ.get("PATH", "").split(os.pathsep):
            path = path.strip('"')
            exe_file = os.path.join(path, program)
            if is_exe(exe_file):
                return exe_file
    return None


def test_table2asn_functional():
    """Test if table2asn binary is functional by running it with -help flag.

    Returns
    -------
    bool
        True if table2asn runs successfully, False otherwise
    """
    import os
    import subprocess

    try:
        # Run table2asn with -help flag and capture output
        # Use DEVNULL to suppress output and set a timeout to prevent hanging
        with open(os.devnull, "w") as devnull:
            result = subprocess.run(
                ["table2asn", "-help"],
                stdout=devnull,
                stderr=devnull,
                timeout=10,  # 10 second timeout
                check=False,  # Don't raise exception on non-zero exit
            )
        # table2asn -help typically returns 0 or 1, both indicate it's working
        # If it returns something like 127 (command not found), it's not working
        return result.returncode in [0, 1]
    except (
        subprocess.TimeoutExpired,
        subprocess.CalledProcessError,
        FileNotFoundError,
        OSError,
    ):
        return False


class _PipeFile:
    """File-like wrapper around a subprocess pipe that waits for exit on close."""

    def __init__(self, proc, stream, dest_fh=None):
        self._proc = proc
        self._stream = stream
        self._dest_fh = dest_fh
        self._closed = False

    def __getattr__(self, name):
        return getattr(self._stream, name)

    def __iter__(self):
        return iter(self._stream)

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, tb):
        self.close()
        return False

    def close(self):
        if self._closed:
            return
        self._closed = True
        try:
            self._stream.close()
        finally:
            try:
                self._proc.wait()
            finally:
                if self._dest_fh is not None:
                    self._dest_fh.close()


def _normalize_compressed_mode(mode):
    if "b" in mode or "t" in mode:
        return mode
    return mode + "t"


def _open_external_compressor(prog, filename, mode="r", buff=1024 * 1024):
    import subprocess

    if "r" in mode:
        if not os.path.isfile(filename):
            raise FileNotFoundError(errno.ENOENT, os.strerror(errno.ENOENT), filename)
        proc = subprocess.Popen(
            [prog, "-dc", filename],
            bufsize=buff,
            stdout=subprocess.PIPE,
            universal_newlines=True,
        )
        return _PipeFile(proc, proc.stdout)
    elif "w" in mode:
        dest_fh = open(filename, "wb")
        try:
            proc = subprocess.Popen(
                [prog],
                bufsize=buff,
                stdin=subprocess.PIPE,
                stdout=dest_fh,
                universal_newlines=True,
            )
        except Exception:
            dest_fh.close()
            raise
        return _PipeFile(proc, proc.stdin, dest_fh)
    return None


def open_pipe(command, mode="r", buff=1024 * 1024):
    import subprocess

    if "r" in mode:
        proc = subprocess.Popen(
            command,
            shell=True,
            bufsize=buff,
            stdout=subprocess.PIPE,
            universal_newlines=True,
        )
        return _PipeFile(proc, proc.stdout)
    elif "w" in mode:
        proc = subprocess.Popen(
            command,
            shell=True,
            bufsize=buff,
            universal_newlines=True,
            stdin=subprocess.PIPE,
        )
        return _PipeFile(proc, proc.stdin)
    return None


NORMAL = 0
PROCESS = 1
PARALLEL = 2

WHICH_BZIP2 = which2("bzip2")
WHICH_PBZIP2 = which2("pbzip2")


def open_bz2(filename, mode="r", buff=1024 * 1024, external=PARALLEL):
    if external is None or external == NORMAL or "b" in mode or "a" in mode:
        import bz2

        return bz2.open(filename, _normalize_compressed_mode(mode))
    elif external == PROCESS:
        if not WHICH_BZIP2:
            return open_bz2(filename, mode, buff, NORMAL)
        return _open_external_compressor("bzip2", filename, mode, buff)
    elif external == PARALLEL:
        if not WHICH_PBZIP2:
            return open_bz2(filename, mode, buff, PROCESS)
        return _open_external_compressor("pbzip2", filename, mode, buff)
    return None


WHICH_GZIP = which2("gzip")
WHICH_PIGZ = which2("pigz")


def open_gz(filename, mode="r", buff=1024 * 1024, external=PARALLEL):
    if external is None or external == NORMAL or "b" in mode or "a" in mode:
        import gzip

        return gzip.open(filename, _normalize_compressed_mode(mode))
    elif external == PROCESS:
        if not WHICH_GZIP:
            return open_gz(filename, mode, buff, NORMAL)
        return _open_external_compressor("gzip", filename, mode, buff)
    elif external == PARALLEL:
        if not WHICH_PIGZ:
            return open_gz(filename, mode, buff, PROCESS)
        return _open_external_compressor("pigz", filename, mode, buff)
    return None


WHICH_XZ = which2("xz")


def open_xz(filename, mode="r", buff=1024 * 1024, external=PARALLEL):
    if external is None or external == NORMAL or "b" in mode or "a" in mode or not WHICH_XZ:
        import lzma

        return lzma.open(filename, _normalize_compressed_mode(mode))
    return _open_external_compressor("xz", filename, mode, buff)


def zopen(filename, mode="r", buff=1024 * 1024, external=PARALLEL):
    """
    Open pipe, zipped, or unzipped file automagically

    # external == 0: normal zip libraries
    # external == 1: (zcat, gzip) or (bzcat, bzip2)
    # external == 2: (pigz -dc, pigz) or (pbzip2 -dc, pbzip2)
    """
    if "r" in mode and "w" in mode:
        return None
    if filename.startswith("!"):
        return open_pipe(filename[1:], mode, buff)
    elif filename.endswith(".bz2"):
        return open_bz2(filename, mode, buff, external)
    elif filename.endswith(".gz"):
        return open_gz(filename, mode, buff, external)
    elif filename.endswith(".xz"):
        return open_xz(filename, mode, buff, external)
    else:
        return open(filename, mode, buff)
    return None


def filter_annotations(annotations, grep=None, grepv=None):
    """Filter annotations based on grep and grepv patterns.

    Parameters
    ----------
    annotations : dict
        GFFtk annotation dictionary keyed by gene ID
    grep : list, optional
        List of patterns to keep (format: "key:pattern" or "key:pattern:flags")
    grepv : list, optional
        List of patterns to remove (format: "key:pattern" or "key:pattern:flags")

    Returns
    -------
    dict
        Filtered annotation dictionary

    Examples
    --------
    # Keep only genes with "kinase" in product
    filtered = filter_annotations(genes, grep=["product:kinase"])

    # Remove genes from specific source
    filtered = filter_annotations(genes, grepv=["source:augustus"])

    # Case-insensitive matching
    filtered = filter_annotations(genes, grep=["product:kinase:i"])
    """
    if not grep and not grepv:
        return annotations

    if grep is None:
        grep = []
    if grepv is None:
        grepv = []

    # Parse and pre-compile grep patterns once
    grep_patterns = []
    for pattern in grep:
        key, pat, flags = _parse_filter_pattern(pattern)
        grep_patterns.append((key, pat, flags, _compile_filter_pattern(pat, flags)))

    # Parse and pre-compile grepv patterns once
    grepv_patterns = []
    for pattern in grepv:
        key, pat, flags = _parse_filter_pattern(pattern)
        grepv_patterns.append((key, pat, flags, _compile_filter_pattern(pat, flags)))

    filtered_annotations = {}

    for gene_id, gene_data in annotations.items():
        # Check if gene should be kept based on grep patterns
        keep_gene = True

        # If grep patterns exist, gene must match at least one
        if grep_patterns:
            keep_gene = False
            for key, pattern, flags, compiled in grep_patterns:
                if _match_gene_pattern(gene_data, key, pattern, flags, compiled_pattern=compiled):
                    keep_gene = True
                    break

        # If gene passes grep filter, check grepv patterns
        if keep_gene and grepv_patterns:
            for key, pattern, flags, compiled in grepv_patterns:
                if _match_gene_pattern(gene_data, key, pattern, flags, compiled_pattern=compiled):
                    keep_gene = False
                    break

        if keep_gene:
            filtered_annotations[gene_id] = gene_data

    return filtered_annotations


def _compile_filter_pattern(pattern, flags):
    re_flags = 0
    if "i" in flags.lower():
        re_flags |= re.IGNORECASE
    if "m" in flags.lower():
        re_flags |= re.MULTILINE
    if "s" in flags.lower():
        re_flags |= re.DOTALL
    try:
        return re.compile(pattern, re_flags)
    except re.error as e:
        raise ValueError(f"Invalid regex pattern '{pattern}': {e}")


def _parse_filter_pattern(pattern_str):
    """Parse a filter pattern string into components.

    Parameters
    ----------
    pattern_str : str
        Pattern in format "key:pattern" or "key:pattern:flags"

    Returns
    -------
    tuple
        (key, pattern, flags) where flags is a string of regex flags
    """
    if ":" not in pattern_str:
        raise ValueError(
            f"Invalid filter pattern: {pattern_str}. Expected format: 'key:pattern' or 'key:pattern:flags'"
        )

    key, rest = pattern_str.split(":", 1)
    if ":" in rest:
        cand_pattern, cand_flags = rest.rsplit(":", 1)
        lower_flags = cand_flags.lower()
        if (
            cand_flags
            and len(cand_flags) <= 3
            and set(lower_flags).issubset({"i", "m", "s"})
            and len(set(lower_flags)) == len(lower_flags)
        ):
            return key, cand_pattern, cand_flags
    return key, rest, ""


def _match_gene_pattern(gene_data, key, pattern, flags, compiled_pattern=None):
    """Check if a gene matches a specific pattern.

    Parameters
    ----------
    gene_data : dict
        Gene annotation data
    key : str
        Key to search in (e.g., 'product', 'source', 'note')
    pattern : str
        Regular expression pattern to match
    flags : str
        Regex flags (i=ignore case, m=multiline, etc.)
    compiled_pattern : re.Pattern, optional
        Pre-compiled regex pattern

    Returns
    -------
    bool
        True if pattern matches, False otherwise
    """
    # Get the value(s) to search
    if key not in gene_data:
        return False

    value = gene_data[key]
    if value is None:
        return False

    # Handle different value types
    search_strings = []
    if isinstance(value, str):
        search_strings = [value]
    elif isinstance(value, list):
        # Flatten nested lists and convert to strings (preserving False and 0)
        for item in value:
            if isinstance(item, list):
                search_strings.extend([str(x) for x in item if x is not None and x != ""])
            elif item is not None and item != "":
                search_strings.append(str(item))
    else:
        search_strings = [str(value)]

    if compiled_pattern is None:
        compiled_pattern = _compile_filter_pattern(pattern, flags)

    for search_str in search_strings:
        if compiled_pattern.search(search_str):
            return True

    return False
