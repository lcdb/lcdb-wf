#!/usr/bin/env python
"""Stage CI example data from GitHub or a local lcdb-test-data/data directory."""

import argparse
import gzip
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

BRANCH = "master"
URL = "https://raw.githubusercontent.com/lcdb/lcdb-test-data/{}/data/{}"
TOPLEVEL = Path(__file__).resolve().parent.parent


def file_manifest():
    """Explicit source/destination pairs, relative to the data and deployment roots."""
    return [
        # RNA-seq references
        (
            "seq/dm6.small.fa",
            "workflows/rnaseq/data/example_data/dm6.small.fa.gz",
        ),
        (
            "annotation/dm6.small.gtf",
            "workflows/rnaseq/data/example_data/dm6.small.gtf",
        ),
        # sample1: single-end R1 and paired-end mates
        (
            "rnaseq_samples/sample1/sample1.small_R1.fastq.gz",
            "workflows/rnaseq/data/example_data/rnaseq_sample1.fq.gz",
        ),
        (
            "rnaseq_samples/sample1/sample1.small_R1.fastq.gz",
            "workflows/rnaseq/data/example_data/rnaseq_sample1PE_1.fq.gz",
        ),
        (
            "rnaseq_samples/sample1/sample1.small_R2.fastq.gz",
            "workflows/rnaseq/data/example_data/rnaseq_sample1PE_2.fq.gz",
        ),
        # sample2: single-end R1 and paired-end mates
        (
            "rnaseq_samples/sample2/sample2.small_R1.fastq.gz",
            "workflows/rnaseq/data/example_data/rnaseq_sample2.fq.gz",
        ),
        (
            "rnaseq_samples/sample2/sample2.small_R1.fastq.gz",
            "workflows/rnaseq/data/example_data/rnaseq_sample2PE_1.fq.gz",
        ),
        (
            "rnaseq_samples/sample2/sample2.small_R2.fastq.gz",
            "workflows/rnaseq/data/example_data/rnaseq_sample2PE_2.fq.gz",
        ),
        # sample3: single-end R1 and paired-end mates
        (
            "rnaseq_samples/sample3/sample3.small_R1.fastq.gz",
            "workflows/rnaseq/data/example_data/rnaseq_sample3.fq.gz",
        ),
        (
            "rnaseq_samples/sample3/sample3.small_R1.fastq.gz",
            "workflows/rnaseq/data/example_data/rnaseq_sample3PE_1.fq.gz",
        ),
        (
            "rnaseq_samples/sample3/sample3.small_R2.fastq.gz",
            "workflows/rnaseq/data/example_data/rnaseq_sample3PE_2.fq.gz",
        ),
        # sample4: single-end R1 and paired-end mates
        (
            "rnaseq_samples/sample4/sample4.small_R1.fastq.gz",
            "workflows/rnaseq/data/example_data/rnaseq_sample4.fq.gz",
        ),
        (
            "rnaseq_samples/sample4/sample4.small_R1.fastq.gz",
            "workflows/rnaseq/data/example_data/rnaseq_sample4PE_1.fq.gz",
        ),
        (
            "rnaseq_samples/sample4/sample4.small_R2.fastq.gz",
            "workflows/rnaseq/data/example_data/rnaseq_sample4PE_2.fq.gz",
        ),
        # sample5: single-end R1 and paired-end mates
        (
            "rnaseq_samples/sample5/sample5.small_R1.fastq.gz",
            "workflows/rnaseq/data/example_data/rnaseq_sample5.fq.gz",
        ),
        (
            "rnaseq_samples/sample5/sample5.small_R1.fastq.gz",
            "workflows/rnaseq/data/example_data/rnaseq_sample5PE_1.fq.gz",
        ),
        (
            "rnaseq_samples/sample5/sample5.small_R2.fastq.gz",
            "workflows/rnaseq/data/example_data/rnaseq_sample5PE_2.fq.gz",
        ),
        # sample6: single-end R1 and paired-end mates
        (
            "rnaseq_samples/sample6/sample6.small_R1.fastq.gz",
            "workflows/rnaseq/data/example_data/rnaseq_sample6.fq.gz",
        ),
        (
            "rnaseq_samples/sample6/sample6.small_R1.fastq.gz",
            "workflows/rnaseq/data/example_data/rnaseq_sample6PE_1.fq.gz",
        ),
        (
            "rnaseq_samples/sample6/sample6.small_R2.fastq.gz",
            "workflows/rnaseq/data/example_data/rnaseq_sample6PE_2.fq.gz",
        ),
        # ChIP-seq references
        (
            "seq/dm6.small.fa",
            "workflows/chipseq/data/example_data/dm6.small.fa.gz",
        ),
        (
            "annotation/dm6.small.gtf",
            "workflows/chipseq/data/example_data/dm6.small.gtf",
        ),
        # input_1: single-end R1 and paired-end mates
        (
            "chipseq_samples/input_1/input_1.tiny_R1.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_input1.fq.gz",
        ),
        (
            "chipseq_samples/input_1/input_1.tiny_R1.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_input1PE_1.fq.gz",
        ),
        (
            "chipseq_samples/input_1/input_1.tiny_R2.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_input1PE_2.fq.gz",
        ),
        # input_2: single-end R1 and paired-end mates
        (
            "chipseq_samples/input_2/input_2.tiny_R1.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_input2.fq.gz",
        ),
        (
            "chipseq_samples/input_2/input_2.tiny_R1.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_input2PE_1.fq.gz",
        ),
        (
            "chipseq_samples/input_2/input_2.tiny_R2.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_input2PE_2.fq.gz",
        ),
        # input_3: single-end R1 and paired-end mates
        (
            "chipseq_samples/input_3/input_3.tiny_R1.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_input3.fq.gz",
        ),
        (
            "chipseq_samples/input_3/input_3.tiny_R1.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_input3PE_1.fq.gz",
        ),
        (
            "chipseq_samples/input_3/input_3.tiny_R2.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_input3PE_2.fq.gz",
        ),
        # input_4: single-end R1 and paired-end mates
        (
            "chipseq_samples/input_4/input_4.tiny_R1.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_input4.fq.gz",
        ),
        (
            "chipseq_samples/input_4/input_4.tiny_R1.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_input4PE_1.fq.gz",
        ),
        (
            "chipseq_samples/input_4/input_4.tiny_R2.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_input4PE_2.fq.gz",
        ),
        # input_5: single-end R1 and paired-end mates
        (
            "chipseq_samples/input_5/input_5.tiny_R1.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_input5.fq.gz",
        ),
        (
            "chipseq_samples/input_5/input_5.tiny_R1.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_input5PE_1.fq.gz",
        ),
        (
            "chipseq_samples/input_5/input_5.tiny_R2.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_input5PE_2.fq.gz",
        ),
        # input_6: single-end R1 and paired-end mates
        (
            "chipseq_samples/input_6/input_6.tiny_R1.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_input6.fq.gz",
        ),
        (
            "chipseq_samples/input_6/input_6.tiny_R1.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_input6PE_1.fq.gz",
        ),
        (
            "chipseq_samples/input_6/input_6.tiny_R2.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_input6PE_2.fq.gz",
        ),
        # ip_1: single-end R1 and paired-end mates
        (
            "chipseq_samples/ip_1/ip_1.tiny_R1.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_ip1.fq.gz",
        ),
        (
            "chipseq_samples/ip_1/ip_1.tiny_R1.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_ip1PE_1.fq.gz",
        ),
        (
            "chipseq_samples/ip_1/ip_1.tiny_R2.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_ip1PE_2.fq.gz",
        ),
        # ip_2: single-end R1 and paired-end mates
        (
            "chipseq_samples/ip_2/ip_2.tiny_R1.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_ip2.fq.gz",
        ),
        (
            "chipseq_samples/ip_2/ip_2.tiny_R1.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_ip2PE_1.fq.gz",
        ),
        (
            "chipseq_samples/ip_2/ip_2.tiny_R2.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_ip2PE_2.fq.gz",
        ),
        # ip_3: single-end R1 and paired-end mates
        (
            "chipseq_samples/ip_3/ip_3.tiny_R1.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_ip3.fq.gz",
        ),
        (
            "chipseq_samples/ip_3/ip_3.tiny_R1.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_ip3PE_1.fq.gz",
        ),
        (
            "chipseq_samples/ip_3/ip_3.tiny_R2.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_ip3PE_2.fq.gz",
        ),
        # ip_4: single-end R1 and paired-end mates
        (
            "chipseq_samples/ip_4/ip_4.tiny_R1.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_ip4.fq.gz",
        ),
        (
            "chipseq_samples/ip_4/ip_4.tiny_R1.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_ip4PE_1.fq.gz",
        ),
        (
            "chipseq_samples/ip_4/ip_4.tiny_R2.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_ip4PE_2.fq.gz",
        ),
        # ip_5: single-end R1 and paired-end mates
        (
            "chipseq_samples/ip_5/ip_5.tiny_R1.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_ip5.fq.gz",
        ),
        (
            "chipseq_samples/ip_5/ip_5.tiny_R1.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_ip5PE_1.fq.gz",
        ),
        (
            "chipseq_samples/ip_5/ip_5.tiny_R2.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_ip5PE_2.fq.gz",
        ),
        # ip_6: single-end R1 and paired-end mates
        (
            "chipseq_samples/ip_6/ip_6.tiny_R1.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_ip6.fq.gz",
        ),
        (
            "chipseq_samples/ip_6/ip_6.tiny_R1.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_ip6PE_1.fq.gz",
        ),
        (
            "chipseq_samples/ip_6/ip_6.tiny_R2.fastq.gz",
            "workflows/chipseq/data/example_data/chipseq_ip6PE_2.fq.gz",
        ),
    ]


def _gzip_writer(write):
    """Wrap a path writer to gzip its output before staging it."""
    def compressed(tmp):
        with tempfile.TemporaryDirectory(dir=tmp.parent) as directory:
            raw = Path(directory) / "uncompressed"
            write(raw)
            with raw.open("rb") as source, tmp.open("wb") as target:
                with gzip.GzipFile(filename="", mode="wb", fileobj=target, mtime=0) as out:
                    shutil.copyfileobj(source, out)
    return compressed


def _replace_atomically(target, write):
    """Call write(tmp_path) on a temp file beside target, then move it into place.

    The temp file lives in the target's directory (not /tmp) so the final
    os.replace is an atomic rename on the same filesystem. On failure the temp
    file is removed and any existing target is left untouched.
    """
    fd, tmp = tempfile.mkstemp(dir=target.parent, prefix=f".{target.name}.", suffix=".tmp")
    os.close(fd)
    try:
        write(Path(tmp))
        # mkstemp creates 0600; use normal umask-based permissions instead.
        umask = os.umask(0)
        os.umask(umask)
        os.chmod(tmp, 0o666 & ~umask)
        os.replace(tmp, target)
    except BaseException:
        Path(tmp).unlink(missing_ok=True)
        raise


def stage_data(dest, source=None, verbose=False):
    files = file_manifest()
    if source is not None:
        source = Path(source)
        missing = sorted({str(source / src) for src, _ in files
                          if not (source / src).is_file()})
        if missing:
            raise FileNotFoundError("Missing test data:\n" + "\n".join(missing))

    # R1 has both SE and PE filenames; download each source only once.
    staged = {}
    for src, relative_dest in files:
        target = Path(dest) / relative_dest
        target.parent.mkdir(parents=True, exist_ok=True)
        if src in staged:
            _replace_atomically(target, lambda tmp: shutil.copyfile(staged[src], tmp))
        else:
            def write(tmp):
                if source is not None:
                    shutil.copyfile(source / src, tmp)
                else:
                    command = ["wget", "--tries=3", "--timeout=60",
                               "-nv" if verbose else "-q",
                               "-O", str(tmp), URL.format(BRANCH, src)]
                    subprocess.run(command, check=True)
            # Upstream provides plain FASTA; workflow configs expect gzip.
            if target.suffix == ".gz" and not src.endswith(".gz"):
                write = _gzip_writer(write)
            _replace_atomically(target, write)
        staged[src] = target
        if verbose:
            print(f"Saved {target}")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source", type=Path,
                    help="Local lcdb-test-data/data directory instead of GitHub")
    ap.add_argument("--dest", type=Path, default=TOPLEVEL,
                    help="Workflow deployment root (default: this script's repository)")
    ap.add_argument("-v", "--verbose", action="store_true", help="Print staged files")
    args = ap.parse_args()
    stage_data(args.dest, source=args.source, verbose=args.verbose)


if __name__ == "__main__":
    main()
