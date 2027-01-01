#!/usr/bin/env python
"""
Deploy lcdb-wf into a new project directory.

The project contains files from a single Git commit, without the repository's
history or any uncommitted edits. To compare the project with its original
version later, use the repository and commit recorded in .lcdb-wf-deployment.json.
"""

import argparse
import datetime
import json
import logging
import os
import re
import shlex
import subprocess as sp
import sys
import tarfile
import tempfile
from pathlib import Path

DEFAULT_REPO = "https://github.com/lcdb/lcdb-wf.git"

usage = f"""
This script deploys lcdb-wf into a new directory for running an analysis. It
can be downloaded and run on its own.

For example, this exports the RNA-seq files from the v9.999 branch of
{DEFAULT_REPO} into "my_analysis_dir", records the commit in
.lcdb-wf-deployment.json and builds the conda environments:

    python deploy.py \\
        --dest my_analysis_dir \\
        --flavor rnaseq \\
        --branch v9.999 \\
        --build-envs

If this script is run from within a clone of lcdb-wf (as opposed to being
downloaded individually), that clone is used as the source (deploying its
committed HEAD) unless --repo is given.
"""

# Each entry is a Git pathspec relative to the repository root. A directory
# includes all its tracked files, including those in subdirectories. With
# :(glob), * stops at a slash, so :(glob)downstream/*.Rmd skips nested reports.
# Every pathspec must match at least one file, otherwise git-archive will
# complain.
PATHS = {
    "common": [
        "env.yml",
        "env-r.yml",
        ".gitignore",
        "include/",
        "lib/",
    ],
    "rnaseq": [
        "scripts/rnaseq/",
        "workflows/rnaseq/Snakefile",
        "workflows/rnaseq/config/",
        "workflows/rnaseq/rnaseq_trackhub.py",
        ":(glob)workflows/rnaseq/downstream/*.Rmd",
        ":(glob)workflows/rnaseq/downstream/*.yaml",
    ],
    "chipseq": [
        "scripts/chipseq/",
        "workflows/chipseq/Snakefile",
        "workflows/chipseq/config/",
        "workflows/chipseq/chipseq_trackhub.py",
    ],
    "full": [
        "workflows/figures/",
    ],
}
PATHS["full"] = PATHS["rnaseq"] + PATHS["chipseq"] + PATHS["full"]
FLAVORS = ["full", "rnaseq", "chipseq"]

# Contains one directory per organism, like Homo_sapiens/GENCODE.yaml
TEMPLATES = "include/reference_config_templates"

# ANSI color escape codes
RED = "\x1b[31m"
GREEN = "\x1b[32m"
YELLOW = "\x1b[33m"
GRAY = "\x1b[37m"
RESET = "\x1b[0m"
if not sys.stderr.isatty():
    RED = GREEN = YELLOW = GRAY = RESET = ""


def debug(s):
    logging.debug(GRAY + s + RESET)


def info(s):
    logging.info(GREEN + s + RESET)


def warning(s):
    logging.warning(YELLOW + s + RESET)


def error(s):
    logging.error(RED + s + RESET)


def git(*args, cwd=None, capture=False, check=True):
    """Return Git's exit code, or stdout without surrounding whitespace if capture=True.

    By default, a nonzero exit code raises CalledProcessError. Use check=False
    when the exit code itself answers a question, like `git diff --quiet`.
    """
    cmds = ["git", *args]
    debug(" ".join(cmds))
    p = sp.run(
        cmds,
        cwd=cwd,
        text=True,
        stdout=sp.PIPE if capture else None,
        check=check,
    )
    if capture:
        return p.stdout.strip()
    return p.returncode


def parent_repo():
    """Return the root of the lcdb-wf clone containing deploy.py, if any.

    Use the script's location so running it from another directory doesn't
    change which repository we deploy from.
    """
    here = Path(__file__).resolve().parent
    if (here / ".git").exists() and (here / "workflows").is_dir():
        return here
    return None


def resolve_commit(source, ref):
    """Return the full commit SHA for a branch, tag, or commit ID, defaulting to HEAD."""
    # Like git clone --branch, prefer a branch over a same-named tag.
    # Unqualified rev-parse would choose the tag instead.
    if ref:
        branch = f"refs/heads/{ref}"
        if git("show-ref", "--verify", "--quiet", branch, cwd=source, check=False) == 0:
            ref = branch
    # ^{commit} follows annotated tags and rejects objects that aren't commits.
    return git(
        "rev-parse",
        "--verify",
        "--end-of-options",
        (ref or "HEAD") + "^{commit}",
        cwd=source,
        capture=True,
    )


def check_deploy_script(source, sha, mismatch_ok=False):
    """Compare this script with deploy.py in the selected commit.

    The file layout for a workflow can change between versions. If the scripts
    differ, stop rather possibly export the wrong files. With mismatch_ok,
    warn and continue using this script's file list.
    """
    # Git's SHA:path syntax reads the file directly without needing to check
    # out that commit.
    that = git("show", f"{sha}:deploy.py", cwd=source, capture=True)
    this = Path(__file__).read_text().strip()
    if this == that:
        return
    msg = (
        f"{Path(__file__).resolve()} does not match deploy.py at commit {sha[:8]}. "
        "The deploy script you are running appears to be out of date (or has "
        "uncommitted changes)."
    )
    if mismatch_ok:
        warning(msg + " Continuing because of --mismatch-ok.")
        return
    raise ValueError(
        msg + " Please get an updated copy, e.g. with "
        "'wget https://raw.githubusercontent.com/lcdb/lcdb-wf/master/deploy.py', "
        "or use --mismatch-ok."
    )


def find_template(source, sha, organism, reference=None):
    """Return (organism, path) for a reference config template in a commit.

    - The path is relative to the repository root.
    - Matching ignores case
    - Spaces and underscores in the organism are equivalent.
    - If an organism has multiple templates, reference is required to choose
      between them.
    """
    listing = git(
        "ls-tree",
        "-r",
        "--full-tree",
        sha,
        "--",
        TEMPLATES + "/",
        cwd=source,
        capture=True,
    )
    # {organism: {reference: is_alias}}
    templates = {}
    for line in listing.splitlines():
        entry, path = line.split("\t", 1)
        parts = Path(path).relative_to(TEMPLATES).parts
        # Skip files that aren't in an organism directory, like test.yaml
        if len(parts) == 2 and parts[1].endswith(".yaml"):
            name = Path(parts[1]).stem
            # Git stores symlinks with mode 120000
            is_alias = entry.startswith("120000")
            templates.setdefault(parts[0], {})[name] = is_alias

    wanted = "_".join(organism.replace("_", " ").split()).lower()
    matches = [i for i in templates if i.lower() == wanted]
    if not matches:
        available = ", ".join(i.replace("_", " ") for i in sorted(templates))
        raise ValueError(
            f"No reference config template for organism '{organism}'. "
            f"Available: {available}. For other organisms, deploy without "
            "--organism and edit the config files."
        )
    directory = matches[0]
    name = directory.replace("_", " ")
    references = templates[directory]

    if reference is None:
        # An alias points to another template so it's not a distinct choice
        found = [i for i, is_alias in references.items() if not is_alias]
        problem = f"{name} has multiple references; choose one with --reference."
    else:
        found = [i for i in references if i.lower() == reference.lower()]
        problem = f"No reference '{reference}' for {name}."
    if len(found) != 1:
        raise ValueError(f"{problem} Available: {', '.join(sorted(references))}")
    return name, f"{TEMPLATES}/{directory}/{found[0]}.yaml"


def configure_organism(dest, flavor, organism, template):
    """Add a reference config template and organism to the deployed configs.
    """
    # Edit as text to retain comments which would otherwise be lost by parsing
    # yaml and then writing out. ruamel.yaml could do this but we want to stick
    # with standard library for this script.
    reference_config = (dest / template).read_text().strip()
    for workflow in ("rnaseq", "chipseq"):
        if flavor not in (workflow, "full"):
            continue
        config = dest / "workflows" / workflow / "config/config.yaml"
        config.write_text(
            f"{config.read_text().rstrip()}\n\n"
            f"# References, added by deploy.py from {template}\n"
            f"{reference_config}\n"
        )
        info(f"Added {template} to {config}")

    if flavor in ("rnaseq", "full"):
        config = dest / "workflows/rnaseq/downstream/config.yaml"
        text, n = re.subn(
            r"^genus_species:.*$",
            f'genus_species: "{organism}"',
            config.read_text(),
            flags=re.MULTILINE,
        )
        if n != 1:
            raise ValueError(f"Expected one genus_species line in {config}, found {n}")
        config.write_text(text)
        info(f"Set genus_species to {organism} in {config}")


def deployment_json(
    dest, repo, ref, sha, message, flavor, organism=None, template=None
):
    """Record which repository, commit, and workflow flavor produced this project.

    For a remote deployment, repo is the original URL. Keep both the requested
    ref and the exact SHA since a branch can change.
    """
    d = {
        "git": {
            "commit": sha,
            "message": message,
            "repo": str(repo),
            "ref": ref or "HEAD",
        },
        "flavor": flavor,
        "organism": organism,
        "reference": template,
        "timestamp": datetime.datetime.now().strftime("%Y%m%d%H%M"),
    }
    log = dest / ".lcdb-wf-deployment.json"
    log.write_text(json.dumps(d, indent=2) + "\n")
    log.chmod(0o440)
    info(f"Wrote details of deployment to {log}")


def export(repo, ref, flavor, dest, mismatch_ok, organism=None, reference=None):
    """Copy the selected workflow files from a Git commit into dest.

    Read from a local repository without switching branches, or make a temporary
    clone for a remote URL. Only committed files are included. After extraction,
    fill in the configs if an organism was given, and record the commit SHA in
    .lcdb-wf-deployment.json.
    """
    # Some HPC clusters backport extraction filters to older Python versions,
    # but error if not
    if not hasattr(tarfile, "data_filter"):
        raise ValueError(
            "Use Python 3.6+ with tarfile extraction filters (built in since 3.12)."
        )

    with tempfile.TemporaryDirectory() as tmp:
        if Path(repo).exists():
            source = Path(repo).resolve()
            repo = str(source)
            if ref is None and (source / ".git").exists():
                if git("diff", "--quiet", "HEAD", "--", cwd=source, check=False):
                    warning(
                        f"{repo} has uncommitted changes; only committed files are deployed."
                    )
        else:
            # GitHub doesn't support git archive --remote directly. So we use
            # a lightweight bare clone which lets us run git archive locally
            # without checking out the entire project.
            source = Path(tmp) / "repo.git"
            git("clone", "--bare", "--", repo, str(source))

        sha = resolve_commit(source, ref)
        check_deploy_script(source, sha, mismatch_ok)
        template = None
        if organism is not None:
            organism, template = find_template(source, sha, organism, reference)
        message = git("log", "-1", "--format=%s", sha, cwd=source, capture=True)

        # Build the archive in a temporary directory so that if a pathspec
        # matches no files, Git fails before we write anything to dest.
        archive = Path(tmp) / "project.tar"

        paths = PATHS["common"] + PATHS[flavor]

        git(
            "archive",
            "--format=tar",
            f"--output={archive}",
            sha,
            "--",
            *paths,
            ":(exclude,glob)**/__pycache__/**",
            cwd=source,
        )
        with tarfile.open(archive) as files:
            # The data filter is for security: it keeps scripts executable and
            # allows relative links like hg19.yaml -> GENCODE_v19.yaml, but
            # rejects paths and links that would escape the project directory.
            files.extractall(dest, filter="data")
        if template:
            configure_organism(dest, flavor, organism, template)
        deployment_json(dest, repo, ref, sha, message, flavor, organism, template)


def build_envs(dest, additional_main=None, additional_r=None):
    """Create the main and R environments under dest from the deployed YAML files.

    Install additional_main and additional_r only in their respective environments.
    """
    for env, yml, extras in (
        ("./env", "env.yml", additional_main),
        ("./env-r", "env-r.yml", additional_r),
    ):
        info(f"Building environment {dest / env}")
        sp.run(
            ["conda", "env", "create", "-p", env, "--file", yml],
            cwd=dest,
            check=True,
        )
        if extras:
            info(f"Adding {extras} to environment")
            sp.run(
                ["conda", "install", "-y", "-p", env, *extras],
                cwd=dest,
                check=True,
            )


def parse_args():
    ap = argparse.ArgumentParser(usage=usage)
    ap.add_argument(
        "--flavor",
        choices=FLAVORS,
        default="full",
        help="Which workflows to deploy. Default is full.",
    )
    ap.add_argument(
        "--dest",
        type=Path,
        required=True,
        help="New or empty deployment directory.",
    )
    ap.add_argument(
        "--repo",
        help=f"""Git repository (URL or local path) to deploy from. Default is
        the lcdb-wf clone this script is in, if any, otherwise {DEFAULT_REPO}.""",
    )
    ap.add_argument(
        "--branch",
        help="""Branch, tag, or commit to deploy. Default is the repository's
        default branch, or the current HEAD if deploying from a local clone.""",
    )
    ap.add_argument(
        "--organism",
        help=f"""Genus and species, for example "Homo sapiens". Adds the
        matching reference config from {TEMPLATES} to each deployed workflow's
        config/config.yaml, and sets genus_species in the RNA-seq
        downstream/config.yaml.""",
    )
    ap.add_argument(
        "--reference",
        help="""Which reference config to use for --organism, for example
        GENCODE_M38. Only needed if the organism has more than one.""",
    )
    ap.add_argument(
        "--build-envs",
        action="store_true",
        help="""If specified, conda environments with all dependencies will be
        installed into directories called "env" and "env-r" within the directory
        provided for --dest.""",
    )
    ap.add_argument(
        "--additional-main",
        help="""Additional packages to install in main environment (only
        relevant with --build-envs). For example,
        'snakemake-executor-plugin-cluster-generic' to support a cluster
        profile. You can use the env var LCDBWF_ADDITIONAL_MAIN to supply this
        argument automatically instead (space-separated; quote specs containing
        spaces).""",
        nargs="+",
    )
    ap.add_argument(
        "--additional-r",
        help="Additional packages to install in R environment (only relevant with --build-envs)",
        nargs="+",
    )
    ap.add_argument(
        "--mismatch-ok",
        action="store_true",
        help="""Continue even if this script differs from deploy.py in the
        commit being deployed. For testing.""",
    )
    ap.add_argument("--verbose", action="store_true", help="Show Git commands.")
    return ap.parse_args()


def main():
    args = parse_args()
    logging.basicConfig(
        format="%(asctime)s [%(module)s] %(message)s",
        level=logging.DEBUG if args.verbose else logging.INFO,
        datefmt="%Y-%m-%dT%H:%M:%S",
    )
    dest = args.dest

    if args.reference is not None and args.organism is None:
        raise ValueError("--reference requires --organism.")

    extra = shlex.split(os.getenv("LCDBWF_ADDITIONAL_MAIN", ""))
    if extra and args.additional_main:
        raise ValueError("Unset LCDBWF_ADDITIONAL_MAIN before using --additional-main.")
    if dest.exists() and (not dest.is_dir() or any(dest.iterdir())):
        raise ValueError(
            f"{dest} already exists and is not an empty directory, aborting!"
        )

    repo = args.repo or parent_repo() or DEFAULT_REPO
    export(
        repo,
        args.branch,
        args.flavor,
        dest,
        args.mismatch_ok,
        organism=args.organism,
        reference=args.reference,
    )

    if args.build_envs:
        build_envs(
            dest,
            additional_main=extra or args.additional_main,
            additional_r=args.additional_r,
        )

    warning(f"Deployment complete in {dest}")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, sp.CalledProcessError, tarfile.TarError) as exc:
        error(str(exc))
        sys.exit(1)
    except KeyboardInterrupt:
        error("Interrupted.")
        sys.exit(1)
