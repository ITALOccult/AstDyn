#!/usr/bin/env python3
"""Generates the branch 'clean' (the public distribution) from a commit of the development repository.

    python3 distribution/make_clean_branch.py [--source REF] [--branch clean] [--dry-run]

The tree of the new commit contains exactly the files of distribution/allowlist.txt, taken from
REF (default HEAD), with the same content and mode: nothing is copied by hand, so the same REF
always gives the same tree. The commit goes on top of the current tip of the branch, which keeps
a linear history of the distribution; when the tree is unchanged no commit is made.

Checks that stop the generation:
  - a file named in the allowlist does not exist in REF;
  - a text file of the distribution contains a personal path (/Users/<name>, /home/<name>).
"""
import argparse
import fnmatch
import os
import pathlib
import re
import subprocess
import sys
import tempfile

HERE = pathlib.Path(__file__).resolve().parent
PERSONAL_PATH = re.compile(rb"/(Users|home)/(?!runner\b|user\b|<)[A-Za-z][\w.-]+/")


def git(*arguments, environment=None, text_input=None):
    result = subprocess.run(["git", *arguments], capture_output=True, env=environment,
                            input=text_input.encode() if text_input is not None else None)
    if result.returncode != 0:
        sys.exit(f"git {' '.join(arguments)}: {result.stderr.decode().strip()}")
    return result.stdout.decode()


def read_allowlist(path):
    entries = []
    for line in path.read_text().splitlines():
        line = line.strip()
        if line and not line.startswith("#"):
            entries.append(line)
    return entries


def tree_entries(reference):
    """(mode, type, sha, path) of every file and submodule of the commit."""
    entries = []
    for line in git("ls-tree", "-r", "--full-tree", reference).splitlines():
        metadata, path = line.split("\t", 1)
        mode, kind, sha = metadata.split()
        entries.append((mode, kind, sha, path))
    return entries


def select_entries(entries, allowlist):
    by_path = {entry[3]: entry for entry in entries}
    missing = [p for p in allowlist if "*" not in p and p not in by_path]
    if missing:
        sys.exit("allowlist entries missing from the source commit:\n  " + "\n  ".join(missing))
    patterns = [p[:-3] + "/*" if p.endswith("/**") else p for p in allowlist]
    selected = [e for e in entries if any(e[3] == p or fnmatch.fnmatchcase(e[3], p) for p in patterns)]
    for pattern in (p for p in allowlist if "*" in p):
        if not any(fnmatch.fnmatchcase(e[3], pattern[:-3] + "/*") for e in selected):
            sys.exit(f"allowlist pattern matches nothing: {pattern}")
    return selected


def personal_paths(selected):
    """Text files of the distribution that contain a personal home directory."""
    findings = []
    for mode, kind, sha, path in selected:
        if kind != "blob":
            continue
        content = subprocess.run(["git", "cat-file", "blob", sha], capture_output=True).stdout
        if b"\0" not in content[:8000] and PERSONAL_PATH.search(content):
            findings.append(path)
    return findings


def write_tree(selected):
    with tempfile.TemporaryDirectory() as directory:
        environment = dict(os.environ, GIT_INDEX_FILE=os.path.join(directory, "index"))
        index_lines = "".join(f"{mode} {sha}\t{path}\n" for mode, _, sha, path in selected)
        git("update-index", "--add", "--index-info", environment=environment, text_input=index_lines)
        return git("write-tree", environment=environment).strip()


def branch_tip(branch):
    result = subprocess.run(["git", "rev-parse", "--verify", "--quiet", f"refs/heads/{branch}"],
                            capture_output=True, text=True)
    return result.stdout.strip() or None


def commit_tree(tree, parent, source_sha):
    message = (f"Public distribution generated from {source_sha}\n\n"
               f"Tree = files of distribution/allowlist.txt in {source_sha}.\n")
    arguments = ["commit-tree", tree, "-m", message]
    if parent:
        arguments[2:2] = ["-p", parent]
    return git(*arguments).strip()


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--source", default="HEAD")
    parser.add_argument("--branch", default="clean")
    parser.add_argument("--allowlist", default=str(HERE / "allowlist.txt"))
    parser.add_argument("--dry-run", action="store_true")
    options = parser.parse_args()

    source_sha = git("rev-parse", "--verify", options.source + "^{commit}").strip()
    selected = select_entries(tree_entries(source_sha), read_allowlist(pathlib.Path(options.allowlist)))
    findings = personal_paths(selected)
    if findings:
        sys.exit("personal paths in the distribution:\n  " + "\n  ".join(findings))
    tree = write_tree(selected)
    print(f"source {source_sha}: {len(selected)} entries, tree {tree}")

    parent = branch_tip(options.branch)
    if parent and git("rev-parse", parent + "^{tree}").strip() == tree:
        print(f"{options.branch} already has this tree ({parent}): nothing to commit")
        return 0
    if options.dry_run:
        return 0
    commit = commit_tree(tree, parent, source_sha)
    git("update-ref", f"refs/heads/{options.branch}", commit, *( [parent] if parent else []))
    print(f"{options.branch} -> {commit}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
