# Copyright (C) 2026 M. Nečada
#
# MkDocs hook: collect git information about the source tree being
# documented and expose it to the theme as config.extra.scuff_git, for
# the header badge rendered by theme_overrides/partials/header.html.
#
# Registered in mkdocs.yml via "hooks: [docs_hooks.py]"; runs on every
# build, including live `mkdocs serve` reloads.  If git is unavailable
# or the docs are built outside a repository (e.g. from a tarball), the
# extra is set to None and the badge simply does not render.

import os
import subprocess


def _git(*args):
    result = subprocess.run(
        ("git",) + args,
        cwd=os.path.dirname(os.path.abspath(__file__)),
        capture_output=True,
        text=True,
        timeout=10,
    )
    if result.returncode != 0:
        raise RuntimeError(result.stderr.strip())
    return result.stdout.strip()


def on_config(config, **kwargs):
    scuff_git = None
    try:
        full = _git("rev-parse", "HEAD")
        branch = _git("rev-parse", "--abbrev-ref", "HEAD")
        commit = full[:7]
        date = _git("show", "-s", "--format=%cI", "HEAD")
        # Untracked files (session state, build leftovers) must not mark
        # the documentation dirty; only modifications to tracked sources do.
        dirty = bool(_git("status", "--porcelain", "--untracked-files=no"))
        commit_url = None
        if config.repo_url:
            commit_url = config.repo_url.rstrip("/") + "/commit/" + full
        scuff_git = {
            "branch": branch,
            "commit": commit,
            "full": full,
            "date": date,
            "dirty": dirty,
            "commit_url": commit_url,
        }
    except Exception:
        scuff_git = None
    config.extra["scuff_git"] = scuff_git
    return config
