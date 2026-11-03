"""Builds a component from a git ref or from the working tree into bench's own cache.

Building outside the component's directory keeps bench from touching
certifier/ or archive/solver-rs/ while other agents edit them, and lets a baseline
pin committed code while the working tree moves.

  ref "worktree"  the component directory as it is on disk now
  any other ref   `git archive <ref>` of the component directory

Every Rust build adds `-C force-frame-pointers=yes` so perf can attribute
time to phases from call chains. Frame pointers do not change floating-point
results.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
from pathlib import Path

from common import BOUNDS, CACHE, sh, tree_sha256

COMPONENTS = {
    "certifier": {"dir": "certifier", "bins": ["certify"], "examples": ["dense_synth"], "features": None},
    "solver-rs": {"dir": "archive/solver-rs", "bins": ["solver-solve", "solver-bench"], "features": None},
}

RUSTFLAGS = "-C force-frame-pointers=yes"


def _repo_root() -> Path:
    return Path(sh(["git", "rev-parse", "--show-toplevel"], cwd=BOUNDS))


def _prefix() -> str:
    return str(BOUNDS.relative_to(_repo_root()))


def _pod_source(component: str) -> dict | None:
    """On a pod there is no git checkout; bench/pod.sh writes the source facts."""
    f = BOUNDS / "bench-source.json"
    if (BOUNDS / ".git").exists() or not f.exists():
        return None
    return json.loads(f.read_text())[component]


def build(component: str, ref: str = "worktree") -> dict:
    """Returns {"bin": {name: path}, "source": {...}} for the built component."""
    spec = COMPONENTS[component]
    pod = _pod_source(component)
    if pod is not None:
        src = BOUNDS / spec["dir"]
        target = CACHE / "target" / f"{component}-pod"
        env = dict(os.environ, RUSTFLAGS=RUSTFLAGS, CARGO_TARGET_DIR=str(target))
        cmd = ["cargo", "build", "--release", "--quiet"] + [x for b in spec["bins"] for x in ("--bin", b)]
        subprocess.run(cmd, cwd=src, env=env, check=True)
        bins = {b: str(target / "release" / b) for b in spec["bins"]}
        for ex in spec.get("examples", []):
            if (src / "examples" / f"{ex}.rs").exists():
                subprocess.run(["cargo", "build", "--release", "--quiet", "--example", ex], cwd=src, env=env, check=True)
                bins[ex] = str(target / "release" / "examples" / ex)
        pod["tree_sha256"] = tree_sha256(src)
        pod.setdefault("build", {}).update({"profile": "release", "rustflags": RUSTFLAGS, "toolchain": sh(["rustc", "--version"])})
        return {"bin": bins, "source": pod}
    root = _repo_root()
    head = sh(["git", "rev-parse", "HEAD"], cwd=BOUNDS)
    if ref == "worktree":
        src = BOUNDS / spec["dir"]
        dirty = bool(sh(["git", "status", "--porcelain", "--", spec["dir"]], cwd=BOUNDS))
        sha = head
        key = "worktree"
    else:
        sha = sh(["git", "rev-parse", ref], cwd=BOUNDS)
        # Key the cache by the component's tree, so commits elsewhere reuse the build.
        tree = sh(["git", "-C", str(root), "rev-parse", f"{sha}:{_prefix()}/{spec['dir']}"])
        src = CACHE / "src" / f"{component}-{tree[:12]}"
        if not (src / "Cargo.toml").exists():
            if src.exists():
                shutil.rmtree(src)
            src.mkdir(parents=True)
            tar = subprocess.run(["git", "-C", str(root), "archive", tree],
                                 check=True, capture_output=True).stdout
            subprocess.run(["tar", "-x", "-C", str(src)], input=tar, check=True)
        dirty = False
        key = tree[:12]
    target = CACHE / "target" / f"{component}-{key}"
    env = dict(os.environ, RUSTFLAGS=RUSTFLAGS, CARGO_TARGET_DIR=str(target))
    cmd = ["cargo", "build", "--release", "--quiet"]
    if (src / "Cargo.lock").exists() and ref != "worktree":
        cmd.append("--locked")
    for b in spec["bins"]:
        cmd += ["--bin", b]
    subprocess.run(cmd, cwd=src, env=env, check=True)
    bins = {b: str(target / "release" / b) for b in spec["bins"]}
    for ex in spec.get("examples", []):
        if (src / "examples" / f"{ex}.rs").exists():
            subprocess.run(["cargo", "build", "--release", "--quiet", "--example", ex], cwd=src, env=env, check=True)
            bins[ex] = str(target / "release" / "examples" / ex)
    rustc = sh(["rustc", "--version"])
    return {
        "bin": bins,
        "source": {
            "git_sha": sha,
            "ref": ref,
            "dirty": dirty,
            "tree_sha256": tree_sha256(src),
            "build": {"profile": "release", "rustflags": RUSTFLAGS, "toolchain": rustc},
        },
    }
