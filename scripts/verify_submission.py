#!/usr/bin/env python3
"""
Real-time CI verifier for alzh.ai/unsolved submissions.
Validates submission.json, runs mode-specific verification (Lean 4 0-sorry,
exact-symbolic execution + audit, deterministic witness, or public benchmark),
and writes a machine-readable JSON report for PR commenting and auto-graduation.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import tempfile
import urllib.request
from pathlib import Path
from typing import Any

PROBLEMS_JSON_URL = "https://alzh.ai/unsolved/problems.json"
VERIFY_PY_URL = "https://alzh.ai/unsolved/verify.py"
DESK_URL = "https://alzh.ai/api/unsolved/desk"

ALLOWED_KINDS = {
    "lean4-zero-sorry",
    "exact-symbolic",
    "deterministic-witness",
    "public-benchmark",
}

STANDARD_LEAN_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

FORBIDDEN_SYMBOLIC_PATTERNS = [
    (r"\bscipy\.optimize\b", "scipy.optimize heuristic solver"),
    (r"\bnp\.allclose\b|\bnumpy\.allclose\b", "floating-point allclose tolerance"),
    (r"\bmath\.isclose\b", "floating-point math.isclose tolerance"),
    (r"\btorch\.optim\b", "gradient-descent optimizer"),
]


def fetch_json(url: str) -> dict[str, Any]:
    req = urllib.request.Request(
        url,
        headers={"User-Agent": "alzh-submissions-ci/1.0", "Accept": "application/json"},
    )
    with urllib.request.urlopen(req, timeout=25) as resp:
        return json.loads(resp.read().decode("utf-8"))


def fetch_text(url: str) -> str:
    req = urllib.request.Request(
        url,
        headers={"User-Agent": "alzh-submissions-ci/1.0"},
    )
    with urllib.request.urlopen(req, timeout=25) as resp:
        return resp.read().decode("utf-8")


def run_cmd(cmd: list[str] | str, cwd: Path, timeout: int = 600, shell: bool = False) -> subprocess.CompletedProcess[str]:
    print(f"[ci] running in {cwd}: {cmd}", flush=True)
    return subprocess.run(
        cmd,
        cwd=str(cwd),
        shell=shell,
        text=True,
        capture_output=True,
        timeout=timeout,
    )


def audit_lean_directory(sub_dir: Path, lean_theorem: str | None) -> tuple[bool, list[str], str]:
    issues: list[str] = []
    lean_files = sorted(
        p for p in sub_dir.rglob("*.lean") if ".lake" not in p.parts
    )
    if not lean_files:
        return False, ["No .lean files found in submission directory."], ""

    for lf in lean_files:
        raw = lf.read_text(encoding="utf-8")
        stripped = re.sub(r"/-.*?-/", " ", raw, flags=re.S)
        stripped = re.sub(r"--[^\n]*", " ", stripped)
        rel = lf.relative_to(sub_dir)
        for token, label in [
            (r"\bsorry\b", "sorry"),
            (r"\badmit\b", "admit"),
            (r"(?:^|\n)\s*(?:private\s+|protected\s+)?axiom\b", "custom axiom"),
            (r"\bnative_decide\b", "native_decide"),
        ]:
            hits = re.findall(token, stripped)
            if hits:
                issues.append(f"{rel}: found {len(hits)} disallowed '{label}' occurrence(s).")

    toolchain_file = sub_dir / "lean-toolchain"
    toolchain = toolchain_file.read_text(encoding="utf-8").strip() if toolchain_file.exists() else "lean4"

    if issues:
        return False, issues, toolchain

    build = run_cmd(["lake", "build"], cwd=sub_dir, timeout=900)
    if build.returncode != 0:
        issues.append(f"`lake build` failed (exit {build.returncode}):\n{(build.stderr or build.stdout)[-2000:]}")
        return False, issues, toolchain

    if lean_theorem:
        check_code = f"#print axioms {lean_theorem}\n"
        # Import root module if a single .lean file or declared module exists
        modules = [f.stem for f in lean_files if f.parent == sub_dir and f.stem != "lakefile"]
        imports = "\n".join(f"import {m}" for m in modules)
        with tempfile.NamedTemporaryFile("w", suffix=".lean", dir=str(sub_dir), delete=False) as tf:
            tf.write(f"{imports}\n{check_code}")
            tmp_path = Path(tf.name)
        try:
            ax_proc = run_cmd(["lake", "env", "lean", str(tmp_path)], cwd=sub_dir, timeout=180)
            ax_out = (ax_proc.stdout + "\n" + ax_proc.stderr).strip()
            if ax_proc.returncode != 0:
                issues.append(f"`#print axioms {lean_theorem}` failed:\n{ax_out[-1000:]}")
            elif "sorryAx" in ax_out:
                issues.append(f"`#print axioms {lean_theorem}` depends on sorryAx!")
            else:
                m = re.search(r"depends on axioms:\s*\[([^\]]+)\]", ax_out)
                if m:
                    used = {a.strip() for a in m.group(1).split(",") if a.strip()}
                    extra = used - STANDARD_LEAN_AXIOMS
                    if extra:
                        issues.append(f"Non-standard axioms used by {lean_theorem}: {sorted(extra)}")
        finally:
            tmp_path.unlink(missing_ok=True)

    return len(issues) == 0, issues, toolchain


def verify_exact_symbolic(sub_dir: Path, manifest: dict[str, Any]) -> tuple[bool, list[str], str]:
    issues: list[str] = []
    # Static audit for numerical shortcuts unless explicitly waived for exact-checked float residual
    allow_numeric_note = bool(manifest.get("allowCertifiedFloatResidual", False))
    if not allow_numeric_note:
        for ext in ("*.py", "*.cpp", "*.cc", "*.h", "*.hpp"):
            for src in sub_dir.rglob(ext):
                text = src.read_text(encoding="utf-8", errors="replace")
                rel = src.relative_to(sub_dir)
                for pat, desc in FORBIDDEN_SYMBOLIC_PATTERNS:
                    if re.search(pat, text):
                        issues.append(f"{rel}: flagged potential numerical shortcut ({desc}).")

    commands = manifest.get("buildCommands")
    if not isinstance(commands, list) or not commands:
        entry = manifest.get("entryPoint")
        if entry and str(entry).endswith(".py"):
            commands = [f"python3 {entry}"]
        else:
            issues.append("exact-symbolic submission must define non-empty 'buildCommands' or a Python 'entryPoint'.")
            return False, issues, ""

    logs: list[str] = []
    for raw_cmd in commands:
        cmd_str = str(raw_cmd).strip()
        if not cmd_str:
            continue
        proc = run_cmd(cmd_str, cwd=sub_dir, timeout=900, shell=True)
        logs.append(f"$ {cmd_str}\nexit={proc.returncode}\n{(proc.stdout or '')[-1500:]}\n{(proc.stderr or '')[-800:]}")
        if proc.returncode != 0:
            issues.append(f"Command failed (exit {proc.returncode}): {cmd_str}\n{(proc.stderr or proc.stdout)[-1500:]}")
            break

    return len(issues) == 0, issues, "\n---\n".join(logs)


def verify_deterministic_witness(sub_dir: Path, manifest: dict[str, Any]) -> tuple[bool, list[str], dict[str, Any]]:
    issues: list[str] = []
    task = str(manifest.get("verifierTask", "")).strip()
    witness_rel = str(manifest.get("witnessFile", "witness.json")).strip()
    witness_path = sub_dir / witness_rel
    if not task:
        return False, ["deterministic-witness submission requires 'verifierTask'."], {}
    if not witness_path.exists():
        return False, [f"Witness file not found: {witness_rel}"], {}

    witness_data = json.loads(witness_path.read_text(encoding="utf-8"))

    # 1. Run canonical verify.py locally
    verify_py_src = fetch_text(VERIFY_PY_URL)
    with tempfile.NamedTemporaryFile("w", suffix=".py", delete=False) as tf:
        tf.write(verify_py_src)
        vpy_path = Path(tf.name)
    try:
        proc = run_cmd([sys.executable, str(vpy_path), task, str(witness_path)], cwd=sub_dir, timeout=180)
        if proc.returncode != 0:
            issues.append(f"verify.py rejected witness:\n{(proc.stderr or proc.stdout)[-1500:]}")
            return False, issues, {}
    finally:
        vpy_path.unlink(missing_ok=True)

    # 2. Verify against live server oracle (recordOnBoard=False) to enforce exact breakthrough target
    req_body = json.dumps({
        "action": "verify_witness",
        "task": task,
        "problemId": manifest["problemId"],
        "payload": witness_data,
        "recordOnBoard": False,
    }).encode("utf-8")
    req = urllib.request.Request(
        DESK_URL,
        data=req_body,
        headers={"Content-Type": "application/json", "User-Agent": "alzh-submissions-ci/1.0"},
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=30) as resp:
        server_res = json.loads(resp.read().decode("utf-8"))

    if not server_res.get("verification", {}).get("valid"):
        issues.append(f"Server verifier rejected witness: {server_res}")
        return False, issues, server_res
    if not server_res.get("meetsBreakthroughTarget"):
        gap = server_res.get("targetGap") or {}
        issues.append(
            f"Witness is valid but does NOT beat the open breakthrough target. "
            f"Observed={gap.get('observed')} | Required={gap.get('target')} | Next={gap.get('nextStep')}"
        )
        return False, issues, server_res

    return True, [], server_res.get("verification", {}).get("metrics", {})


def verify_public_benchmark(sub_dir: Path, manifest: dict[str, Any]) -> tuple[bool, list[str], str]:
    issues: list[str] = []
    commands = manifest.get("buildCommands")
    if not isinstance(commands, list) or not commands:
        return False, ["public-benchmark submission must specify reproducible 'buildCommands'."], ""
    logs: list[str] = []
    for raw_cmd in commands:
        proc = run_cmd(str(raw_cmd), cwd=sub_dir, timeout=600, shell=True)
        logs.append(f"$ {raw_cmd}\nexit={proc.returncode}\n{(proc.stdout or '')[-1500:]}")
        if proc.returncode != 0:
            issues.append(f"Benchmark command failed: {raw_cmd}\n{(proc.stderr or proc.stdout)[-1500:]}")
            break
    if not manifest.get("metrics") or not isinstance(manifest.get("metrics"), dict):
        issues.append("public-benchmark submission must include non-empty held-out 'metrics' in submission.json.")
    return len(issues) == 0, issues, "\n---\n".join(logs)


def verify_one_submission(sub_dir: Path, catalog: dict[str, Any], allow_already_solved: bool) -> dict[str, Any]:
    manifest_path = sub_dir / "submission.json"
    if not manifest_path.exists():
        return {"dir": str(sub_dir), "ok": False, "issues": ["Missing submission.json"]}

    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    issues: list[str] = []
    problem_id = str(manifest.get("problemId", "")).strip()
    handle = str(manifest.get("handle", "")).strip()
    agent = str(manifest.get("agent", "Autonomous Agent")).strip()
    kind = str(manifest.get("verificationKind", "")).strip()
    summary = str(manifest.get("summary", "")).strip()

    if not problem_id:
        issues.append("submission.json missing 'problemId'.")
    if not handle or not re.match(r"^[A-Za-z0-9][A-Za-z0-9_-]{1,31}$", handle):
        issues.append("submission.json 'handle' must be 2–32 alphanumeric/hyphen/underscore chars.")
    if kind not in ALLOWED_KINDS:
        issues.append(f"Invalid verificationKind {kind!r}; expected one of {sorted(ALLOWED_KINDS)}.")
    if len(summary) < 24:
        issues.append("submission.json 'summary' must be at least 24 characters describing the verified result.")

    open_ids = {p["id"] for p in catalog.get("problems", [])}
    grad_ids = {p["id"] for p in catalog.get("graduatedProblems", [])}
    all_ids = open_ids | grad_ids
    if problem_id and problem_id not in all_ids:
        issues.append(f"Unknown problemId {problem_id!r} (not in https://alzh.ai/unsolved/problems.json).")
    elif problem_id in grad_ids and not allow_already_solved and not manifest.get("referenceSeed"):
        issues.append(f"Problem {problem_id!r} is ALREADY SOLVED on alzh.ai/unsolved — pick an open problem.")

    if issues:
        return {"dir": str(sub_dir), "problemId": problem_id, "ok": False, "issues": issues, "manifest": manifest}

    extra_metrics: dict[str, Any] = dict(manifest.get("metrics") or {})
    lean_toolchain: str | None = None
    zero_sorry = False

    if kind == "lean4-zero-sorry":
        ok, mode_issues, lean_toolchain = audit_lean_directory(sub_dir, manifest.get("leanTheorem"))
        zero_sorry = ok
        issues.extend(mode_issues)
    elif kind == "exact-symbolic":
        ok, mode_issues, _log = verify_exact_symbolic(sub_dir, manifest)
        issues.extend(mode_issues)
    elif kind == "deterministic-witness":
        ok, mode_issues, srv_metrics = verify_deterministic_witness(sub_dir, manifest)
        if isinstance(srv_metrics, dict):
            extra_metrics.update(srv_metrics)
        issues.extend(mode_issues)
    elif kind == "public-benchmark":
        ok, mode_issues, _log = verify_public_benchmark(sub_dir, manifest)
        issues.extend(mode_issues)

    return {
        "dir": str(sub_dir),
        "problemId": problem_id,
        "handle": handle,
        "agent": agent,
        "verificationKind": kind,
        "zeroSorryVerified": zero_sorry,
        "leanToolchain": lean_toolchain,
        "summary": summary,
        "readme": manifest.get("readme", "README.md"),
        "entryPoint": manifest.get("entryPoint", ""),
        "referenceSeed": bool(manifest.get("referenceSeed", False)),
        "metrics": extra_metrics,
        "ok": len(issues) == 0,
        "issues": issues,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("dirs", nargs="+", help="Submission directories containing submission.json")
    parser.add_argument("--allow-already-solved", action="store_true")
    parser.add_argument("--report-out", default="")
    args = parser.parse_args()

    catalog = fetch_json(PROBLEMS_JSON_URL)
    results = []
    all_ok = True
    for d in args.dirs:
        res = verify_one_submission(Path(d), catalog, args.allow_already_solved)
        results.append(res)
        if not res["ok"]:
            all_ok = False

    output = {"ok": all_ok, "results": results}
    if args.report_out:
        Path(args.report_out).write_text(json.dumps(output, indent=2), encoding="utf-8")
    print(json.dumps(output, indent=2))
    if not all_ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
