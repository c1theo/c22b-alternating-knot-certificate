#!/usr/bin/env python3
"""
Zero-tolerance AST & cleanroom hygiene audit for C_22b dual verifiers:
  - verify_c22b_v1.py (exact fractions.Fraction interval verifier)
  - verify_c22b_v2.py (pure-integer 2^64 fixed-point interval verifier, fractions BANNED)
"""

import ast
import json
import os
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
V1_PATH = os.path.join(ROOT, "verify_c22b_v1.py")
V2_PATH = os.path.join(ROOT, "verify_c22b_v2.py")
CERT_PATH = os.path.join(ROOT, "c22b_certificate.json")

ALLOWED_V1 = {"fractions", "json", "os", "sys", "time"}
ALLOWED_V2 = {"json", "os", "sys", "time"}


def audit_python_file(path, allowed_imports, ban_fractions=False):
    with open(path, "rb") as f:
        raw = f.read()
    if b"\r" in raw:
        raise ValueError(f"CRLF found in {path}")
    text = raw.decode("utf-8")
    if "\u2014" in text or "\u2013" in text:
        raise ValueError(f"Em/en dash found in {path}")
    tree = ast.parse(text, filename=path)

    defs = set()
    floats = 0
    float_calls = 0
    divs = 0
    asserts = 0
    bad_imports = []

    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            if node.name != "main":
                defs.add(node.name)

    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            floats += 1
        elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "float":
            float_calls += 1
        elif isinstance(node, ast.Div):
            divs += 1
        elif isinstance(node, ast.Assert):
            asserts += 1
        elif isinstance(node, ast.Import):
            for alias in node.names:
                top = alias.name.split(".")[0]
                if top not in allowed_imports or (ban_fractions and top == "fractions"):
                    bad_imports.append(alias.name)
        elif isinstance(node, ast.ImportFrom):
            top = (node.module or "").split(".")[0]
            if top not in allowed_imports or (ban_fractions and top == "fractions"):
                bad_imports.append(node.module)

    problems = []
    if floats:
        problems.append(f"float literals: {floats}")
    if float_calls:
        problems.append(f"float() calls: {float_calls}")
    if divs:
        problems.append(f"ast.Div (/): {divs}")
    if asserts:
        problems.append(f"ast.Assert: {asserts}")
    if bad_imports:
        problems.append(f"disallowed imports: {bad_imports}")
    if problems:
        raise ValueError(f"AST audit failed on {os.path.basename(path)}: " + "; ".join(problems))
    return defs


def check_json_no_floats(obj, path="root"):
    if isinstance(obj, float):
        raise ValueError(f"JSON float found at {path}: {obj}")
    if isinstance(obj, dict):
        for k, v in obj.items():
            check_json_no_floats(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            check_json_no_floats(v, f"{path}[{i}]")


def main():
    d1 = audit_python_file(V1_PATH, ALLOWED_V1, ban_fractions=False)
    d2 = audit_python_file(V2_PATH, ALLOWED_V2, ban_fractions=True)
    shared = sorted(d1 & d2)
    if shared:
        raise ValueError(f"Shared non-main definitions between V1 and V2: {shared}")
    with open(CERT_PATH, "rb") as f:
        raw_c = f.read()
    if b"\r" in raw_c:
        raise ValueError("CRLF found in c22b_certificate.json")
    cert = json.loads(raw_c.decode("utf-8"))
    check_json_no_floats(cert)
    print(f"AUDIT_PASS: V1_defs={len(d1)}, V2_defs={len(d2)}, shared_non_main=0, "
          f"floats=0, float_calls=0, ast_Div=0, asserts=0, fractions_in_V2=0, json_floats=0")


if __name__ == "__main__":
    main()
