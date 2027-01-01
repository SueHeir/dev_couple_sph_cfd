#!/usr/bin/env python3
"""Every Rust unit test must belong to a target that `cargo test` runs.

    python3 examples/test_rust_tests_run.py

Cargo builds an example but does not run its tests unless `Cargo.toml` says `test = true`.
"""

import re
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TEST = re.compile(r"^[ \t]*#\[(?:test\]|cfg\((?:all\()?test\b)", re.M)
MODULE = re.compile(r"((?:#\[[^\n]*\]\s*)*)(?:pub(?:\([^)]*\))?\s+)?\bmod\s+(\w+)\s*;")
PATH = re.compile(r'#\[path\s*=\s*"([^"]+)"\]')


def code(path):
    return re.sub(r"//[^\n]*", "", path.read_text(encoding="utf-8"))


def files_of(source, folder, found):
    """Add `source` and the files of its modules to `found`. `folder` is where its modules are."""
    source = source.resolve()
    if source in found or not source.exists():
        return
    found.add(source)
    for attributes, name in MODULE.findall(code(source)):
        path = PATH.search(attributes)
        if path:
            files_of(source.parent / path[1], (source.parent / path[1]).parent, found)
        else:
            files_of(folder / f"{name}.rs", folder / name, found)
            files_of(folder / name / "mod.rs", folder / name, found)


def targets(manifest):
    """`(source, whether cargo test runs its tests)` of every target of a package."""
    folder, text = manifest.parent, re.sub(r"^\s*#.*$", "", manifest.read_text(encoding="utf-8"), flags=re.M)
    listed = {}
    for kind, body in re.findall(r"^\[\[?(lib|example|test|bench|bin)\]?\]\n(.*?)(?=^\[|\Z)", text, re.M | re.S):
        values = dict(re.findall(r'^(\w+)\s*=\s*"?([^"\n]*?)"?\s*$', body, re.M))
        default = {"lib": "src/lib.rs", "bin": f"src/bin/{values.get('name')}.rs"}.get(kind, f"{kind}s/{values.get('name')}.rs")
        runs = values.get("test", "false" if kind in ("example", "bench") else "true") == "true"
        listed[(folder / values.get("path", default)).resolve()] = runs and values.get("harness") != "false"
    for source in [folder / "src" / "lib.rs", folder / "src" / "main.rs", *folder.glob("src/bin/*.rs"),
                   *folder.glob("tests/*.rs"), *folder.glob("tests/*/main.rs")]:
        if source.exists():
            listed.setdefault(source.resolve(), True)
    return list(listed.items())


def tests_that_never_run(root):
    """Files with tests that no target runs."""
    run = set()
    folders = [root, *sorted(root.glob("crates/*"))]
    for folder in folders:
        if (folder / "Cargo.toml").exists():
            for source, runs in targets(folder / "Cargo.toml"):
                if runs:
                    files_of(source, source.parent, run)
    sources = [p for name in ("src", "examples", "tests", "benches", "crates") for p in sorted((root / name).rglob("*.rs"))]
    return [str(p.relative_to(root)) for p in sources if p.resolve() not in run and TEST.search(code(p))]


class RustTestsRun(unittest.TestCase):
    def test_this_repository(self):
        self.assertEqual(tests_that_never_run(ROOT), [], "add 'test = true' to the [[example]] in Cargo.toml")

    def test_what_is_found(self):
        unit = "#[cfg(test)]\nmod tests {\n    #[test]\n    fn t() {}\n}\n"
        example = '[[example]]\nname = "b"\npath = "examples/b/main.rs"\n'
        none, main, part = [], ["examples/b/main.rs"], ["examples/b/part.rs"]
        cases = (
            (example, {"main.rs": unit}, main),
            (example + "test = false\n", {"main.rs": unit}, main),
            (example + "# test = true\n", {"main.rs": unit}, main),
            (example + "test = true\n", {"main.rs": unit}, none),
            (example + "test = true\nharness = false\n", {"main.rs": unit}, main),
            (example, {"main.rs": "fn main() {}\n"}, none),
            (example, {"main.rs": "// #[test]\nfn main() {}\n"}, none),
            (example, {"main.rs": "mod part;\n", "part.rs": unit}, part),
            (example + "test = true\n", {"main.rs": "mod part;\n", "part.rs": unit}, none),
            (example + "test = true\n", {"main.rs": "fn main() {}\n", "part.rs": unit}, part),
            (example + "test = true\n", {"main.rs": '#[path = "part.rs"]\nmod other;\n', "part.rs": unit}, none),
            (example + "test = true\n", {"main.rs": '#[allow(dead_code)]\n#[path = "part.rs"]\npub mod other;\n', "part.rs": unit}, none),
            (example + '[[test]]\nname = "part"\npath = "examples/b/part.rs"\n', {"main.rs": "", "part.rs": unit}, none),
        )
        for manifest, files, expected in cases:
            with self.subTest(manifest=manifest, files=sorted(files)), tempfile.TemporaryDirectory() as tmp:
                bench = Path(tmp).resolve() / "examples" / "b"
                bench.mkdir(parents=True)
                (bench.parents[1] / "Cargo.toml").write_text('[package]\nname = "p"\n\n' + manifest)
                for name, text in files.items():
                    (bench / name).write_text(text)
                self.assertEqual(tests_that_never_run(bench.parents[1]), expected)


if __name__ == "__main__":
    unittest.main()
