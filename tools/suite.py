"""Discover tests in namespace packages without importing local caches."""
import argparse
from pathlib import Path
import unittest


def modules(scope):
    roots = {"phase2": ["phase2"], "legacy": ["streams", "tests"],
             "all": ["phase2", "streams", "tests"]}[scope]
    root = Path(__file__).resolve().parents[1]
    return [".".join(p.relative_to(root).with_suffix("").parts)
            for name in roots for p in sorted((root / name).rglob("test_*.py"))
            if "runs" not in p.relative_to(root).parts]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("scope", choices=("all", "phase2", "legacy"))
    names = modules(parser.parse_args().scope)
    if not names:
        parser.error("no test modules found")
    suite = unittest.defaultTestLoader.loadTestsFromNames(names)
    if not suite.countTestCases():
        parser.error("no tests found")
    raise SystemExit(not unittest.TextTestRunner().run(suite).wasSuccessful())
