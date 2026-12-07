"""Every module of the package parses and imports (Qt ones only when PyQt6 is there)."""

import ast
import importlib
import os
import pkgutil
import sys
import unittest

ROOT = os.path.join(os.path.dirname(__file__), "..", "src")
sys.path.insert(0, ROOT)

try:
    import PyQt6  # noqa: F401

    HAVE_QT = True
except ImportError:  # pragma: no cover
    HAVE_QT = False


class TestModules(unittest.TestCase):
    def test_all_modules_parse(self):
        for folder, _dirs, files in os.walk(os.path.join(ROOT, "pybiosaxsmat")):
            for name in files:
                if name.endswith(".py"):
                    path = os.path.join(folder, name)
                    with self.subTest(module=path), open(path, encoding="utf-8") as handle:
                        ast.parse(handle.read(), filename=path)

    @unittest.skipUnless(HAVE_QT, "PyQt6 not installed")
    def test_all_modules_import(self):
        import pybiosaxsmat

        for info in pkgutil.walk_packages(pybiosaxsmat.__path__, "pybiosaxsmat."):
            if info.name.endswith("__main__"):
                continue
            with self.subTest(module=info.name):
                importlib.import_module(info.name)

    def test_no_dependency_on_other_programs(self):
        for folder, _dirs, files in os.walk(os.path.join(ROOT, "pybiosaxsmat")):
            for name in files:
                if name.endswith(".py"):
                    with open(os.path.join(folder, name), encoding="utf-8") as handle:
                        text = handle.read()
                    for other in ("pysaxsproc", "pysaxsimageproc"):
                        self.assertNotIn(f"import {other}", text, name)
                        self.assertNotIn(f"from {other}", text, name)


if __name__ == "__main__":
    unittest.main()
