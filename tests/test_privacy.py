import hashlib
import json
from pathlib import Path
import tempfile
import unittest
import zipfile

from polypangf.core import InputError
from polypangf.outputs import export_result, verify_export
from polypangf.privacy import PortableText


class PrivacyTests(unittest.TestCase):
    def test_portable_export_and_checksums(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary) / "results"
            stage = root / "report"
            stage.mkdir(parents=True)
            original = json.dumps({"fingerprint": {"parameters": {"_base": temporary}, "inputs": {}}, "hostname": "private-host", "path": str(stage)})
            (stage / "state.json").write_text(original)
            (stage / "report.html").write_text('<h1>Report</h1><img src="../plot/a.png"> https://example.org/docs')
            (stage / "genes.tsv").write_text("gene\n/gene/one\n")
            archive = Path(temporary) / "export.zip"
            export_result(root, archive)
            self.assertEqual((stage / "state.json").read_text(), original)
            self.assertEqual(verify_export(archive)["status"], "verified")
            with zipfile.ZipFile(archive) as output:
                state = output.read("report/state.json").decode()
                self.assertNotIn(temporary, state)
                self.assertNotIn("private-host", state)
                html = output.read("report/report.html").decode()
                self.assertIn("</h1>", html)
                self.assertIn("../plot/a.png", html)
                self.assertIn("https://example.org/docs", html)
                self.assertEqual(output.read("report/genes.tsv").decode().splitlines(), ["gene", "/gene/one"])
                for line in output.read("EXPORT_SHA256SUMS.txt").decode().splitlines():
                    expected, name = line.split("  ", 1)
                    self.assertEqual(hashlib.sha256(output.read(name)).hexdigest(), expected)

    def test_verify_export_rejects_modified_and_unlisted_members(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            expected = hashlib.sha256(b"original").hexdigest()
            for name, data in (("modified", b"changed"), ("extra", b"original")):
                archive = root / f"{name}.zip"
                with zipfile.ZipFile(archive, "w") as output:
                    output.writestr("report.tsv", data)
                    output.writestr("PORTABLE_EXPORT.json", "{}")
                    metadata = hashlib.sha256(b"{}").hexdigest()
                    output.writestr("EXPORT_SHA256SUMS.txt",
                                    f"{expected}  report.tsv\n{metadata}  PORTABLE_EXPORT.json\n")
                    if name == "extra":
                        output.writestr("unlisted.tsv", "")
                with self.assertRaises(InputError):
                    verify_export(archive)

    def test_virtual_examples_and_metadata(self):
        with tempfile.TemporaryDirectory() as temporary:
            portable = PortableText(temporary)
            data = portable.bytes(b'{"username":"private-user","input":"/fictional/private/data.fa","example":"/path/to/data.fa"}')
            self.assertNotIn(b"private", data)
            self.assertIn(b"/path/to/data.fa", data)


if __name__ == "__main__":
    unittest.main()

