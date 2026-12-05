import contextlib
import csv
import io
import json
import os
import tempfile
import unittest
import xml.etree.ElementTree as ET

from shelflife.cli import main
from tools import gen_samples

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SAMPLES = os.path.join(ROOT, "samples")
STUDY = os.path.join(SAMPLES, "study.csv")
SPEC = os.path.join(SAMPLES, "spec.json")


def run(*argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = main(list(argv))
    return code, out.getvalue(), err.getvalue()


def results(*extra):
    code, out, _ = run("estimate", STUDY, "--spec", SPEC, "--format", "json", *extra)
    return code, {r["attribute"]: r for r in json.loads(out)["results"]}


class TestCli(unittest.TestCase):
    def test_exit_0_demo(self):
        code, out, _ = run("estimate", STUDY, "--spec", SPEC, "--max-months", "36")
        self.assertEqual(code, 0)
        self.assertIn("shelf life (shortest):", out)

    def test_exit_1_no_cap(self):
        code, out, _ = run("estimate", STUDY, "--spec", SPEC, "--attribute", "PH", "--no-cap")
        self.assertEqual(code, 1)
        self.assertIn("SLE021", out)

    def test_exit_2_input_error(self):
        code, _, err = run("estimate", os.path.join(SAMPLES, "bad.csv"), "--spec", SPEC)
        self.assertEqual(code, 2)
        self.assertIn("SLE090", err)
        self.assertEqual(run("estimate", STUDY, "--spec", SPEC, "--confidence", "0.3")[0], 2)
        self.assertEqual(run("fit", STUDY, "--attribute", "ASSAY", "--batch", "NONE")[0], 2)

    def test_json_keys_sorted(self):
        _, out, _ = run("estimate", STUDY, "--spec", SPEC, "--format", "json")

        def check(pairs):
            keys = [k for k, _ in pairs]
            self.assertEqual(keys, sorted(keys))
            return dict(pairs)

        json.loads(out, object_pairs_hook=check)

    def test_csv_header(self):
        _, out, _ = run("estimate", STUDY, "--spec", SPEC, "--format", "csv")
        rows = list(csv.reader(io.StringIO(out)))
        self.assertEqual(rows[0][:3], ["attribute", "model", "limiting_batch"])
        self.assertIn("shelf_life_months", rows[0])
        self.assertEqual(len(rows), 4)

    def test_svg_parses(self):
        with tempfile.TemporaryDirectory() as d:
            self.assertEqual(run("estimate", STUDY, "--spec", SPEC, "--svg", d)[0], 0)
            names = sorted(os.listdir(d))
            self.assertEqual(names, ["ASSAY.svg", "IMP-A.svg", "PH.svg"])
            for n in names:
                root = ET.parse(os.path.join(d, n)).getroot()
                self.assertTrue(root.tag.endswith("svg"))

    def test_generator_deterministic(self):
        with tempfile.TemporaryDirectory() as a, tempfile.TemporaryDirectory() as b:
            gen_samples.main(a)
            gen_samples.main(b)
            for n in ("study.csv", "spec.json", "study_separate.csv", "bad.csv"):
                with open(os.path.join(a, n)) as fa, open(os.path.join(b, n)) as fb, \
                        open(os.path.join(SAMPLES, n)) as fc:
                    text = fa.read()
                    self.assertEqual(text, fb.read())
                    self.assertEqual(text.replace("\r\n", "\n"), fc.read().replace("\r\n", "\n"))

    def test_demo_matches_planted_models(self):
        code, r = results("--max-months", "36")
        self.assertEqual(code, 0)
        self.assertEqual(r["ASSAY"]["model"], "pooled")
        self.assertEqual(r["IMP-A"]["model"], "common-slope")
        self.assertEqual(r["IMP-A"]["limiting_batch"], "DEMO-B3")
        self.assertTrue(r["PH"]["capped"])
        self.assertIn("SLE010", [f["code"] for f in r["PH"]["findings"]])
        _, out, _ = run("estimate", os.path.join(SAMPLES, "study_separate.csv"), "--spec", SPEC,
                        "--format", "json")
        self.assertEqual(json.loads(out)["results"][0]["model"], "separate")
        _, out, _ = run("poolability", STUDY, "--attribute", "IMP-A")
        self.assertIn("model: common-slope", out)


if __name__ == "__main__":
    unittest.main()
