from io import StringIO
import unittest

import study


class TimingTest(unittest.TestCase):
    def test_donor_visit_and_label(self):
        fields = {"!Sample_title": ["Subject 10 WK16"], "!Sample_platform_id": ["GPL10558"],
                  "!Sample_source_name_ch1": ["Skin Tissue Biopsy"], "#VALUE": ["quantile normalized"],
                  "!Sample_series_id": ["GSE85034"],
                  "!Sample_characteristics_ch1": ["timepoint: WK 16", "treatment: ADA", "tissue: Skin Tissue"]}
        self.assertEqual(study.identity(fields), ("10", "ADA", "WK16"))
        fields["!Sample_title"] = ["Subject 10 WK 1"]
        with self.assertRaises(ValueError):
            study.identity(fields)

    def test_invalid_observations(self):
        header = "ID_REF\tVALUE\tDetect.Pval.1\n"
        first, second = study.PROBES
        for bad in [first + "\t1\t0", second + "\tnan\t0", second + "\t1\t1.5", "other\t1\t0"]:
            f = StringIO(header + first + "\t2\t.4\n" + bad + "\n!sample_table_end\n")
            with self.assertRaises(ValueError):
                study.measurements(f, True)

    def test_direction_and_planning_benchmark(self):
        probes = {p: {"mean": .1} for p in study.PROBES}
        primary = {"score": {"ci95": [.02, .18], "mean": .1}, "per_probe": probes}
        self.assertEqual(study.decision(study.PROBES, primary), ("weakened", "rose"))
        self.assertEqual(study.decision([], primary)[1], "uninterpretable")
        primary["score"] = {"ci95": [.05, .75], "mean": .4}
        self.assertEqual(study.decision(study.PROBES, primary)[0], "supported")
        probes[study.PROBES[1]]["mean"] = -.1
        self.assertEqual(study.decision(study.PROBES, primary)[0], "inconclusive")

    def test_exact_two_sided_sign_flip(self):
        self.assertEqual(study.paired([1., 2., 3.])["sign_flip_p_two_sided"], .25)
