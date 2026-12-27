"""Tests for Build 6: the API (programmatic and HTTP).

Run from the protein-builds folder with either:
    python3 -m unittest discover -s tests -v
    pytest

The API results are checked two ways: against direct calls to the
library functions they wrap, and against one value worked out by
hand - the molecular weight of a single alanine, "A":

    residue mass of A = 71.0788, plus one water = 18.01528
    71.0788 + 18.01528 = 89.09408 Da

The HTTP tests start the real server on a free localhost port,
make real requests to it, and shut it down again.
"""

import json
import threading
import unittest
import urllib.error
import urllib.request

from protein_research import api
from protein_research.composition import composition_percentages, molecular_weight
from protein_research.server import make_server
from protein_research.translate import translate

WEIGHT_OF_A = 89.09408  # by hand, see the docstring above


class TestApiFunctions(unittest.TestCase):
    def test_report_shape_and_hand_value(self):
        result = api.report("A")
        self.assertEqual(result["length"], 1)
        self.assertAlmostEqual(result["molecular_weight"], WEIGHT_OF_A, places=4)
        self.assertEqual(result["composition_percentages"]["A"], 100.0)

    def test_report_matches_direct_library_calls(self):
        result = api.report("ACDE")
        self.assertEqual(result["length"], 4)
        self.assertEqual(result["molecular_weight"], molecular_weight("ACDE"))
        self.assertEqual(
            result["composition_percentages"], composition_percentages("ACDE")
        )

    def test_translate_dna(self):
        # ATG TTT GCT TGG TAA = M F A W stop (built by hand, as in
        # test_translate.py).
        self.assertEqual(
            api.translate_dna("ATGTTTGCTTGGTAA"), {"protein": "MFAW*"}
        )
        self.assertEqual(
            api.translate_dna("ATGTTTGCTTGGTAA")["protein"],
            translate("ATGTTTGCTTGGTAA"),
        )

    def test_translate_dna_to_stop(self):
        dna = "ATGGAATAATTT"  # M E stop F
        self.assertEqual(api.translate_dna(dna)["protein"], "ME*F")
        self.assertEqual(api.translate_dna(dna, to_stop=True)["protein"], "ME")

    def test_composition_of(self):
        result = api.composition_of("AAG")
        self.assertEqual(result["composition_counts"]["A"], 2)
        self.assertEqual(result["composition_counts"]["G"], 1)
        self.assertAlmostEqual(
            result["composition_percentages"]["A"], 200.0 / 3.0, places=9
        )

    def test_invalid_input_raises_value_error(self):
        with self.assertRaises(ValueError):
            api.report("AX")  # X is not an amino-acid letter
        with self.assertRaises(ValueError):
            api.translate_dna("ATGXTG")  # X is not a DNA base
        with self.assertRaises(ValueError):
            api.composition_of("")  # empty sequence


class TestHttpApi(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # Port 0 means: the operating system picks a free port.
        cls.server = make_server(port=0)
        cls.port = cls.server.server_address[1]
        cls.thread = threading.Thread(target=cls.server.serve_forever, daemon=True)
        cls.thread.start()
        cls.base = "http://127.0.0.1:%d" % cls.port

    @classmethod
    def tearDownClass(cls):
        cls.server.shutdown()
        cls.server.server_close()
        cls.thread.join(timeout=5)

    def _get(self, path):
        with urllib.request.urlopen(self.base + path, timeout=10) as response:
            return response.status, json.loads(response.read().decode("utf-8"))

    def _post(self, path, payload):
        request = urllib.request.Request(
            self.base + path,
            data=json.dumps(payload).encode("utf-8"),
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        try:
            with urllib.request.urlopen(request, timeout=10) as response:
                return response.status, json.loads(response.read().decode("utf-8"))
        except urllib.error.HTTPError as error:
            return error.code, json.loads(error.read().decode("utf-8"))

    def test_health(self):
        status, body = self._get("/health")
        self.assertEqual(status, 200)
        self.assertEqual(body, {"status": "ok"})

    def test_post_translate(self):
        status, body = self._post("/translate", {"dna": "ATGTTT"})
        self.assertEqual(status, 200)
        self.assertEqual(body, {"protein": "MF"})

    def test_post_weight(self):
        status, body = self._post("/weight", {"sequence": "A"})
        self.assertEqual(status, 200)
        self.assertAlmostEqual(body["molecular_weight"], WEIGHT_OF_A, places=4)

    def test_post_report(self):
        status, body = self._post("/report", {"sequence": "AG"})
        self.assertEqual(status, 200)
        self.assertEqual(body["length"], 2)
        self.assertAlmostEqual(
            body["molecular_weight"], molecular_weight("AG"), places=9
        )

    def test_invalid_sequence_gets_400(self):
        status, body = self._post("/translate", {"dna": "ATGXTG"})
        self.assertEqual(status, 400)
        self.assertIn("error", body)

    def test_missing_field_gets_400(self):
        status, body = self._post("/weight", {"wrong": "A"})
        self.assertEqual(status, 400)
        self.assertIn("error", body)


if __name__ == "__main__":
    unittest.main()
