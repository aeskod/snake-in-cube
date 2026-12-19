"""Small checks independent of the exhaustive run. Use python -B -m unittest."""
import json
import unittest
from pathlib import Path

from verify import verify

ROOT = Path(__file__).resolve().parent
PATH = json.loads((ROOT / "path.json").read_text(encoding="utf-8"))


class WitnessTests(unittest.TestCase):
    def test_ordered_witness(self):
        verify(PATH)
        verify(PATH[::-1])

    def test_bad_input(self):
        for bad in (None, PATH[:-1], [PATH[0]] * 114,
                    [[0, 0, 6]], [[0, 0, -1]], [[0, 0, False]], [[0, 0, 1.0]], [[1, 2]]):
            with self.subTest(value=str(bad)[:30]), self.assertRaises(ValueError):
                verify(bad + PATH[1:] if isinstance(bad, list) and len(bad) == 1 else bad)

    def test_gap(self):
        with self.assertRaisesRegex(ValueError, "adjacency at indices 0, 1"):
            verify([PATH[3]] + PATH[1:])

    def test_chord(self):
        square = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]]
        with self.assertRaisesRegex(ValueError, "adjacency at indices 0, 3"):
            verify(square + PATH[4:])

    def test_viewer_matches_path(self):
        html = (ROOT / "viewer.html").read_text(encoding="utf-8")
        tag = '<script id="path" type="application/json">'
        self.assertEqual(html.count(tag), 1)
        data = json.loads(html.split(tag)[1].split("</script>")[0])
        verify(data)
        self.assertEqual(data, PATH)

