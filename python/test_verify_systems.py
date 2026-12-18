"""Exercise the shipped verifier on transcript-level solver fixtures."""
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

VERIFY = Path(__file__).with_name("verify_systems.py").resolve()


class SolverVerifierTests(unittest.TestCase):
    def test_torus_verifier_requires_exactly_one_zero_euler_row(self):
        for transcript, expected in (
            ("Euler characteristic chi : 0", 0),
            ("Euler characteristic chi : 0.5", 1),
            ("Euler characteristic chi : 2\nOther dimension : 0", 1),
            ("Euler characteristic chi : 0\nEuler characteristic chi : 2", 1),
        ):
            with self.subTest(transcript=transcript), TemporaryDirectory() as d:
                fixture = Path(d) / "bin" / "syzygy"
                fixture.parent.mkdir()
                fixture.write_text(
                    f"#!{sys.executable}\n"
                    "import sys\n"
                    "if sys.argv[1] == 'betti': print(('total: 1 3 2' if 'x,y,z,w' in sys.argv else 'total: 1 2 1') + '\\nProjective Dimension : 2')\n"
                    "elif sys.argv[1] == 'grobner': print('basis\\nx\\ny\\nz')\n"
                    f"else: print({transcript!r})\n", encoding="utf-8",
                )
                fixture.chmod(0o700)
                result = subprocess.run([sys.executable, str(VERIFY)], cwd=d,
                                        text=True, capture_output=True, timeout=10)
                self.assertEqual(result.returncode, expected, result.stdout + result.stderr)
                if expected:
                    self.assertIn("FAILURE: Torus Euler characteristic", result.stderr)
                    self.assertNotIn("ALL VERIFICATION TESTS PASSED", result.stdout)

    def test_complete_intersection_requires_the_koszul_betti_numbers_and_length(self):
        for totals, dimension, expected in (
            ("1 2 1", "2", 0), ("1 3 2", "2", 1), ("1 2 1", "3", 1),
            ("1 2 1\ntotal: 1 2 1", "2", 1),
        ):
            with self.subTest(totals=totals, dimension=dimension), TemporaryDirectory() as d:
                fixture = Path(d) / "bin" / "syzygy"
                fixture.parent.mkdir()
                fixture.write_text(
                    f"#!{sys.executable}\nimport sys\n"
                    "if sys.argv[1] == 'betti':\n"
                    "    if 'x,y,z,w' in sys.argv: print('total: 1 3 2\\nProjective Dimension : 2')\n"
                    f"    else: print({('total: ' + totals + chr(10) + 'Projective Dimension : ' + dimension)!r})\n"
                    "elif sys.argv[1] == 'grobner': print('basis\\nx\\ny\\nz')\n"
                    "else: print('Euler characteristic chi : 0')\n", encoding="utf-8",
                )
                fixture.chmod(0o700)
                result = subprocess.run([sys.executable, str(VERIFY)], cwd=d,
                                        text=True, capture_output=True, timeout=10)
                self.assertEqual(result.returncode, expected, result.stdout + result.stderr)
                if expected:
                    self.assertIn("FAILURE: Complete intersection", result.stderr)
                    self.assertNotIn("ALL VERIFICATION TESTS PASSED", result.stdout)

    def test_twisted_cubic_requires_the_actual_totals_row_and_dimension(self):
        for totals, dimension, expected in (("1 3 2", "2", 0),
                                             ("1 2 3", "2", 1),
                                             ("1 3 2", "12", 1)):
            with self.subTest(totals=totals, dimension=dimension), TemporaryDirectory() as d:
                fixture = Path(d) / "bin" / "syzygy"
                fixture.parent.mkdir()
                fixture.write_text(
                    f"#!{sys.executable}\n"
                    "import sys\n"
                    "if sys.argv[1] == 'betti':\n"
                    f"    print({('  '+chr(27)+'[1mtotal:'+chr(27)+'[0m '+totals)!r} if 'x,y,z,w' in sys.argv else 'total: 1 2 1')\n"
                    f"    print('Projective Dimension : {dimension}' if 'x,y,z,w' in sys.argv else 'Projective Dimension : 2')\n"
                    "elif sys.argv[1] == 'grobner':\n"
                    "    print('basis\\nx\\ny\\nz')\n"
                    "else:\n"
                    "    print('Euler characteristic chi      : 0')\n",
                    encoding="utf-8",
                )
                fixture.chmod(0o700)
                result = subprocess.run([sys.executable, str(VERIFY)], cwd=d,
                                        text=True, capture_output=True, timeout=10)
                self.assertEqual(result.returncode, expected, result.stdout + result.stderr)
                if expected:
                    self.assertIn("FAILURE: Twisted cubic", result.stderr)
                    self.assertNotIn("ALL VERIFICATION TESTS PASSED", result.stdout)


if __name__ == "__main__":
    unittest.main()
