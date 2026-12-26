"""Exercise the shipped verifier on transcript-level solver fixtures."""
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

VERIFY = Path(__file__).with_name("verify_systems.py").resolve()


class SolverVerifierTests(unittest.TestCase):
    def test_grobner_checks_actual_basis_rows(self):
        whitney = "Reduced Groebner Basis:\n  g_1 = x\n  g_2 = y²\n  g_3 = y z"
        cyclic = "Reduced Groebner Basis:\n  g_1 = z²w⁴ - 2w² - yw + zw + yz\n  g_2 = z³w² + z²w³ - z - w\n  g_3 = yw⁴ + w⁵ - y - w\n  g_4 = yzw² + z²w² - yw³ + zw³ - w⁴ - 1\n  g_5 = yz² + z²w - yw² - w³\n  g_6 = y² + 2yw + w²\n  g_7 = x + y + z + w"
        for w, c, expected in (
            (whitney, cyclic, 0),
            ("x and y appeared in the input, not a basis", cyclic, 1),
            (whitney, "header\nlog 1\nlog 2\nlog 3", 1),
            (whitney, "Reduced Groebner Basis:\n  g_1 = x\n  g_2 = y\n  g_3 = z\n  g_4 = w", 1),
            (whitney, cyclic.replace("2w²", "3w²"), 1),
            (whitney + "\n  g_4 = ", cyclic, 1),
            (whitney, cyclic + "\n  g_8 = ", 1),
            (whitney, cyclic.replace("g_7 = x + y + z + w", "g_7 = x + y + z + w + 1"), 1),
            (whitney, "Reduced Groebner Basis:\n  g_1 = x\n  g_1 = y\n  g_2 = z\n  g_3 = w", 1),
        ):
            with self.subTest(w=w, c=c), TemporaryDirectory() as d:
                fixture = Path(d) / "bin" / "syzygy"
                fixture.parent.mkdir()
                fixture.write_text(
                    f"#!{sys.executable}\n"
                    "import sys\n"
                    "if sys.argv[1] == 'betti': print(('total: 1 3 2' if 'x,y,z,w' in sys.argv else 'total: 1 2 1') + '\\nProjective Dimension : 2')\n"
                    f"elif sys.argv[1] == 'grobner': print({w!r} if 'x,y,z' in sys.argv else {c!r})\n"
                    "else: print('Euler characteristic chi : 0')\n", encoding="utf-8",
                )
                fixture.chmod(0o700)
                for flags in ([], ["-O"]):
                    result = subprocess.run([sys.executable, *flags, str(VERIFY)], cwd=d,
                                            text=True, capture_output=True, timeout=10)
                    self.assertEqual(result.returncode, expected, result.stdout + result.stderr)
                    if expected:
                        self.assertNotIn("ALL VERIFICATION TESTS PASSED", result.stdout)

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
                    "elif sys.argv[1] == 'grobner': print(('Reduced Groebner Basis:\\n  g_1 = x\\n  g_2 = y²\\n  g_3 = y z' if 'x,y,z' in sys.argv else 'Reduced Groebner Basis:\\n  g_1 = z²w⁴ - 2w² - yw + zw + yz\\n  g_2 = z³w² + z²w³ - z - w\\n  g_3 = yw⁴ + w⁵ - y - w\\n  g_4 = yzw² + z²w² - yw³ + zw³ - w⁴ - 1\\n  g_5 = yz² + z²w - yw² - w³\\n  g_6 = y² + 2yw + w²\\n  g_7 = x + y + z + w'))\n"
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
                    "elif sys.argv[1] == 'grobner': print(('Reduced Groebner Basis:\\n  g_1 = x\\n  g_2 = y²\\n  g_3 = y z' if 'x,y,z' in sys.argv else 'Reduced Groebner Basis:\\n  g_1 = z²w⁴ - 2w² - yw + zw + yz\\n  g_2 = z³w² + z²w³ - z - w\\n  g_3 = yw⁴ + w⁵ - y - w\\n  g_4 = yzw² + z²w² - yw³ + zw³ - w⁴ - 1\\n  g_5 = yz² + z²w - yw² - w³\\n  g_6 = y² + 2yw + w²\\n  g_7 = x + y + z + w'))\n"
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
                    "    print(('Reduced Groebner Basis:\\n  g_1 = x\\n  g_2 = y²\\n  g_3 = y z' if 'x,y,z' in sys.argv else 'Reduced Groebner Basis:\\n  g_1 = z²w⁴ - 2w² - yw + zw + yz\\n  g_2 = z³w² + z²w³ - z - w\\n  g_3 = yw⁴ + w⁵ - y - w\\n  g_4 = yzw² + z²w² - yw³ + zw³ - w⁴ - 1\\n  g_5 = yz² + z²w - yw² - w³\\n  g_6 = y² + 2yw + w²\\n  g_7 = x + y + z + w'))\n"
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


class PagesArtifactTests(unittest.TestCase):
    def test_page_upload_and_deploy_have_matching_attempt_scoped_names(self):
        workflow = (Path(__file__).resolve().parents[1] / ".github/workflows/pages.yml").read_text()
        upload = workflow.split("uses: actions/upload-pages-artifact@v3", 1)[1].split("- name: Deploy", 1)[0]
        deploy = workflow.split("uses: actions/deploy-pages@v4", 1)[1]
        expected = "github-pages-" + "$" + "{{ github.run_attempt }}"
        self.assertIn("name: " + expected, upload)
        self.assertIn("artifact_name: " + expected, deploy)
        self.assertNotEqual(expected.replace("$" + "{{ github.run_attempt }}", "1"),
                            expected.replace("$" + "{{ github.run_attempt }}", "2"))


if __name__ == "__main__":
    unittest.main()
