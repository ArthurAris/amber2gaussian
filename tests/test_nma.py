"""End-to-end tests using the NMA example (12 solute atoms and 1522 waters).

The script is run as a command, and its output is compared with values read
directly from ParmEd rather than with saved output files.

Tests marked with expectedFailure describe the correct behaviour for bugs that
are still open. Remove the decorator when fixing the corresponding issue.
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import parmed as pmd
from parmed.amber import NetCDFTraj

from amber2gaussian import closest_waters

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "amber2gaussian.py"
EXAMPLE = ROOT / "example"
TIMEOUT = 30  # seconds; a normal run takes well under one

ROUTE = "# route section\n\ntitle\n\n{total_charge} 1 {qm_charge} 1\n"
BOTTOM = 'HrmBnd1 "HW" "HW" "OW"   0.00   0.0000\n'
SOLUTE = set(range(12))
ACE = set(range(6))
NME = set(range(6, 12))

ONIOM_ATOM = re.compile(
    r"(?P<element>[A-Z][a-z]?)-(?P<type>\w+)-(?P<charge>-?\d+\.\d+)"
    r"\(PDBName=(?P<name>\w+),ResName=(?P<resname>\w+),ResNum=(?P<resnum>\d+)\)"
    r"\s+(?P<freeze>0|-1)\s+(?P<x>\S+)\s+(?P<y>\S+)\s+(?P<z>\S+)"
    r" (?P<layer>[HL])(?P<link>.*)")
QM_ATOM = re.compile(
    r"(?P<element>[A-Z][a-z]?)(\(Fragment=(?P<fragment>\d+)\))?"
    r"\s+(?P<freeze>0|-1)\s+(?P<x>\S+)\s+(?P<y>\S+)\s+(?P<z>\S+)(?P<comment>.*)")


def undirected(types):
    """The same key for a list of atom types and its reverse"""
    return min(tuple(types), tuple(reversed(types)))


def xyz(match):
    return [float(match[axis]) for axis in "xyz"]


class NMATestCase(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.parm = pmd.load_file(str(EXAMPLE / "NMA.prmtop"),
                                 str(EXAMPLE / "NMA.inpcrd"))
        cls.elements = [pmd.periodic_table.Element[a.element] for a in cls.parm.atoms]

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = Path(tmp.name)
        for name in ("NMA.prmtop", "NMA.inpcrd"):
            shutil.copy(EXAMPLE / name, self.dir)
        (self.dir / "top.txt").write_text(ROUTE)
        (self.dir / "bottom.txt").write_text(BOTTOM)

    def write_input(self, *lines, files=("job_top=top.txt", "job_bottom=bottom.txt")):
        (self.dir / "job.in").write_text("\n".join([*files, *lines]) + "\n")

    def execute(self, *extra, top="NMA.prmtop", crd="NMA.inpcrd", timeout=TIMEOUT):
        return subprocess.run(
            [sys.executable, str(SCRIPT), top, crd, "job.in", *extra],
            cwd=self.dir, capture_output=True, text=True, timeout=timeout)

    def convert(self, *lines, extra=(), job="oniom", **kwargs):
        """Runs a job that must succeed; returns the text after the route section"""
        self.write_input(f"job_type={job}", *lines)
        result = self.execute("-o", "out", *extra, **kwargs)
        self.assertEqual(result.returncode, 0, result.stderr)
        return self.read_output(job=job)

    def read_output(self, name="out", job="oniom", frame=0):
        text = (self.dir / f"{name}.{job}.{frame}.gjf").read_text()
        route = ROUTE.format(total_charge=0, qm_charge=0)
        self.assertTrue(text.startswith(route), text[:200])
        return text[len(route):]

    def parse_atoms(self, text, pattern):
        """Returns the matches for the geometry section and the text after it"""
        geometry, rest = text.split("\n\n", 1)
        matches = [pattern.fullmatch(line) for line in geometry.split("\n")]
        self.assertNotIn(None, matches)
        return matches, rest

    def assert_positions(self, matches, indices, shift=0.0):
        expected = self.parm.coordinates[list(indices)] + shift
        np.testing.assert_allclose([xyz(m) for m in matches], expected, atol=1e-6)

    def assert_clean_error(self, result):
        self.assertNotEqual(result.returncode, 0)
        self.assertNotIn("Traceback", result.stderr)

    # Expected values, taken from ParmEd

    def expected_connectivity(self, selected):
        order = {idx: n + 1 for n, idx in enumerate(sorted(selected))}
        partners = {n: set() for n in order.values()}
        for bond in self.parm.bonds:
            ends = sorted((bond.atom1.idx, bond.atom2.idx))
            if selected.issuperset(ends):
                partners[order[ends[0]]].add(order[ends[1]])
        return partners

    def expected_dihedrals(self, selected):
        """{types: (phases, force constants)} for proper dihedrals"""
        expected = {}
        for dih in self.parm.dihedrals:
            atoms = (dih.atom1, dih.atom2, dih.atom3, dih.atom4)
            if dih.improper or not selected.issuperset(a.idx for a in atoms):
                continue
            phases, constants = expected.setdefault(
                undirected([a.type for a in atoms]), ([0] * 4, [0.0] * 4))
            phases[dih.type.per - 1] = round(dih.type.phase)
            constants[dih.type.per - 1] = round(dih.type.phi_k, 3)
        return expected

    @staticmethod
    def parse_dihedrals(text):
        found = {}
        for line in re.findall(r"^AmbTrs .*$", text, re.M):
            values = [float(v) for v in line.rsplit('"', 1)[1].split()]
            key = undirected(re.findall(r'"(\w+)"', line))
            assert key not in found, f"Repeated dihedral: {line}"
            assert values[8:] == [1.0], line
            found[key] = (values[:4], values[4:8])
        return found


class OniomTest(NMATestCase):
    def test_geometry(self):
        atoms, _ = self.parse_atoms(self.convert("high_level_mask=:1,2"), ONIOM_ATOM)
        self.assertEqual(len(atoms), len(self.parm.atoms))
        self.assert_positions(atoms, range(len(self.parm.atoms)))
        for match, atom, element in zip(atoms, self.parm.atoms, self.elements):
            self.assertEqual(
                (match["element"], match["type"], match["name"], match["resname"]),
                (element, atom.type, atom.name, atom.residue.name))
            self.assertEqual(int(match["resnum"]), atom.residue.idx + 1)
            self.assertAlmostEqual(float(match["charge"]), atom.charge, places=5)
            self.assertEqual(match["layer"], "H" if atom.idx in SOLUTE else "L")
            self.assertEqual((match["freeze"], match["link"]), ("0", ""))

    def test_connectivity(self):
        for mask, selected in (("@*", set(range(len(self.parm.atoms)))),
                               (":2-4", set(range(6, 18)))):
            with self.subTest(mask=mask):
                text = self.convert(f"mask={mask}", f"high_level_mask={mask}")
                _, rest = self.parse_atoms(text, ONIOM_ATOM)
                found = {}
                for line in rest.split("NonBon")[0].splitlines():
                    first, *others = line.split()
                    self.assertEqual(set(others[1::2]) - {"1.0"}, set())
                    found[int(first)] = {int(n) for n in others[::2]}
                self.assertEqual(found, self.expected_connectivity(selected))

    def test_connectivity_can_be_omitted(self):
        text = self.convert("mask=:1,2", "high_level_mask=:1,2", "print_connectivity=False")
        _, rest = self.parse_atoms(text, ONIOM_ATOM)
        self.assertTrue(rest.startswith("NonBon"), rest[:100])

    def test_link_atoms_and_freezing(self):
        # The boundary cuts the C-N peptide bond (atoms 5 and 7, from 1)
        for qm, frozen, link, bonded, h_type in ((ACE, NME, 6, 5, "H4"),
                                                 (NME, ACE, 4, 7, "H")):
            for freeze_capping in (False, True):
                with self.subTest(link=link, freeze_capping=freeze_capping):
                    masks = {6: (":1", ":2"), 4: (":2", ":1")}[link]
                    text = self.convert(
                        "mask=:1,2", f"high_level_mask={masks[0]}",
                        f"freeze_mask={masks[1]}", f"freeze_capping={freeze_capping}")
                    atoms, _ = self.parse_atoms(text, ONIOM_ATOM)
                    self.assertEqual(len(atoms), 12)
                    for idx, match in enumerate(atoms):
                        self.assertEqual(match["layer"], "H" if idx in qm else "L")
                        is_frozen = idx in frozen and (idx != link or freeze_capping)
                        self.assertEqual(match["freeze"], "-1" if is_frozen else "0")
                        expected = f"H-{h_type} {bonded} 0.0000" if idx == link else ""
                        self.assertEqual(" ".join(match["link"].split()), expected)

    def test_unknown_link_type_is_reported(self):
        # The boundary cuts the N-CT bond, leaving CT in the QM region
        atoms, _ = self.parse_atoms(
            self.convert("mask=:1,2", "high_level_mask=@9-12"), ONIOM_ATOM)
        self.assertIn("no link type", atoms[6]["link"])

    def test_mm_parameters(self):
        text = self.convert("high_level_mask=:1,2")
        number = r"(-?[\d.]+)"

        vdw = re.findall(rf'^VDW "(\w+)"\s+{number}\s+{number}$', text, re.M)
        self.assertEqual(sorted(vdw), sorted({
            (a.type, f"{a.rmin:.4f}", f"{a.epsilon:.4f}") for a in self.parm.atoms}))

        bonds = re.findall(rf'^HrmStr1 "(\w+)" "(\w+)" {number} {number}$', text, re.M)
        self.assertEqual(sorted(bonds), sorted({
            (*sorted((b.atom1.type, b.atom2.type)), f"{b.type.k:.2f}", f"{b.type.req:.4f}")
            for b in self.parm.bonds}))

        angles = re.findall(
            rf'^HrmBnd1 "(\w+)" "(\w+)" "(\w+)" {number} {number}$', text, re.M)
        self.assertEqual(sorted(angles), sorted({
            (*undirected((a.atom1.type, a.atom2.type, a.atom3.type)),
             f"{a.type.k:.1f}", f"{a.type.theteq:.1f}") for a in self.parm.angles}))

        impropers = re.findall(
            rf'^ImpTrs "(\w+)" "(\w+)" "(\w+)" "(\w+)"\s*{number} {number} {number}\s*$',
            text, re.M)
        self.assertEqual(sorted(impropers), sorted({
            (d.atom1.type, d.atom2.type, d.atom3.type, d.atom4.type,
             f"{d.type.phi_k:.1f}", f"{d.type.phase:.1f}", f"{d.type.per:.1f}")
            for d in self.parm.dihedrals if d.improper}))

    def test_dihedrals(self):
        text = self.convert("high_level_mask=:1,2")
        self.assertEqual(self.parse_dihedrals(text), self.expected_dihedrals(SOLUTE))

    def test_dihedrals_of_partial_selections(self):
        # Some dihedrals include both selected and unselected atoms (issue #9)
        for mask, selected in (("@1-8", set(range(8))),
                               ("@1-9,11,12", SOLUTE - {9})):
            with self.subTest(mask=mask):
                text = self.convert(f"mask={mask}", f"high_level_mask={mask}")
                self.assertEqual(self.parse_dihedrals(text),
                                 self.expected_dihedrals(selected))

    def test_last_dihedral_can_be_proper(self):
        # The last dihedral in the NMA topology is an improper (issue #9)
        parm = pmd.load_file(str(EXAMPLE / "NMA.prmtop"), str(EXAMPLE / "NMA.inpcrd"))
        parm.strip(":WAT")
        parm.dihedrals[-1].delete()
        del parm.dihedrals[-1]
        parm.remake_parm()
        parm.save(str(self.dir / "proper.prmtop"))
        parm.save(str(self.dir / "proper.inpcrd"))
        text = self.convert(top="proper.prmtop", crd="proper.inpcrd")
        self.assertEqual(self.parse_dihedrals(text), self.expected_dihedrals(SOLUTE))

    def test_bottom_file_is_appended(self):
        text = self.convert("mask=:1,2", "high_level_mask=:1,2")
        self.assertTrue(text.endswith(BOTTOM + "\n" * 5))

    def test_external_parameters(self):
        for param_file, ending in (("ff.prm", "@ff.prm/N\n\n"), ("", None)):
            with self.subTest(param_file=param_file):
                text = self.convert("mask=:1,2", "high_level_mask=:1,2",
                                    extra=("-p", param_file))
                self.assertNotRegex(text, "NonBon|VDW|HrmStr1|HrmBnd1|AmbTrs|ImpTrs")
                if ending:
                    self.assertTrue(text.endswith(ending))
                else:
                    self.assertNotIn("@", text)


class RegularAndEetTest(NMATestCase):
    def assert_charges(self, text, indices):
        rows = [[float(v) for v in line.split()] for line in text.splitlines()]
        expected = [[*self.parm.coordinates[i], self.parm.atoms[i].charge] for i in indices]
        np.testing.assert_allclose(rows, expected, atol=1e-5)

    def test_regular(self):
        text = self.convert("high_level_mask=:1,2", job="regular")
        atoms, rest = self.parse_atoms(text, QM_ATOM)
        self.assertEqual([m["element"] for m in atoms], self.elements[:12])
        self.assert_positions(atoms, range(12))
        self.assertEqual(rest, "")

    def test_regular_with_capping_and_charges(self):
        text = self.convert("high_level_mask=:1", "use_charges=True", job="regular")
        atoms, rest = self.parse_atoms(text, QM_ATOM)
        # N (index 6) becomes a capping H, so it isn't a point charge
        self.assertEqual([m["element"] for m in atoms], self.elements[:6] + ["H"])
        self.assertIn("Capping H", atoms[-1]["comment"])
        self.assert_positions(atoms, range(7))
        self.assert_charges(rest, range(7, len(self.parm.atoms)))

    def test_eet_fragments_and_charges(self):
        text = self.convert("fragments=2", "fragment1_mask=:1", "fragment2_mask=:2",
                            "use_charges=True", job="eet")
        atoms, rest = self.parse_atoms(text, QM_ATOM)
        self.assertEqual([m["fragment"] for m in atoms], ["1"] * 6 + ["2"] * 6)
        self.assert_positions(atoms, range(12))
        self.assert_charges(rest, range(12, len(self.parm.atoms)))

    def test_eet_capping_atom_joins_its_fragment(self):
        text = self.convert("fragments=2", "fragment1_mask=:3", "fragment2_mask=:1",
                            job="eet")
        atoms, _ = self.parse_atoms(text, QM_ATOM)
        self.assertEqual([m["fragment"] for m in atoms],
                         ["2"] * 6 + ["1"] * 3 + ["2"])
        self.assert_positions(atoms, [*range(6), 12, 13, 14, 6])


class WaterSelectionTest(NMATestCase):
    def closest_waters(self, reference, count):
        """Atom indices of the waters closest to the reference atoms"""
        reference = self.parm.coordinates[list(reference)]

        def distance(water):
            coords = self.parm.coordinates[[a.idx for a in water.atoms]]
            return np.linalg.norm(coords[:, None] - reference[None], axis=-1).min()

        waters = [r for r in self.parm.residues if r.name == "WAT"]
        return sorted(a.idx for water in sorted(waters, key=distance)[:count]
                      for a in water.atoms)

    def assert_selected(self, expected, *lines, **kwargs):
        text = self.convert("high_level_mask=:1,2", *lines, job="regular", **kwargs)
        atoms, _ = self.parse_atoms(text, QM_ATOM)
        self.assert_positions(atoms, [*range(12), *expected])

    def assert_rejected(self, message, *lines):
        self.write_input("job_type=regular", "high_level_mask=:1,2", *lines)
        result = self.execute()
        self.assert_clean_error(result)
        self.assertIn(message, result.stderr)
        self.assertEqual(list(self.dir.glob("*.gjf")), [])

    def test_closest_waters_are_selected(self):
        for count in (0, 1, 5, 200):
            with self.subTest(count=count):
                self.assert_selected(self.closest_waters(SOLUTE, count),
                                     "waters_from=:1,2", f"n_waters={count}")

    def test_waters_in_oniom_high_level(self):
        text = self.convert("high_level_mask=:1,2", "waters_from=:1,2", "n_waters=5")
        atoms, _ = self.parse_atoms(text, ONIOM_ATOM)
        high = {idx for idx, match in enumerate(atoms) if match["layer"] == "H"}
        self.assertEqual(high, SOLUTE | set(self.closest_waters(SOLUTE, 5)))

    def test_waters_at_the_same_distance(self):
        # Residues 3-6 are waters, so they are all at distance 0 (issue #2).
        # Ties are resolved in topology order.
        self.assert_selected(range(12, 18), "waters_from=:3-6", "n_waters=2", timeout=5)

    def test_waters_from_keeps_its_case(self):
        names = [a.name for a in self.parm.atoms[:6]]
        self.assert_selected(self.closest_waters([names.index("CH3")], 3),
                             "waters_from=:1@CH3", "n_waters=3")

    def test_too_few_waters_is_an_error(self):
        self.assert_rejected("1522", "waters_from=:1,2", "n_waters=5000")

    def test_empty_reference_is_an_error(self):
        self.assert_rejected("waters_from", "waters_from=:LIG", "n_waters=2")

    def test_n_waters_must_be_a_non_negative_integer(self):
        for value in ("-1", "2.5", "abc"):
            with self.subTest(value=value):
                self.assert_rejected("n_waters", "waters_from=:1,2", f"n_waters={value}")

    def test_four_point_waters(self):
        structure = pmd.Structure()
        structure.add_atom(pmd.Atom(name="C", atomic_number=6), "LIG", 1)
        for number, x in ((2, 9.0), (3, 3.0), (4, 6.0)):
            for name, element in (("O", 8), ("H1", 1), ("H2", 1), ("EPW", 0)):
                structure.add_atom(pmd.Atom(name=name, atomic_number=element), "WAT", number)
        structure.coordinates = [[0, 0, 0]] + [
            [x, y, 0] for x in (9.0, 3.0, 6.0) for y in range(4)]
        selected = closest_waters(structure, {"waters_from": ":LIG", "n_waters": 2})
        self.assertEqual(sorted(selected), list(range(5, 13)))


class FramesAndFilesTest(NMATestCase):
    def test_trajectory_frames(self):
        trajectory = NetCDFTraj.open_new(str(self.dir / "traj.nc"),
                                         len(self.parm.atoms), box=False)
        for frame in range(3):
            trajectory.add_coordinates(self.parm.coordinates + frame)
        trajectory.close()
        for extra, count in (((), 3), (("-f", "2"), 2)):
            with self.subTest(count=count):
                for old in self.dir.glob("*.gjf"):
                    old.unlink()
                self.convert("mask=:1,2", "high_level_mask=:1,2", crd="traj.nc", extra=extra)
                self.assertEqual({p.name for p in self.dir.glob("*.gjf")},
                                 {f"out.oniom.{n}.gjf" for n in range(count)})
                for frame in range(count):
                    atoms, _ = self.parse_atoms(self.read_output(frame=frame), ONIOM_ATOM)
                    self.assert_positions(atoms, range(12), shift=frame)

    def test_default_output_name_and_log(self):
        self.write_input("mask=:1,2", "high_level_mask=:1,2")
        for _ in range(2):
            self.assertEqual(self.execute().returncode, 0)
        self.assertTrue((self.dir / "amber2gaussian.oniom.0.gjf").is_file())
        log = (self.dir / "amber2gaussian.log").read_text()
        self.assertEqual(log.count("NMA.prmtop NMA.inpcrd job.in"), 2)


@unittest.skipIf(os.name == "nt", "Windows doesn't use the first line of the script")
class CommandTest(NMATestCase):
    """Runs amber2gaussian.py as a command found in $PATH, as in the README"""

    def run_command(self, *args):
        # The active environment comes first, as with conda
        path = os.pathsep.join([str(Path(sys.executable).parent), str(ROOT), os.environ["PATH"]])
        return subprocess.run(["/usr/bin/env", "amber2gaussian.py", *args], cwd=self.dir,
                              env={**os.environ, "PATH": path}, capture_output=True,
                              text=True, timeout=TIMEOUT)

    def test_run_from_path(self):
        self.write_input("mask=:1,2")
        result = self.run_command("NMA.prmtop", "NMA.inpcrd", "job.in")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue((self.dir / "amber2gaussian.oniom.0.gjf").is_file())

    def test_help_gives_the_default_output_name(self):
        result = subprocess.run([sys.executable, str(SCRIPT), "-h"], capture_output=True,
                                text=True, timeout=TIMEOUT)
        self.assertIn("amber2gaussian.<jobtype>.<frame>.gjf", result.stdout)
        self.assertNotIn("<topfile>", result.stdout)


class InputParsingTest(NMATestCase):
    def assert_rejected(self, message, *extra):
        """The job must stop with a clear error, before writing any output"""
        result = self.execute(*extra)
        self.assert_clean_error(result)
        self.assertIn(message, result.stderr)
        self.assertEqual(list(self.dir.glob("*.gjf")), [])

    def test_readme_example(self):
        readme = (ROOT / "README.md").read_text()
        example = re.search(r"example input file is as follows:\s+```\n(.*?)```", readme, re.S)[1]
        self.assertIn("#", example)
        (self.dir / "job.in").write_text(example)
        result = self.execute("-o", "readme")
        self.assertEqual(result.returncode, 0, result.stderr)
        shutil.copy(EXAMPLE / "input.in", self.dir / "job.in")
        self.assertEqual(self.execute("-o", "plain").returncode, 0)
        self.assertEqual((self.dir / "readme.oniom.0.gjf").read_text(),
                         (self.dir / "plain.oniom.0.gjf").read_text())

    def test_comments(self):
        plain = self.convert("mask=:1,2", "high_level_mask=:1", "print_connectivity=false")
        commented = self.convert("# mask=:3", "  # high_level_mask=:3",
                                 "mask=:1,2   # solute, i.e. mask=:1,2",
                                 "high_level_mask=:1\t# ACE",
                                 "print_connectivity=False # no table")
        self.assertEqual(commented, plain)

    def test_hash_inside_a_filename_is_not_a_comment(self):
        (self.dir / "top#1.txt").write_text(ROUTE)
        self.write_input("mask=:1,2", files=("job_top=top#1.txt", "job_bottom=bottom.txt"))
        result = self.execute("-o", "out")
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_filenames_keep_their_case(self):
        (self.dir / "Route.txt").write_text(ROUTE)
        (self.dir / "Bottom.TXT").write_text("! Extra parameters\n")
        self.write_input("mask=:1,2", files=("job_top=Route.txt", "job_bottom=Bottom.TXT"))
        result = self.execute("-o", "out")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("! Extra parameters\n", self.read_output())

    def test_other_values_ignore_case(self):
        self.write_input("mask=:1,2", "JOB_TYPE=ONIOM", "print_connectivity=TRUE")
        result = self.execute("-o", "out")
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_job_top_must_be_a_file(self):
        for files, message in ((("job_bottom=bottom.txt",), "A filename must be given"),
                               (("job_top=missing.txt", "job_bottom=bottom.txt"), "missing.txt"),
                               (("job_top=", "job_bottom=bottom.txt"), "job_top")):
            with self.subTest(files=files):
                self.write_input("mask=:1,2", files=files)
                self.assert_rejected(message)

    def test_job_bottom_must_be_a_file(self):
        for files in (("job_top=top.txt",), ("job_top=top.txt", "job_bottom=missing.txt")):
            with self.subTest(files=files):
                self.write_input("mask=:1,2", files=files)
                self.assert_rejected("job_bottom")

    def test_job_bottom_is_only_needed_to_write_parameters(self):
        for job, extra in (("oniom", ("-p", "ff.prm")), ("oniom", ("-p", "")), ("regular", ())):
            for files in (("job_top=top.txt",), ("job_top=top.txt", "job_bottom=missing.txt")):
                with self.subTest(job=job, extra=extra, files=files):
                    self.write_input(f"job_type={job}", "mask=:1,2", "high_level_mask=:1,2",
                                     files=files)
                    result = self.execute(*extra)
                    self.assertEqual(result.returncode, 0, result.stderr)

    def test_invalid_options_are_rejected(self):
        for lines, message in ((["job_type=other"], "Job type must be"),
                               (["job_type=eet"], "number of fragments"),
                               (["job_type=eet", "fragments=abc"], "is not valid"),
                               (["job_type=eet", "fragments=0"], "must be between 1"),
                               (["job_type=eet", "fragments=31"], "must be between 1"),
                               (["job_type=eet", "fragments=2", "fragment1_mask=:1"],
                                "fragment2_mask")):
            with self.subTest(lines=lines):
                self.write_input(*lines)
                self.assert_rejected(message)


class KnownBugsTest(NMATestCase):
    """Correct behaviour for open issues; see the note at the top of the file"""

    @unittest.expectedFailure
    def test_issue_3_swapped_files(self):
        self.write_input()
        self.assert_clean_error(self.execute(top="NMA.inpcrd", crd="NMA.prmtop"))

    @unittest.expectedFailure
    def test_issue_5_coordinates_do_not_match_topology(self):
        self.parm[":1-100"].save(str(self.dir / "short.inpcrd"))
        self.write_input()
        self.assert_clean_error(self.execute(crd="short.inpcrd"))


if __name__ == "__main__":
    unittest.main()
