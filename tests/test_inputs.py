import io
import sys
import unittest
from contextlib import redirect_stderr
from pathlib import Path
from unittest.mock import patch

from amber2gaussian import parse_args


class InputFilesTest(unittest.TestCase):
    def test_required_inputs_must_be_files(self):
        for index in range(3):
            args = [__file__] * 3
            args[index] = str(Path(__file__).with_name("missing.input"))
            with self.subTest(index=index):
                self.assert_invalid(args)

    def test_parameter_file_cannot_be_a_directory(self):
        self.assert_invalid([__file__] * 3 + ["-p", str(Path(__file__).parent)])

    def assert_invalid(self, args):
        error = io.StringIO()
        with patch.object(sys, "argv", ["amber2gaussian"] + args), redirect_stderr(error):
            with self.assertRaises(SystemExit) as failure:
                parse_args()
        self.assertEqual(failure.exception.code, 2)
        self.assertIn("not a file", error.getvalue())

    def test_output_can_be_new(self):
        args = ["amber2gaussian"] + [__file__] * 3 + ["-o", "new-job"]
        with patch.object(sys, "argv", args):
            self.assertEqual(parse_args().output, "new-job")
