"""Unit tests for the version lines of the modules. Run with: python -m unittest discover -s tests/python"""
import os
import re
import subprocess
import tempfile
import unittest

MODULES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "modules")

# umi_tools loads Matplotlib, which prints this when the home folder cannot be written
FAKE_UMI_TOOLS = """#!/bin/sh
echo "Matplotlib created a temporary cache directory at /tmp/matplotlib-x because the default path \
(/.config/matplotlib) is not a writable directory; it is highly recommended to set the MPLCONFIGDIR \
environment variable to a writable directory: this speeds up the import of Matplotlib." >&2
echo "UMI-tools version: 1.1.4"
"""


class TestUmitoolsVersion(unittest.TestCase):
    def test_matplotlib_message_is_left_out(self):
        with open(os.path.join(MODULES, "nf-core", "umitools", "extract", "main.nf")) as handle:
            lines = re.findall(r"umitools: \\\$\((.*)\)\n", handle.read())
        self.assertEqual(len(lines), 2)  # single-end and paired-end
        with tempfile.TemporaryDirectory() as folder:
            tool = os.path.join(folder, "umi_tools")
            with open(tool, "w") as out:
                out.write(FAKE_UMI_TOOLS)
            os.chmod(tool, 0o755)
            env = dict(os.environ, PATH=folder + os.pathsep + os.environ["PATH"])
            for line in lines:
                command = line.replace("\\$", "$")  # as Nextflow writes it to the script
                printed = subprocess.run(["bash", "-c", command], env=env, stdout=subprocess.PIPE, check=True).stdout
                self.assertEqual(printed.decode(), "1.1.4\n")


if __name__ == "__main__":
    unittest.main()
