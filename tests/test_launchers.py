"""The .bat launchers are code too, and cmd.exe eats characters Python does not.

The build script once carried `'ERROR: %s is missing' % n` inside a
`python -c "..."` line. cmd.exe read `%s is missing' %` as a variable
reference, found no such variable, and deleted it, so Python received
`sys.exit('ERROR:  n)` and died on a SyntaxError before PyInstaller ever
ran. Nothing in the Python test suite could see this: the broken text
never existed in a .py file.
"""

import os
import re
import unittest

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def bat_files():
    return [os.path.join(HERE, n) for n in sorted(os.listdir(HERE))
            if n.lower().endswith(".bat")]


class BatchQuoting(unittest.TestCase):

    def test_there_are_bat_files_to_check(self):
        # A guard that silently checks nothing is worse than no guard.
        self.assertTrue(bat_files(), "no .bat files found to check")

    def test_no_percent_sign_that_cmd_would_swallow(self):
        # cmd.exe leaves these alone; everything else it tries to expand.
        safe = re.compile(
            r"%%"            # an escaped literal percent
            r"|%~[a-zA-Z]*\d" # %~dp0, %~nx1 ...
            r"|%\d"           # %0 .. %9, the script arguments
            r"|%[A-Za-z_][A-Za-z0-9_]*%"  # a paired %VAR% expansion
        )
        for path in bat_files():
            with self.subTest(bat=os.path.basename(path)):
                text = open(path, encoding="utf-8", errors="replace").read()
                left = safe.sub("", text)
                for i, line in enumerate(left.splitlines(), 1):
                    self.assertNotIn(
                        "%", line,
                        "a bare %% on line %d of %s: cmd.exe will delete it "
                        "or expand it into something else. Write %%%% for a "
                        "literal percent, or rewrite without one."
                        % (i, os.path.basename(path)))

    def test_the_old_broken_line_would_be_caught(self):
        # Proof the check above actually fires, rather than passing vacuously.
        broken = """python -c "import sys; sys.exit('ERROR: %s' % n)"\n"""
        safe = re.compile(r"%%|%~[a-zA-Z]*\d|%\d|%[A-Za-z_][A-Za-z0-9_]*%")
        self.assertIn("%", safe.sub("", broken))

    def test_embedded_python_actually_compiles(self):
        # A quoting slip inside `python -c "..."` is invisible until a user
        # double-clicks the file. Pull the code out and compile it here.
        found = 0
        for path in bat_files():
            text = open(path, encoding="utf-8", errors="replace").read()
            for i, line in enumerate(text.splitlines(), 1):
                m = re.search(r'python\s+-c\s+"(.*)"\s*(?:\d>\S+\s*)?$', line)
                if not m:
                    continue
                found += 1
                with self.subTest(bat=os.path.basename(path), line=i):
                    try:
                        compile(m.group(1), "<bat>", "exec")
                    except SyntaxError as exc:
                        self.fail("line %d of %s embeds Python that will not "
                                  "compile: %s" % (i, os.path.basename(path), exc))
        self.assertGreater(found, 0, "no embedded python -c lines were found")

    def test_every_bat_runs_from_its_own_folder(self):
        # Double-clicking from a zip viewer or another drive starts the
        # script somewhere else entirely.
        for path in bat_files():
            with self.subTest(bat=os.path.basename(path)):
                text = open(path, encoding="utf-8", errors="replace").read()
                self.assertIn('cd /d "%~dp0"', text)

    def test_the_files_the_build_checks_for_all_exist(self):
        # The list is written by hand and drifts when a module is renamed.
        build = os.path.join(HERE, "Build EXE.bat")
        text = open(build, encoding="utf-8", errors="replace").read()
        named = re.findall(r"'([a-z_]+\.py)'", text)
        self.assertGreater(len(named), 5, "the pre-flight list went missing")
        for name in named:
            with self.subTest(module=name):
                self.assertTrue(os.path.exists(os.path.join(HERE, name)),
                                name + " is checked for but is not here")

    def test_the_icon_the_build_and_shortcut_use_is_present(self):
        for fn in ("Build EXE.bat", "make_shortcut.py"):
            text = open(os.path.join(HERE, fn), encoding="utf-8",
                        errors="replace").read()
            for icon in set(re.findall(r"([A-Za-z0-9_]+\.ico)", text)):
                with self.subTest(file=fn, icon=icon):
                    self.assertTrue(os.path.exists(os.path.join(HERE, icon)),
                                    icon + " is referenced by " + fn
                                    + " but is not here")


if __name__ == "__main__":
    unittest.main()
