"""Put VibraIR on the Desktop and in the Start menu (Windows).

If "Build EXE.bat" has made dist\\VibraIR.exe the shortcuts open that.
Otherwise they open app.py with pythonw, which runs the window with no
black console behind it.
"""

import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ICON = os.path.join(HERE, "vibrair.ico")
EXE = os.path.join(HERE, "dist", "VibraIR.exe")

DESCRIPTION = "Reads an infrared spectrum and says what it means"


def ps_quote(s):
    return "'" + s.replace("'", "''") + "'"


def main():
    if not sys.platform.startswith("win"):
        print("This only works on Windows.")
        return 1

    if os.path.exists(EXE):
        target, args, workdir = EXE, "", os.path.dirname(EXE)
    else:
        pyw = os.path.join(os.path.dirname(sys.executable), "pythonw.exe")
        if not os.path.exists(pyw):
            pyw = sys.executable
        target = pyw
        args = '"' + os.path.join(HERE, "app.py") + '"'
        workdir = HERE

    icon = ICON if os.path.exists(ICON) else target

    made = []
    for folder in ("Desktop", "Programs"):
        script = (
            f"$dir=[Environment]::GetFolderPath({ps_quote(folder)});"
            "$s=(New-Object -ComObject WScript.Shell)"
            ".CreateShortcut((Join-Path $dir 'VibraIR.lnk'));"
            f"$s.TargetPath={ps_quote(target)};"
            f"$s.Arguments={ps_quote(args)};"
            f"$s.WorkingDirectory={ps_quote(workdir)};"
            f"$s.IconLocation={ps_quote(icon + ',0')};"
            f"$s.Description={ps_quote(DESCRIPTION)};"
            "$s.Save(); Write-Output (Join-Path $dir 'VibraIR.lnk')"
        )
        r = subprocess.run(
            ["powershell", "-NoProfile", "-ExecutionPolicy", "Bypass",
             "-Command", script], capture_output=True, text=True)
        if r.returncode == 0:
            made.append(r.stdout.strip())
        else:
            print("Could not create the", folder, "shortcut:\n", r.stderr)

    for m in made:
        print("Shortcut created:", m)
    print("\nOpens:", target, args)
    return 0 if made else 1


if __name__ == "__main__":
    sys.exit(main())
