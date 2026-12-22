"""Check and package a native release build, using only the Python standard library."""

import argparse
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MACHINES = {"linux-x64": "Advanced Micro Devices X86-64", "linux-arm64": "AArch64", "linux-riscv64": "RISC-V"}
MACOS = {"macos-x64": "x86_64", "macos-arm64": "arm64"}
# Licenses of the runtime libraries inside the executable. macOS provides its own.
RUNTIME_LICENSES = {
    "linux": ["GCC-Exception.txt", "musl.txt"],
    "macos": [],
    "windows": ["GCC-Exception.txt", "MinGW-w64.txt", "winpthreads.txt"],
}


def check_binary(exe, target):
    env = dict(os.environ, LC_ALL="C")
    if target in MACHINES:
        info = subprocess.check_output(["readelf", "-hld", exe], text=True, env=env)
        if not re.search(r"Machine:\s+" + MACHINES[target], info) or "ELF64" not in info:
            raise SystemExit(f"Wrong ELF architecture for {target}")
        if "INTERP" in info or "NEEDED" in info:
            raise SystemExit("Expected a statically linked Linux executable")
    elif target in MACOS:
        archs = subprocess.check_output(["lipo", "-archs", exe], text=True, env=env).split()
        if archs != [MACOS[target]]:
            raise SystemExit(f"Wrong architecture for {target}: {archs}")
        info = subprocess.check_output(["otool", "-L", exe], text=True, env=env)
        libraries = set(re.findall(r"^\s+(\S+) \(", info, re.M))
        if not libraries or libraries - {"/usr/lib/libSystem.B.dylib", "/usr/lib/libc++.1.dylib"}:
            raise SystemExit(f"Unexpected macOS libraries: {libraries}")
        info = subprocess.check_output(["otool", "-l", exe], text=True, env=env)
        if not re.search(r"^\s*minos 11\.0$", info, re.M):
            raise SystemExit("Expected macOS 11.0 as the oldest supported version")
    else:
        info = subprocess.check_output(["objdump", "-p", exe], text=True, env=env)
        if "file format pei-x86-64" not in info:
            raise SystemExit("Expected a Windows x64 executable")
        dlls = set(re.findall(r"dll name:\s*(\S+)", info.lower()))
        if "kernel32.dll" not in dlls:
            raise SystemExit("Could not verify Windows imports")
        for dll in dlls - {"kernel32.dll", "msvcrt.dll", "ucrtbase.dll"}:
            if not re.fullmatch(r"api-ms-win-crt-[a-z0-9-]+\.dll", dll):
                raise SystemExit(f"Unexpected DLL dependency: {dll}")


def smoke_test(exe, tag):
    result = subprocess.run(
        [exe, "--nomonomfile", "--checkserre", "--integrated", "examples/CP2.in"],
        cwd=exe.parent, capture_output=True, text=True,
    )
    if result.returncode or not result.stdout.startswith("{True,{{1,0,0},"):
        raise SystemExit(f"Packaged CP2 example failed\n{result.stderr}\n{result.stdout}")
    banner = re.search(r"^\s*cohomCalg (v[0-9]+(?:\.[0-9]+)+[a-z]?)\s*$", result.stderr, re.M)
    if not banner:
        raise SystemExit("Missing cohomCalg version in program banner")
    version = banner[1]
    if tag and tag != version:
        raise SystemExit(f"Tag {tag} does not match executable version {version}")
    return version


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target", choices=[*MACHINES, *MACOS, "windows-x64"])
    parser.add_argument("--tag", help="Require this version in the program banner")
    args = parser.parse_args()
    windows = args.target == "windows-x64"
    name = "cohomcalg.exe" if windows else "cohomcalg"
    with tempfile.TemporaryDirectory() as tmp:
        package = Path(tmp) / "cohomcalg"
        (package / "examples").mkdir(parents=True)
        (package / "licenses").mkdir()
        exe = package / name
        shutil.copy2(ROOT / "bin" / name, exe)
        for example in (ROOT / "bin").glob("*.in"):
            shutil.copy2(example, package / "examples")
        check_binary(exe, args.target)
        version = smoke_test(exe, args.tag)

        for file in ("LICENSE", "Proper Citation.txt"):
            shutil.copy2(ROOT / file, package)
        shutil.copy2(ROOT / "source/polylib_mod/COPYING", package / "licenses/PolyLib.txt")
        for file in RUNTIME_LICENSES[args.target.split("-")[0]]:
            shutil.copy2(ROOT / "tools/licenses" / file, package / "licenses")
        command = r".\cohomcalg.exe examples\CP2.in" if windows else "./cohomcalg examples/CP2.in"
        ref = args.tag or os.environ.get("GITHUB_SHA", "master")
        project = "https://github.com/BenjaminJurke/cohomCalg"
        manual = (f"{project}/releases/download/{args.tag}/cohomcalg-manual.pdf"
                  if args.tag else f"{project}/tree/{ref}/manual")
        quarantine = (
            "The executable is not signed by a registered Apple developer. If macOS blocks\n"
            "it after a download with a browser, run this command once.\n\n"
            "    xattr -d com.apple.quarantine cohomcalg\n\n"
        ) if args.target in MACOS else ""
        (package / "README.txt").write_text(
            f"cohomCalg {version} for {args.target}\n\n"
            "Extract the archive and open a terminal in this directory.\n"
            f"Run the projective plane example with\n\n    {command}\n\n"
            f"{quarantine}"
            "The executable can also be used on its own. See Proper Citation.txt\n"
            "for citation information and LICENSE and licenses/ for license terms.\n\n"
            f"User manual\n{manual}\n\n"
            f"Source and optional Koszul extension\n{project}/tree/{ref}\n",
            encoding="utf-8",
        )
        output = ROOT / "dist" / f"cohomcalg-{args.target}"
        output.parent.mkdir(exist_ok=True)
        print(shutil.make_archive(str(output), "zip" if windows else "gztar", tmp, package.name))


if __name__ == "__main__":
    main()
