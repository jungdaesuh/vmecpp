"""Derive raw 36-point mixed-stride kernels from pinned vendored SPIRAL code.

The FFT arithmetic is retained. Only packed-complex addresses, the batch bound,
workspace storage, and the forward output diagonal change. No SPIRAL install is needed.
Run from any directory; generated files are relative to this script.
"""

import argparse
import hashlib
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
BATCHES = (4, 8, 12, 16, 20, 24, 36, 48, 60, 72)
SOURCE_HASHES = {
    "iprdftbat": "6fae0668f45372a1d6bd8ea8d9267008e12580e448b116c71b91b3c7b1c602d0",
    "prdftbat": "0cf05ca03d352495b680301c3c19fdd5a5b4af588c2a71645c34bac407331b90",
}
BEGIN = "// BEGIN generated mixed-stride registrations\n"
END = "// END generated mixed-stride registrations\n"


def marked(text):
    return BEGIN + text + END


def strip_registration(text):
    return re.sub(
        r"^[ \t]*" + re.escape(BEGIN) + r".*?^[ \t]*" + re.escape(END),
        "",
        text,
        flags=re.DOTALL | re.MULTILINE,
    )


def remap_dereferences(text, pointer):
    """Rewrite pointer dereferences with balanced C parentheses, not a C parser."""
    result = []
    cursor = 0
    while cursor < len(text):
        start = text.find("*(", cursor)
        if start < 0:
            result.append(text[cursor:])
            break
        result.append(text[cursor:start])
        end = start + 2
        depth = 1
        while depth:
            if text[end] == "(":
                depth += 1
            elif text[end] == ")":
                depth -= 1
            end += 1
        expression = text[start + 2 : end - 1]
        if re.search(rf"\b{pointer}\b", expression):
            offset = re.sub(rf"\b{pointer}\b", "0", expression)
            # Each packed scalar pair is one complex bin; batch is contiguous
            # within a bin. The original batch offset was removed beforehand.
            result.append(f"{pointer}[2 * nb * (({offset}) / 2) + ({offset}) % 2]")
        else:
            result.append(text[start:end])
        cursor = end
    return "".join(result)


def format_cpp(text, formatter):
    return subprocess.run(
        [formatter, "--style=Google"],
        input=text,
        text=True,
        capture_output=True,
        check=True,
    ).stdout


def generate(kind, formatter):
    directory = ROOT / f"lib_fftx_{kind}_cpu_srcs"
    stem = f"fftx_{kind}_36_bat_72_APar_APar_CPU"
    source = directory / f"{stem}.cpp"
    raw = source.read_bytes()
    if hashlib.sha256(raw).hexdigest() != SOURCE_HASHES[kind]:
        message = f"Pinned source changed: {source}"
        raise ValueError(message)
    text = raw.decode("ascii")
    tables = re.findall(r"static double (D\d+\[\d+\]);", text)
    init = text.split(f"void init_{stem}() {{\n", 1)[1].split("\n}\n}", 1)[0]
    body = text.split(f"void {stem}(double *Y, double *X) {{\n", 1)[1]
    body = body.split("\n}\n}", 1)[0]
    body = body.replace("i1 <= 71", "i1 < nb")
    body = body.replace("static thread_local double T1[48]", "double T1[48]")
    body = body.replace("(38 * i1)", "0")
    if kind == "prdftbat":
        # The vendored forward kernel folds diag(1,sqrt(2),...,sqrt(2)).
        # Replace its real diagonal by one, its imaginary diagonal by zero.
        body = body.replace("1.4142135623730951", "1.0")
        arrays = re.findall(r"\(const double\[\]\)\{([^}]+)\}", body)
        if not arrays or any(
            [float(x) for x in array.split(",")] != [1.0, 0.0] * 19 for array in arrays
        ):
            message = "Unexpected forward output diagonal"
            raise ValueError(message)
        body = re.sub(r"\(const double\[\]\)\{[^}]+\}", "unit_diagonal", body)
    pointer = "X" if kind == "iprdftbat" else "Y"
    body = remap_dereferences(body, pointer)
    # Offset only the packed pointer; real arrays retain [batch * 36 + k].
    body = body.replace(
        "for (int i1 = 0; i1 < nb; i1++) {",
        "for (int i1 = 0; i1 < nb; i1++) {\n"
        + f"    double *{pointer} = {'input' if pointer == 'X' else 'output'} + 2 * i1;",
    )
    if kind == "prdftbat":
        body = (
            "  double *X = input;\n  static constexpr double unit_diagonal[38] = {\n    "
            + ", ".join(["1.0", "0.0"] * 19)
            + "};\n"
            + body
        )
    else:
        body = "  double *Y = output;\n" + body
    stride = "AVec_APar" if kind == "iprdftbat" else "APar_AVec"
    prefix = f"fftx_{kind}_36_mixed"
    output = """/*
 * Derived from vendored SPIRAL 8.5.3 code by codegen/generate_mixed_stride.py.
 * Copyright (c) 2018-2025, Carnegie Mellon University. All rights reserved.
 * See LICENSE file for information.
 */
#include <include/omega64.h>

namespace {
"""
    output += "\n".join(f"static double {table};" for table in tables) + "\n\n"
    output += f"void Init() {{\n  static const bool initialized = []() {{\n{init}\n    return true;\n  }}();\n  (void)initialized;\n}}\n\n"
    output += "// Raw, unnormalized 36-point real DFT; complex bins use [n * nb + b].\n"
    output += "// Input and output must be disjoint; call init before run.\n"
    output += f'template <int nb>\nvoid Transform(double *output, double *input) {{\n{body}\n}}\n}}  // namespace\n\nextern "C" {{\n'
    names = []
    for batch in BATCHES:
        name = f"fftx_{kind}_36_bat_{batch}_{stride}_CPU"
        names.append(name)
        output += f"void init_{name}() {{ Init(); }}\n"
        output += f"void destroy_{name}() {{}}\n"
        output += f"void {name}(double *output, double *input) {{\n  Transform<{batch}>(output, input);\n}}\n"
    output += "}\n"
    (directory / f"{prefix}_CPU.cpp").write_text(
        format_cpp(output, formatter), encoding="ascii"
    )

    declarations = directory / f"fftx_{kind}_cpu_decls.h"
    text = strip_registration(declarations.read_text())
    externs = (
        'extern "C" {\n'
        + "".join(
            f"void init_{name}();\nvoid destroy_{name}();\n"
            f"void {name}(double *output, double *input);\n"
            for name in names
        )
        + "}\n"
    )
    text = text.replace(
        f"static transformTuple_t fftx_{kind}_CPU_Tuples[] = {{\n",
        marked(externs) + f"static transformTuple_t fftx_{kind}_CPU_Tuples[] = {{\n",
        1,
    )
    tuples = "".join(
        f"    {{init_{name}, destroy_{name}, {name}}},\n" for name in names
    )
    text = text.replace(
        "    {NULL, NULL, NULL}};", marked(tuples) + "    {NULL, NULL, NULL}};", 1
    )
    read, write = (1, 0) if kind == "iprdftbat" else (0, 1)
    sizes = "".join(f"    {{36, {batch}, {read}, {write}}},\n" for batch in BATCHES)
    text = re.sub(
        r"[ \n]*\{0, 0, 0, 0}};",
        lambda _match: "\n" + marked(sizes) + "    {0, 0, 0, 0}};",
        text,
        count=1,
    )
    declarations.write_text(format_cpp(text, formatter), encoding="ascii")

    metadata = directory / f"fftx_{kind}_cpu_metadata.cpp"
    text = metadata.read_text()
    # The stock array ends with a distinctive closing line. Keep its bytes and
    # append the derived entries in a separate adjacent raw string literal.
    text = strip_registration(text)
    entries = []
    for batch, name in zip(BATCHES, names, strict=True):
        direction = "Inverse" if kind == "iprdftbat" else "Forward"
        read_stride, write_stride = stride.split("_", maxsplit=1)
        entries.append(f'''    {{ "Dimensions": [36], "BatchSize": {batch},
      "Direction": "{direction}", "Names": {{
        "Destroy": "destroy_{name}", "Exec": "{name}", "Init": "init_{name}" }},
      "Platform": "CPU", "Precision": "Double",
      "ReadStride": "{read_stride}", "WriteStride": "{write_stride}", "TransformType": "PRDFTBAT" }}''')
    anchor = "    }    ]\\\n"
    # Restore the original anchor when regenerating an already modified file.
    text = text.replace('    }\\\n"\n    "    ]\\\n', anchor)
    if text.count(anchor) != 1:
        message = "Unexpected metadata array terminator"
        raise ValueError(message)
    addition = marked('    R"mixed(,\n' + ",\n".join(entries) + ')mixed"\n')
    text = text.replace(anchor, '    }\\\n"\n' + addition + '    "    ]\\\n')
    metadata.write_text(format_cpp(text, formatter), encoding="ascii")


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "--clang-format", default="clang-format", help="clang-format 20.1.0 executable"
)
args = parser.parse_args()
version = subprocess.run(
    [args.clang_format, "--version"], capture_output=True, text=True, check=True
).stdout.strip()
if version != "clang-format version 20.1.0":
    message = f"Expected clang-format 20.1.0, got {version}"
    raise ValueError(message)
for transform_kind in SOURCE_HASHES:
    generate(transform_kind, args.clang_format)
