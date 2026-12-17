"""Checks the C++ listings of the API chapters against include/astdyn:
every constant with its value, and every function, type or member name.
usage: python api_listings.py <repo astdyn dir> <chapter.tex>..."""
import pathlib
import re
import sys

root = pathlib.Path(sys.argv[1])
headers = "\n".join(p.read_text(errors="ignore")
                    for p in (root / "include").rglob("*.h*"))
headers += "\n".join(p.read_text(errors="ignore")
                     for p in (root / "src").rglob("*.h*"))
words = set(re.findall(r"[A-Za-z_]\w*", headers))
KEYWORDS = set("""auto const constexpr double int bool void return namespace
struct class public private std size_t vector string if for while else
template typename static inline virtual override nullptr true false using
enum explicit operator new delete this main argc argv char float long
unsigned shared_ptr unique_ptr make_shared make_unique optional cout cerr
endl include define pragma once noexcept nodiscard final default""".split())


def constants(text):
    for name, value in re.findall(
            r"constexpr\s+double\s+(\w+)\s*=\s*([-+0-9.eE]+)\s*;", text):
        found = re.search(r"\b" + name + r"\s*=\s*([-+0-9.eE]+)", headers)
        if not found:
            print(f"  constant {name}: not in headers")
        elif float(found.group(1)) != float(value):
            print(f"  constant {name}: manual {value}, header {found.group(1)}")


for chapter in sys.argv[2:]:
    tex = pathlib.Path(chapter).read_text()
    listings = re.findall(
        r"\\begin\{lstlisting\}\[language=C\+\+[^\]]*\](.*?)\\end\{lstlisting\}",
        tex, re.S)
    print(f"{chapter}: {len(listings)} C++ listings")
    for number, code in enumerate(listings, 1):
        code_only = re.sub(r"//.*|/\*.*?\*/|\"[^\"]*\"", "", code, flags=re.S)
        constants(code_only)
        unknown = sorted({w for w in re.findall(r"[A-Za-z_]\w*", code_only)
                          if w not in words and w not in KEYWORDS
                          and len(w) > 2})
        if unknown:
            print(f"  listing {number}: names not in headers: {unknown}")
