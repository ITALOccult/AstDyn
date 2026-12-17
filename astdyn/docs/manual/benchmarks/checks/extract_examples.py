"""Writes the example programs of Chapter 21 to examples/<name>.cpp.
usage: python extract_examples.py ../../en/21_examples.tex"""
import re
import sys

text = open(sys.argv[1]).read()
pattern = (r"\\begin\{lstlisting\}\[[^\]]*caption=\{(example\d)\\_([a-z_\\]+)"
           r"\.cpp\}[^\]]*\]\n(.*?)\\end\{lstlisting\}")
for match in re.finditer(pattern, text, re.S):
    name = match.group(1) + "_" + match.group(2).replace("\\_", "_") + ".cpp"
    with open("examples/" + name, "w") as out:
        out.write(match.group(3))
    print(name)
