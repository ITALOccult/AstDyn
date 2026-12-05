#!/bin/bash
cd /Users/michelebigi/Development/ASTDYN/IOccultLibrary
L=$PWD/astdyn/docs/qc/2026-12-05/log/giro3
B=$1
SDK=$(xcrun --show-sdk-path)
start=$(date +%s)
git diff --name-only c850b7d HEAD -- astdyn/src astdyn/tests | grep '\.cpp$' | grep -v bindings | while read -r f; do
  /opt/homebrew/opt/llvm/bin/clang-tidy -p "$B" --extra-arg=-isysroot"$SDK" --extra-arg=-isystem/usr/local/include "$f" 2>/dev/null
done > "$L/clang_tidy_file_toccati.log"
echo "durata $(( $(date +%s)-start )) s"
grep -E "warning:|error:" "$L/clang_tidy_file_toccati.log" | grep IOccultLibrary/astdyn | sort -u > "$L/clang_tidy_unici.txt"
wc -l < "$L/clang_tidy_unici.txt"
grep -oE "\[[a-z.-]+(,[a-z.-]+)*\]$" "$L/clang_tidy_unici.txt" | sort | uniq -c | sort -rn | head -25
grep -c "error:" "$L/clang_tidy_unici.txt"
