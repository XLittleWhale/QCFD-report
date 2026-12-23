#!/bin/sh
# Build the report, the slides, or both. Keep TeX auxiliaries out of the source folders.
set -eu
root=$(cd "$(dirname "$0")/.." && pwd)
build_document() (
    folder=$1
    name=$2
    cd "$root/$folder"
    out="$root/temp/build/$folder"
    mkdir -p "$out"
    if command -v xelatex >/dev/null 2>&1; then
        compile_tex() {
            xelatex -interaction=nonstopmode -halt-on-error -output-directory="$out" "$name.tex"
        }
        compile_tex
        if [ "$folder" = article ]; then
            (cd "$out" && BIBINPUTS="$root/$folder:" bibtex "$name")
            compile_tex
        fi
        compile_tex
    elif command -v tectonic >/dev/null 2>&1; then
        tectonic --keep-logs --outdir "$out" "$name.tex"
    else
        echo "Install XeLaTeX with BibTeX or Tectonic to build the documents." >&2
        exit 1
    fi
    cp "$out/$name.pdf" "$name.pdf"
)
case "${1:-all}" in
    article|report) build_document article main ;;
    slides) build_document slides slides ;;
    all) build_document article main; build_document slides slides ;;
    *) echo "Usage: sh code/build_documents.sh [article|slides|all]" >&2; exit 2 ;;
esac
