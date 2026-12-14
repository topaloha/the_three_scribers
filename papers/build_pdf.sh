#!/bin/bash
# Build PDFs of the preprints with pandoc + xelatex (DejaVu fonts). Usage: papers/build_pdf.sh [name ...]
cd "$(dirname "$0")"
names=("$@"); [ ${#names[@]} -eq 0 ] && names=(rational_flows_preprint_v2 quadrilateral_level14_preprint_v2 periods_level14_preprint_v1 flavour_dictionary_registry_preprint_v1)
for f in "${names[@]}"; do
  pandoc "$f.md" -o "pdf/$f.pdf" --pdf-engine=xelatex -H pdf/header.tex -V geometry:margin=2.4cm -V fontsize=10pt -V colorlinks=true \
    && echo "built pdf/$f.pdf"
done
