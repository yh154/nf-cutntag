#!/usr/bin/env bash
# Append DE plot PDFs to the process run's PDF.
#   append_plots.sh <out.pdf> <existing.pdf or ""> <de_<name>.pdf>...
# Each DE PDF starts with a title page "CUT&Tag differential binding: <name>". The existing PDF may already hold
# DE parts from earlier runs (other contrasts files): those are found by their title pages and kept, except the
# ones re-made now, which are replaced. Result: process pages, then all DE parts sorted by name.
set -euo pipefail
out=$1; existing=$2; shift 2
title='CUT&Tag differential binding: '
work=$(mktemp -d append_plots.XXXXXX)

# new parts: name <TAB> new <TAB> file
for f in "$@"; do
    name=$(basename "$f" .pdf); name=${name#de_}
    printf '%s\tnew\t%s\n' "$name" "$f"
done > "$work/parts.tsv"

pages=()   # process pages of the existing PDF
if [ -n "$existing" ]; then
    n=$(pdfinfo "$existing" | awk '/^Pages:/ {print $2}')
    pdfseparate "$existing" "$work/page_%d.pdf"
    # page <TAB> name, for every DE title page (pages are separated by form feeds)
    pdftotext "$existing" - | awk -v t="$title" 'BEGIN { RS = "\f" } {
        k = split($0, line, "\n")
        for (i = 1; i <= k; i++) { s = line[i]; sub(/^[ \t]+/, "", s); sub(/[ \t\r]+$/, "", s)
            if (index(s, t) == 1) { print NR "\t" substr(s, length(t) + 1); break } }
    }' > "$work/starts.tsv"
    first=$(awk 'NR == 1 {print $1}' "$work/starts.tsv")
    last_process=$(( ${first:-$((n + 1))} - 1 ))
    if [ "$last_process" -gt 0 ]; then
        for i in $(seq 1 "$last_process"); do pages+=("$work/page_$i.pdf"); done
    fi
    # old parts: name <TAB> old <TAB> first-last page; dropped if this run re-makes them
    cut -f1 "$work/parts.tsv" > "$work/new_names.txt"
    awk -F '\t' -v n="$n" 'NR > 1 { print name "\t" start "-" ($1 - 1) } { start = $1; name = $2 } END { if (NR) print name "\t" start "-" n }' "$work/starts.tsv" |
    while IFS=$'\t' read -r name range; do
        if ! grep -qxF -- "$name" "$work/new_names.txt"; then
            printf '%s\told\t%s\n' "$name" "$range"
            echo "keeping DE plots of '$name' from the earlier PDF (pages $range)" >&2
        fi
    done > "$work/old.tsv"
    cat "$work/old.tsv" >> "$work/parts.tsv"
fi

while IFS=$'\t' read -r name kind spec; do
    if [ "$kind" = new ]; then
        pages+=("$spec")
    else
        for i in $(seq "${spec%-*}" "${spec#*-}"); do pages+=("$work/page_$i.pdf"); done
    fi
done < <(sort -t $'\t' -k1,1 "$work/parts.tsv")

if [ ${#pages[@]} -eq 1 ]; then
    cp "${pages[0]}" "$out"
else
    pdfunite "${pages[@]}" "$out"
fi
rm -rf "$work"
