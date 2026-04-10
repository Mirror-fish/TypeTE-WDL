#!/usr/bin/env bash
#
# parse_xTea_vcf.sh
#
# Converts an xTea-format or MELT-format VCF into TypeTE input format.
# Auto-detects which format is present by checking for the MEINFO field.
#
# Usage:
#   ./parse_xTea_vcf.sh input.vcf(.gz) output_name output_dir
#
# Output (space-separated, written to $output_dir/$output_name.input):
#   variant_ID CHR POS TE_name polarity TSD_sequence
#
# Example:
#   chr1_5874228 chr1 5874228 AluUndef + AAAGAAAATTAGG

set -euo pipefail

# ── Argument validation ──────────────────────────────────────────────────────

if [[ $# -ne 3 ]]; then
    echo "Usage: $0 input.vcf(.gz) output_name output_dir" >&2
    exit 1
fi

INPUT_VCF="$1"
OUTPUT_NAME="$2"
OUTPUT_DIR="$3"

if [[ ! -f "$INPUT_VCF" ]]; then
    echo "Error: input file '$INPUT_VCF' does not exist." >&2
    exit 1
fi

mkdir -p "$OUTPUT_DIR"

OUTPUT_FILE="${OUTPUT_DIR}/${OUTPUT_NAME}.input"

# ── Helper: read VCF regardless of gzip ──────────────────────────────────────

read_vcf() {
    if [[ "$INPUT_VCF" == *.gz ]]; then
        zcat "$INPUT_VCF"
    else
        cat "$INPUT_VCF"
    fi
}

# ── Auto-detect format ───────────────────────────────────────────────────────
# If any data line's INFO column contains "MEINFO=", treat the whole file as
# MELT format; otherwise treat it as xTea format.

if read_vcf | grep -v '^#' | grep -q 'MEINFO='; then
    VCF_FORMAT="MELT"
else
    VCF_FORMAT="xTea"
fi

echo "Detected VCF format: ${VCF_FORMAT}" >&2

# ── Parse VCF ────────────────────────────────────────────────────────────────

read_vcf | awk -v fmt="$VCF_FORMAT" '
# extract_field: pull the value for a KEY=VALUE pair from a ;-delimited INFO string
function extract_field(info, key,    n, i, parts, val) {
    n = split(info, parts, ";")
    for (i = 1; i <= n; i++) {
        if (index(parts[i], key "=") == 1) {
            val = substr(parts[i], length(key) + 2)
            return val
        }
    }
    return ""
}

BEGIN { OFS = " " }

# Skip header lines
/^#/ { next }

{
    chr = $1
    pos = $2
    info = $8

    variant_id = chr "_" pos

    # ── Extract TSD ──────────────────────────────────────────────────
    tsd = extract_field(info, "TSD")
    # Strip leading +/- prefix (xTea style)
    sub(/^[+-]/, "", tsd)
    # Treat "null" as empty
    if (tsd == "null") tsd = ""

    if (fmt == "MELT") {
        # ── MELT format ─────────────────────────────────────────────
        # MEINFO=AluYa5,4,281,+
        meinfo = extract_field(info, "MEINFO")
        te_name = ""
        polarity = ""
        if (meinfo != "") {
            n = split(meinfo, parts, ",")
            if (n >= 1) te_name  = parts[1]
            if (n >= 4) polarity = parts[4]
        }
        if (te_name == "") {
            print "Warning: missing MEINFO for " variant_id > "/dev/stderr"
            next
        }
    } else {
        # ── xTea format ─────────────────────────────────────────────
        te_name = "AluUndef"

        # Polarity from STRAND field
        polarity = extract_field(info, "STRAND")
    }

    # Default polarity to "+" if missing
    if (polarity == "") polarity = "+"

    print variant_id, chr, pos, te_name, polarity, tsd
}
' > "$OUTPUT_FILE"

NUM_LINES=$(wc -l < "$OUTPUT_FILE")
echo "Wrote ${NUM_LINES} variant(s) to ${OUTPUT_FILE}" >&2
