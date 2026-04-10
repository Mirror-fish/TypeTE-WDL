#!/usr/bin/env bash
#######################################################
# extract_reads.sh
# Replaces: 03_processbam_forreadextract_v15.0.pl
#
# Extracts reads from BAM/CRAM files for TE insertion
# analysis. Uses only samtools (no PICARD, bamUtil,
# seqtk, or Bio::DB::Fasta dependencies).
#######################################################
set -euo pipefail

readonly VERSION="1.0"
readonly SCRIPT_NAME="$(basename "$0")"

###############################################################################
# Usage / help
###############################################################################
usage() {
    cat <<EOF
Usage: $SCRIPT_NAME \\
    --genome <reference_genome.fa> \\
    --bam-table <sample_to_bam_table.txt> \\
    --input-file <split_file_with_coordinates> \\
    --bam-path <path_to_bam_files> \\
    --output-path <output_directory> \\
    [--window-size <int, default 250>]

Mandatory arguments:
    --genome        Path to reference genome FASTA (indexed with samtools faidx)
    --bam-table     Tab/space-delimited file: col1=individual col2=BAM/CRAM filename
    --input-file    Split file with coordinates (individual locus_id chr pos te_name polarity tsd)
    --bam-path      Directory containing BAM/CRAM files
    --output-path   Root output directory

Optional arguments:
    --window-size   Window around breakpoint position (default: 250)
    -h, --help      Show this help message
EOF
    exit "${1:-0}"
}

###############################################################################
# Parse arguments
###############################################################################
GENOME=""
BAM_TABLE=""
INPUT_FILE=""
BAM_PATH=""
OUTPUT_PATH=""
WINDOW_SIZE=250

while [[ $# -gt 0 ]]; do
    case "$1" in
        --genome)       GENOME="$2";       shift 2 ;;
        --bam-table)    BAM_TABLE="$2";    shift 2 ;;
        --input-file)   INPUT_FILE="$2";   shift 2 ;;
        --bam-path)     BAM_PATH="$2";     shift 2 ;;
        --output-path)  OUTPUT_PATH="$2";  shift 2 ;;
        --window-size)  WINDOW_SIZE="$2";  shift 2 ;;
        -h|--help)      usage 0 ;;
        *)
            echo "ERROR: Unknown option: $1" >&2
            usage 1
            ;;
    esac
done

# Validate mandatory arguments
for var_name in GENOME BAM_TABLE INPUT_FILE BAM_PATH OUTPUT_PATH; do
    if [[ -z "${!var_name}" ]]; then
        echo "ERROR: --$(echo "$var_name" | tr '_' '-' | tr '[:upper:]' '[:lower:]') is required." >&2
        usage 1
    fi
done

# Validate files exist
for fpath in "$GENOME" "$BAM_TABLE" "$INPUT_FILE"; do
    if [[ ! -f "$fpath" ]]; then
        echo "ERROR: File not found: $fpath" >&2
        exit 1
    fi
done

if [[ ! -d "$BAM_PATH" ]]; then
    echo "ERROR: BAM directory not found: $BAM_PATH" >&2
    exit 1
fi

# Ensure genome is indexed for samtools faidx
if [[ ! -f "${GENOME}.fai" ]]; then
    echo "INFO: Indexing genome with samtools faidx..." >&2
    samtools faidx "$GENOME"
fi

###############################################################################
# Global associative arrays
###############################################################################
declare -A BAM_ID_MAP          # individual -> BAM/CRAM filename
declare -A DISCORDANT_READS    # per-individual accumulated discordant read names (newline-separated)

###############################################################################
# Helper: build samtools view options for CRAM support
###############################################################################
samtools_ref_opts() {
    # Returns "-T $GENOME" if the input file is CRAM, empty otherwise
    local bamfile="$1"
    case "$bamfile" in
        *.cram|*.CRAM) echo "-T $GENOME" ;;
        *)             echo "" ;;
    esac
}

###############################################################################
# Load BAM table into associative array
###############################################################################
load_bam_table() {
    while IFS=$' \t' read -r name bamid rest; do
        [[ -z "$name" || "$name" == \#* ]] && continue
        BAM_ID_MAP["$name"]="$bamid"
    done < "$BAM_TABLE"
    if [[ ${#BAM_ID_MAP[@]} -eq 0 ]]; then
        echo "ERROR: No entries loaded from BAM table: $BAM_TABLE" >&2
        exit 1
    fi
    echo "INFO: Loaded ${#BAM_ID_MAP[@]} entries from BAM table." >&2
}

###############################################################################
# Look up BAM ID for an individual; exits on failure
###############################################################################
get_bam_id() {
    local individual="$1"
    if [[ -z "${BAM_ID_MAP[$individual]+x}" ]]; then
        echo "ERROR: No BAM ID found for individual: $individual" >&2
        exit 1
    fi
    echo "${BAM_ID_MAP[$individual]}"
}

###############################################################################
# Extract discordant mate read IDs from a FASTA file.
# For each read header like >READNAME/1, output READNAME/2 (the mate).
# For headers without /1 or /2, output READNAME/0.
###############################################################################
extract_mate_ids() {
    local fasta_file="$1"
    if [[ ! -s "$fasta_file" ]]; then
        return
    fi
    awk '/^>/ {
        header = substr($1, 2)  # remove leading >
        n = split(header, parts, "/")
        if (n >= 2 && (parts[n] == "1" || parts[n] == "2")) {
            # rebuild base name (in case "/" appears in name)
            base = parts[1]
            for (i = 2; i < n; i++) base = base "/" parts[i]
            if (parts[n] == "1") print base "/2"
            else                 print base "/1"
        } else {
            print header "/0"
        }
    }' "$fasta_file"
}

###############################################################################
# Collect discordant read base names (strip /1 or /2) per individual
###############################################################################
collect_reads_for_individual() {
    local individual="$1"
    local mate_id_file="$2"  # file with mate IDs (READNAME/1, READNAME/2, ...)
    if [[ ! -s "$mate_id_file" ]]; then
        return
    fi
    # Strip the trailing /0, /1, /2 to get base read name
    local new_reads
    new_reads=$(sed 's|/[012]$||' "$mate_id_file" | sort -u)
    if [[ -n "${DISCORDANT_READS[$individual]+x}" ]]; then
        # Merge and deduplicate
        DISCORDANT_READS["$individual"]=$(printf '%s\n%s' "${DISCORDANT_READS[$individual]}" "$new_reads" | sort -u)
    else
        DISCORDANT_READS["$individual"]="$new_reads"
    fi
}

###############################################################################
# Split a discordant-mate FASTA into .r1, .r2 files based on read pair suffix
# Also produces a D.Up.fasta merging unpaired discordant mates with existing Up
###############################################################################
split_dismate_to_pairs() {
    local epath="$1"           # ExtractedReads path for this locus
    local dmatefile="$2"       # discordant mate fasta filename
    local uniqueid="$3"
    local genomeloc="$4"

    local dmpath="${epath}/${dmatefile}"
    local r1_mapped="${epath}/${uniqueid}.onlymappedreadIDs.namesorted.R1.fasta"
    local r2_mapped="${epath}/${uniqueid}.onlymappedreadIDs.namesorted.R2.fasta"
    local up_mapped="${epath}/${uniqueid}.onlymappedreadIDs.namesorted.Up.fasta"

    # Use awk to do the full split logic in one pass:
    # 1) Load mapped R1/R2 read base names to skip duplicates
    # 2) Split discordant mates into r1/r2
    # 3) Check unpaired reads against discordant lists, re-pair if possible
    # 4) Output remaining unpaired discordant reads to Up

    local outR1="${epath}/${dmatefile}.r1"
    local outR2="${epath}/${dmatefile}.r2"
    local outDUp="${epath}/${uniqueid}.onlymappedreadIDs.namesorted.D.Up.fasta"

    python3 - "$r1_mapped" "$r2_mapped" "$dmpath" "$up_mapped" "$outR1" "$outR2" "$outDUp" <<'PYEOF'
import sys, re
from collections import OrderedDict

def read_fasta(path):
    """Yield (header, sequence) tuples from a FASTA file."""
    seqs = []
    try:
        with open(path) as f:
            hdr = None
            seq_parts = []
            for line in f:
                line = line.rstrip('\n')
                if line.startswith('>'):
                    if hdr is not None:
                        seqs.append((hdr, ''.join(seq_parts)))
                    hdr = line[1:].split()[0]
                    seq_parts = []
                else:
                    seq_parts.append(line)
            if hdr is not None:
                seqs.append((hdr, ''.join(seq_parts)))
    except FileNotFoundError:
        pass
    return seqs

def write_fasta(path, entries):
    """Write sorted (header, seq) entries to FASTA."""
    entries.sort(key=lambda x: x[0])
    with open(path, 'w') as f:
        for hdr, seq in entries:
            f.write(f'>{hdr}\n{seq}\n')

def parse_pair(header):
    """Return (base, pair_num_str) or (header, None)."""
    m = re.match(r'^(.+)/([12])$', header)
    if m:
        return m.group(1), m.group(2)
    return header, None

r1_mapped_file, r2_mapped_file, dm_file, up_file, out_r1, out_r2, out_dup = sys.argv[1:8]

# Load mapped R1 and R2 base names
listR1 = set()
listR2 = set()
for rec in read_fasta(r1_mapped_file):
    base, pair = parse_pair(rec[0])
    if pair == '1': listR1.add(base)
    elif pair == '2': listR2.add(base)
for rec in read_fasta(r2_mapped_file):
    base, pair = parse_pair(rec[0])
    if pair == '1': listR1.add(base)
    elif pair == '2': listR2.add(base)

# Process discordant mate file: split into R1/R2, skip if already in mapped
dmlistR1 = {}  # base -> True (seen once)
dmlistR2 = {}
seqR1 = []
seqR2 = []
dup = set()

for hdr, seq in read_fasta(dm_file):
    base, pair = parse_pair(hdr)
    if pair == '1':
        if base in listR1:
            continue
        if base in dmlistR1:
            del dmlistR1[base]
            dup.add(base)
            continue
        dmlistR1[base] = True
        seqR1.append((hdr, seq))
    elif pair == '2':
        if base in listR2:
            continue
        if base in dmlistR2:
            del dmlistR2[base]
            dup.add(base)
            continue
        dmlistR2[base] = True
        seqR2.append((hdr, seq))

# Process unpaired mapped reads
seqUp = []
for hdr, seq in read_fasta(up_file):
    base, pair = parse_pair(hdr)
    if base is None:
        base = hdr
    base_clean = base  # no /N suffix for unpaired
    if base_clean in dup:
        seqUp.append((hdr, seq))
        continue
    if base_clean in dmlistR1:
        del dmlistR1[base_clean]
        seqR2.append((base_clean + '/2', seq))
    elif base_clean in dmlistR2:
        del dmlistR2[base_clean]
        seqR1.append((base_clean + '/1', seq))
    else:
        seqUp.append((hdr, seq))

# Move unmatched R1 discordant reads to Up
new_r1 = []
for hdr, seq in seqR1:
    base, pair = parse_pair(hdr)
    if base in dmlistR1:
        seqUp.append((base, seq))
    elif base in dup:
        seqUp.append((base, seq))
    else:
        new_r1.append((hdr, seq))
seqR1 = new_r1

# Move unmatched R2 discordant reads to Up
new_r2 = []
for hdr, seq in seqR2:
    base, pair = parse_pair(hdr)
    if base in dmlistR2:
        seqUp.append((base, seq))
    elif base in dup:
        seqUp.append((base, seq))
    else:
        new_r2.append((hdr, seq))
seqR2 = new_r2

write_fasta(out_r1, seqR1)
write_fasta(out_r2, seqR2)
write_fasta(out_dup, seqUp)
PYEOF
}

###############################################################################
# PASS 1: Extract region BAMs, discordant reads, collect mate IDs
###############################################################################
pass1() {
    echo "INFO: Starting Pass 1 - extracting region BAMs and discordant reads..." >&2

    local input_basename
    input_basename="$(basename "$INPUT_FILE")"

    while IFS=$' \t' read -r individual locus_id chr pos te_name polarity tsd rest; do
        [[ -z "$individual" || "$individual" == \#* ]] && continue

        local bamid
        bamid=$(get_bam_id "$individual")
        local bam_full="${BAM_PATH}/${bamid}"
        local ref_opts
        ref_opts=$(samtools_ref_opts "$bam_full")

        local start=$((pos - WINDOW_SIZE))
        local end=$((pos + WINDOW_SIZE))
        # Ensure start is not negative
        [[ $start -lt 0 ]] && start=0
        local genomeloc="${chr}:${start}-${end}"
        local uniqueid="${individual}.${genomeloc}"

        echo "INFO: Pass1 processing ${uniqueid}..." >&2

        # --- Extract region BAM for IGV ---
        local igv_dir="${OUTPUT_PATH}/IGV/${genomeloc}"
        mkdir -p "$igv_dir"

        samtools view -b $ref_opts -o "${igv_dir}/${uniqueid}.bam" "$bam_full" "$genomeloc"
        samtools index -b "${igv_dir}/${uniqueid}.bam"

        # --- Extract discordant reads (flag -F 3854) ---
        local dis_dir="${OUTPUT_PATH}/Discordantreads/${individual}"
        mkdir -p "$dis_dir"

        local disc_bam="${dis_dir}/${uniqueid}.discordantF3854.outfile.bam"
        samtools view -b -F 3854 $ref_opts "$bam_full" "$genomeloc" > "$disc_bam"

        # Convert discordant BAM to FASTA (replaces bam2fq | seqtk seq -A -q20)
        local disc_fasta="${dis_dir}/${uniqueid}.dismapped.reads.fasta"
        samtools fasta $ref_opts "$disc_bam" > "$disc_fasta"

        # --- Identify discordant read mate IDs ---
        local mate_list_dir="${OUTPUT_PATH}/Discordantreads/${input_basename}/dismateIDLists"
        mkdir -p "$mate_list_dir"

        local mate_file="${mate_list_dir}/${uniqueid}.discordantmatesreadIDlist.txt"
        extract_mate_ids "$disc_fasta" | sort -u > "$mate_file"

        # --- Collect reads per individual for later extraction ---
        collect_reads_for_individual "$individual" "$mate_file"

    done < "$INPUT_FILE"
}

###############################################################################
# Between passes: write per-individual read ID files and extract from BAM
###############################################################################
extract_discordant_mates_from_bam() {
    echo "INFO: Extracting discordant mate reads from BAMs..." >&2

    local input_basename
    input_basename="$(basename "$INPUT_FILE")"

    local allreads_dir="${OUTPUT_PATH}/Allreadsforbam/${input_basename}"
    mkdir -p "$allreads_dir"

    local dismate_dir="${OUTPUT_PATH}/Discordantreads/${input_basename}/discordantmatesonly"
    mkdir -p "$dismate_dir"

    local mate_list_dir="${OUTPUT_PATH}/Discordantreads/${input_basename}/dismateIDLists"

    # Write per-individual read ID files
    for individual in "${!DISCORDANT_READS[@]}"; do
        local id_file="${allreads_dir}/${individual}.allreadIDs.txt"
        echo "${DISCORDANT_READS[$individual]}" > "$id_file"
    done

    # Extract reads using samtools view -N (replaces PICARD FilterSamReads)
    for individual in "${!DISCORDANT_READS[@]}"; do
        local bamid
        bamid=$(get_bam_id "$individual")
        local bam_full="${BAM_PATH}/${bamid}"
        local ref_opts
        ref_opts=$(samtools_ref_opts "$bam_full")

        local id_file="${allreads_dir}/${individual}.allreadIDs.txt"
        local out_bam="${allreads_dir}/${individual}.allreadIDs.bam"
        local out_fasta="${allreads_dir}/${individual}.allreadIDs.fasta"

        if [[ ! -f "$out_bam" && -s "$id_file" ]]; then
            samtools view -b -N "$id_file" $ref_opts "$bam_full" -o "$out_bam"
            # Convert to FASTA (replaces bam2fq | seqtk)
            samtools fasta $ref_opts "$out_bam" > "$out_fasta"
        fi
    done

    # Extract per-locus discordant mate sequences
    if [[ -d "$mate_list_dir" ]]; then
        for mate_file in "$mate_list_dir"/*.discordantmatesreadIDlist.txt; do
            [[ -f "$mate_file" ]] || continue
            local mate_basename
            mate_basename="$(basename "$mate_file")"
            # Derive individual name (first field before '.')
            local indi_name="${mate_basename%%.*}"

            local all_fasta="${allreads_dir}/${indi_name}.allreadIDs.fasta"
            local out_fasta="${dismate_dir}/${mate_basename}.fasta"

            if [[ -f "$all_fasta" && -s "$mate_file" ]]; then
                # Filter: keep only reads whose header matches a mate ID
                # Load mate IDs, strip /0 /1 /2 trailing for bare-name matching
                awk 'NR==FNR { ids[$1]=1; next }
                     /^>/ {
                         name = substr($1, 2)
                         keep = (name in ids) ? 1 : 0
                     }
                     keep { print }
                ' "$mate_file" "$all_fasta" > "$out_fasta"
            else
                # Create empty file if no input
                : > "$out_fasta"
            fi
        done
    fi
}

###############################################################################
# PASS 2: Extract mapped reads, split into R1/R2/Up, merge discordant,
#         copy to orientTE, extract genomic sequences
###############################################################################
pass2() {
    echo "INFO: Starting Pass 2 - extracting mapped reads and building output..." >&2

    local input_basename
    input_basename="$(basename "$INPUT_FILE")"

    while IFS=$' \t' read -r individual locus_id chr pos te_name polarity tsd rest; do
        [[ -z "$individual" || "$individual" == \#* ]] && continue

        local bamid
        bamid=$(get_bam_id "$individual")
        local bam_full="${BAM_PATH}/${bamid}"
        local ref_opts
        ref_opts=$(samtools_ref_opts "$bam_full")

        local start=$((pos - WINDOW_SIZE))
        local end=$((pos + WINDOW_SIZE))
        [[ $start -lt 0 ]] && start=0
        local genomeloc="${chr}:${start}-${end}"
        local uniqueid="${individual}.${genomeloc}"

        echo "INFO: Pass2 processing ${uniqueid}..." >&2

        local epath="${OUTPUT_PATH}/ExtractedReads/${genomeloc}"
        mkdir -p "$epath"

        local mapped_fasta="${epath}/${uniqueid}.onlymappedreadIDs.namesorted.R1.fasta"

        # Skip if already processed
        if [[ ! -f "$mapped_fasta" ]]; then
            # Extract mapped reads (-F 4 = skip unmapped)
            local mapped_bam="${epath}/${uniqueid}.onlymappedreadIDs.bam"
            samtools view -b -F 4 $ref_opts "$bam_full" "$genomeloc" > "$mapped_bam"

            # Name-sort for proper paired-end splitting
            local sorted_bam="${epath}/${uniqueid}.onlymappedreadIDs.namesorted.bam"
            samtools sort -n -o "$sorted_bam" "$mapped_bam"

            # Split into R1, R2, unpaired FASTQ (replaces bamUtil + bedtools)
            local r1_fq="${epath}/${uniqueid}.onlymappedreadIDs.namesorted.R1.fastq"
            local r2_fq="${epath}/${uniqueid}.onlymappedreadIDs.namesorted.R2.fastq"
            local up_fq="${epath}/${uniqueid}.onlymappedreadIDs.namesorted.Up.fastq"

            samtools fastq $ref_opts \
                -1 "$r1_fq" -2 "$r2_fq" -s "$up_fq" \
                -0 /dev/null \
                "$sorted_bam"

            # Convert FASTQ to FASTA (replaces seqtk seq -A -q20)
            local r1_fa="${epath}/${uniqueid}.onlymappedreadIDs.namesorted.R1.fasta"
            local r2_fa="${epath}/${uniqueid}.onlymappedreadIDs.namesorted.R2.fasta"
            local up_fa="${epath}/${uniqueid}.onlymappedreadIDs.namesorted.Up.fasta"

            samtools fasta "$r1_fq" > "$r1_fa"
            samtools fasta "$r2_fq" > "$r2_fa"
            samtools fasta "$up_fq" > "$up_fa"

            # Clean up intermediate files
            rm -f "$mapped_bam" "$sorted_bam" "$r1_fq" "$r2_fq" "$up_fq"
        fi

        # --- Handle discordant mate reads ---
        local dismate_dir="${OUTPUT_PATH}/Discordantreads/${input_basename}/discordantmatesonly"
        local dismate_fasta="${dismate_dir}/${uniqueid}.discordantmatesreadIDlist.txt.fasta"
        local dmatefile="${uniqueid}.discordantmatesreadIDlist.txt.fasta"

        if [[ -f "$dismate_fasta" && -s "$dismate_fasta" ]]; then
            # Copy discordant mate reads to ExtractedReads dir
            cp "$dismate_fasta" "${epath}/${dmatefile}"

            # Split discordant mates into R1/R2/Up, dedup against mapped reads
            split_dismate_to_pairs "$epath" "$dmatefile" "$uniqueid" "$genomeloc"

            # Concatenate mapped + discordant reads per pair
            cat "${epath}/${dmatefile}.r1" "${epath}/${uniqueid}.onlymappedreadIDs.namesorted.R1.fasta" \
                > "${epath}/${uniqueid}.allreads.namesorted.D1.R1.fasta"
            cat "${epath}/${dmatefile}.r2" "${epath}/${uniqueid}.onlymappedreadIDs.namesorted.R2.fasta" \
                > "${epath}/${uniqueid}.allreads.namesorted.D2.R2.fasta"
        fi

        # --- Copy to orientTE directory ---
        local orient_dir="${OUTPUT_PATH}/orientTE/${genomeloc}"
        mkdir -p "$orient_dir"

        if [[ -f "${epath}/${uniqueid}.allreads.namesorted.D1.R1.fasta" ]]; then
            cp "${epath}/${uniqueid}.allreads.namesorted.D1.R1.fasta" \
               "${orient_dir}/${uniqueid}.allreads.namesorted.D1.R1.fasta"
        else
            cp "${epath}/${uniqueid}.onlymappedreadIDs.namesorted.R1.fasta" \
               "${orient_dir}/${uniqueid}.allreads.namesorted.R1.fasta"
        fi

        if [[ -f "${epath}/${uniqueid}.allreads.namesorted.D2.R2.fasta" ]]; then
            cp "${epath}/${uniqueid}.allreads.namesorted.D2.R2.fasta" \
               "${orient_dir}/${uniqueid}.allreads.namesorted.D2.R2.fasta"
        else
            cp "${epath}/${uniqueid}.onlymappedreadIDs.namesorted.R2.fasta" \
               "${orient_dir}/${uniqueid}.allreads.namesorted.R2.fasta"
        fi

        if [[ -f "${epath}/${uniqueid}.onlymappedreadIDs.namesorted.D.Up.fasta" ]]; then
            cp "${epath}/${uniqueid}.onlymappedreadIDs.namesorted.D.Up.fasta" \
               "${orient_dir}/${uniqueid}.allreads.namesorted.D.Up.fasta"
        elif [[ -f "${epath}/${uniqueid}.onlymappedreadIDs.namesorted.Up.fasta" ]]; then
            cp "${epath}/${uniqueid}.onlymappedreadIDs.namesorted.Up.fasta" \
               "${orient_dir}/${uniqueid}.allreads.namesorted.Up.fasta"
        fi

        # --- Extract genomic sequence around breakpoint ---
        local genseq_dir="${OUTPUT_PATH}/ExtractGenomicsequences"
        mkdir -p "$genseq_dir"

        local genseq_file="${genseq_dir}/${genomeloc}.extract.seq.fa"
        if [[ ! -f "$genseq_file" ]]; then
            # Use samtools faidx (replaces Bio::DB::Fasta)
            local region_id="${chr}_${start}_${end}"
            local raw_seq
            raw_seq=$(samtools faidx "$GENOME" "${genomeloc}" 2>/dev/null) || true
            if [[ -n "$raw_seq" ]]; then
                # Rewrite header to use underscore-delimited format: chr_start_end
                echo "$raw_seq" | awk -v rid="$region_id" '
                    /^>/ { print ">" rid; next }
                    { print }
                ' > "$genseq_file"
            else
                echo "WARNING: Could not extract genomic sequence for ${genomeloc}" >&2
            fi
        fi

    done < "$INPUT_FILE"
}

###############################################################################
# MAIN
###############################################################################
main() {
    echo "INFO: $SCRIPT_NAME v${VERSION} starting..." >&2
    echo "INFO: Genome:      $GENOME" >&2
    echo "INFO: BAM table:   $BAM_TABLE" >&2
    echo "INFO: Input file:  $INPUT_FILE" >&2
    echo "INFO: BAM path:    $BAM_PATH" >&2
    echo "INFO: Output path: $OUTPUT_PATH" >&2
    echo "INFO: Window size: $WINDOW_SIZE" >&2

    mkdir -p "$OUTPUT_PATH"

    load_bam_table
    pass1
    extract_discordant_mates_from_bam
    pass2

    echo "INFO: $SCRIPT_NAME completed successfully." >&2
}

main
