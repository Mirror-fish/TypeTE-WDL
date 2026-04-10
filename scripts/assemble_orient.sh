#!/usr/bin/env bash
###############################################################################
# assemble_orient.sh  —  replacement for 04_orientTE_extractTE_v5.0_pipeline.pl
#
# Per-locus: concatenate reads, assemble (SPAdes->dipSPAdes->Minia->CAP3),
# BLAST against TE consensus + genomic seq, determine TE orientation,
# find TSDs via k-mer comparison, extract full-length TE sequences.
###############################################################################
set -euo pipefail

VERSION="5.1"

###############################################################################
# Argument parsing
###############################################################################
usage() {
    cat <<EOF
Usage: $(basename "$0") \\
  --read-dir <dir>     Directory with per-locus read subdirectories
  --genome-dir <dir>   Directory with extracted genomic sequences
  --te-dir <dir>       Directory with TE consensus FASTA files
  --te-list <file>     Tab-separated: locus count TE_name
  --spades <dir>       SPAdes bin directory
  --minia <dir>        Minia bin directory
  --cap3 <dir>         CAP3 directory
  --blast <dir>        BLAST+ bin directory
  --cpus <int>         Number of CPUs (default 3)
  --output-path <dir>  Output directory (default: cwd)
EOF
    exit 1
}

READ_DIR=""
GENOME_DIR=""
TE_DIR=""
TE_LIST=""
SPADES_DIR=""
MINIA_DIR=""
CAP3_DIR=""
BLAST_DIR=""
CPUS=3
OUTPUT_PATH="$(pwd)"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --read-dir)    READ_DIR="$2";    shift 2;;
        --genome-dir)  GENOME_DIR="$2";  shift 2;;
        --te-dir)      TE_DIR="$2";      shift 2;;
        --te-list)     TE_LIST="$2";     shift 2;;
        --spades)      SPADES_DIR="$2";  shift 2;;
        --minia)       MINIA_DIR="$2";   shift 2;;
        --cap3)        CAP3_DIR="$2";    shift 2;;
        --blast)       BLAST_DIR="$2";   shift 2;;
        --cpus)        CPUS="$2";        shift 2;;
        --output-path) OUTPUT_PATH="$2"; shift 2;;
        -h|--help)     usage;;
        *) echo "Unknown option: $1"; usage;;
    esac
done

# Validate mandatory args
for var_name in READ_DIR GENOME_DIR TE_DIR TE_LIST SPADES_DIR MINIA_DIR CAP3_DIR BLAST_DIR; do
    eval "val=\$$var_name"
    if [[ -z "$val" ]]; then
        echo "ERROR: --$(echo $var_name | tr '_' '-' | tr 'A-Z' 'a-z') is required."
        usage
    fi
done

# Strip trailing slashes
READ_DIR="${READ_DIR%/}"
GENOME_DIR="${GENOME_DIR%/}"
TE_DIR="${TE_DIR%/}"

# Validate directories / files exist
for d in "$READ_DIR" "$GENOME_DIR" "$TE_DIR"; do
    [[ -d "$d" ]] || { echo "ERROR: directory $d does not exist"; exit 1; }
done
[[ -f "$TE_LIST" ]] || { echo "ERROR: file $TE_LIST does not exist"; exit 1; }

mkdir -p "$OUTPUT_PATH"

ASSEMBLED_DIR="$OUTPUT_PATH/Assembled_TEreads"
if [[ -d "$ASSEMBLED_DIR" ]]; then
    echo "WARNING: $ASSEMBLED_DIR already exists; re-using it."
else
    mkdir -p "$ASSEMBLED_DIR"
fi

PREDICTION_FILE="$OUTPUT_PATH/genomeloc.strand.prediction.${VERSION}.txt"
TE_OUT_BASE="$OUTPUT_PATH/Assembled_TEsequences.${VERSION}.txt"

###############################################################################
# Load TE list into associative array:  locus -> TE_name
###############################################################################
declare -A TE_INFO
while IFS=$'\t' read -r locus _count te_name rest; do
    [[ -z "$locus" ]] && continue
    TE_INFO["$locus"]="$te_name"
done < "$TE_LIST"

###############################################################################
# Helper functions
###############################################################################

# concatenate_files  <output_file>  <file1> [file2 ...]
concatenate_files() {
    local outfile="$1"; shift
    : > "$outfile"
    for f in "$@"; do
        [[ -f "$f" ]] && cat "$f" >> "$outfile"
    done
}

# rename_contigs <input_fasta> <output_fasta> <prefix>
# Prepend locus prefix to contig names (matching Perl regex: >(\w+\d+) -> >prefix.\1)
rename_contigs() {
    local infile="$1" outfile="$2" prefix="$3"
    awk -v pfx="$prefix" '{
        if ($0 ~ /^>/) {
            sub(/^>/, ">" pfx ".")
        }
        print
    }' "$infile" > "$outfile"
}

# try_assemble <locus> <R1> <R2> <Up> <allreads> <outpath>
# Tries assemblers in fallback order: SPAdes -> dipSPAdes -> Minia -> CAP3
# Sets global ASSEMBLED_FASTA on success.
try_assemble() {
    local locus="$1" R1="$2" R2="$3" Up="$4" allreads="$5" outpath="$6"
    ASSEMBLED_FASTA=""

    local spades_out="$outpath/${locus}.allreadsSPAdeout"
    local dipspades_out="$outpath/${locus}.allreadsdipSPAdeout"
    local minia_prefix="$outpath/${locus}.concatenated.allreads.fasta_k45_ma3"

    # 1) SPAdes
    if python2.7 "$SPADES_DIR/spades.py" \
            -1 "$R1" -2 "$R2" -s "$Up" \
            --careful -t "$CPUS" --only-assembler \
            -o "$spades_out" >/dev/null 2>&1; then
        if [[ -f "$spades_out/scaffolds.fasta" ]]; then
            cp "$spades_out/scaffolds.fasta" "$outpath/${locus}.allreads.scaffolds.fasta"
            ASSEMBLED_FASTA="$outpath/${locus}.allreads.scaffolds.fasta"
            return 0
        elif [[ -f "$spades_out/contigs.fasta" ]]; then
            cp "$spades_out/contigs.fasta" "$outpath/${locus}.allreads.contigs.fasta"
            ASSEMBLED_FASTA="$outpath/${locus}.allreads.contigs.fasta"
            return 0
        fi
    fi

    # 2) dipSPAdes
    if python2.7 "$SPADES_DIR/dipspades.py" \
            -1 "$R1" -2 "$R2" -s "$Up" \
            --only-assembler -t "$CPUS" --expect-rearrangements \
            -o "$dipspades_out" >/dev/null 2>&1; then
        if [[ -f "$dipspades_out/dipspades/consensus_contigs.fasta" ]]; then
            cp "$dipspades_out/dipspades/consensus_contigs.fasta" \
               "$outpath/${locus}.allreads.consensus_contigs.fasta"
            ASSEMBLED_FASTA="$outpath/${locus}.allreads.consensus_contigs.fasta"
            return 0
        fi
    fi

    # 3) Minia
    if "$MINIA_DIR/minia" \
            -in "$allreads" -kmer-size 45 -abundance-min 3 \
            -out "$minia_prefix" >/dev/null 2>&1; then
        if [[ -f "${minia_prefix}.contigs.fa" ]]; then
            ASSEMBLED_FASTA="${minia_prefix}.contigs.fa"
            return 0
        fi
    fi

    # 4) CAP3
    if "$CAP3_DIR/cap3" "$allreads" \
            > "$outpath/${locus}.concatenated.allreads.asmbl.fasta" 2>/dev/null; then
        if [[ -f "${allreads}.cap.contigs" ]]; then
            ASSEMBLED_FASTA="${allreads}.cap.contigs"
            return 0
        fi
    fi

    echo "WARNING: all assemblers failed for locus $locus" >&2
    return 1
}

# run_blast <query_fasta> <db_fasta> <output_file>
run_blast() {
    local query="$1" db="$2" outfile="$3"
    # Build BLAST DB if index does not exist
    if [[ ! -f "${db}.nhr" ]]; then
        "$BLAST_DIR/makeblastdb" -in "$db" -input_type fasta -dbtype nucl \
            >/dev/null 2>&1 || true
    fi
    "$BLAST_DIR/blastn" -db "$db" -query "$query" \
        -evalue 0.0001 \
        -outfmt "6 qseqid sseqid pident qlen length slen sstrand qstart qend sstart send qcovs mismatch gapopen evalue bitscore" \
        -out "$outfile" 2>/dev/null || true
}

###############################################################################
# Main per-locus loop: concatenate, assemble, BLAST
###############################################################################
echo "Starting assembly and BLAST for each locus..."

ALL_LOCI=()
declare -A RENAMED_FASTA_MAP   # locus -> renamed fasta path
declare -A TE_BLAST_MAP        # locus -> TE blast output
declare -A GENOME_BLAST_MAP    # locus -> genome blast output

for locus_dir in "$READ_DIR"/*/; do
    [[ -d "$locus_dir" ]] || continue
    locus="$(basename "$locus_dir")"
    ALL_LOCI+=("$locus")

    echo "  Processing locus: $locus" >&2

    outpath="$ASSEMBLED_DIR/$locus"
    mkdir -p "$outpath"

    # ── Concatenate reads from all individuals ──
    R1out="$outpath/${locus}.concatenated.R1.fasta"
    R2out="$outpath/${locus}.concatenated.R2.fasta"
    Upout="$outpath/${locus}.concatenated.Up.fasta"

    # Collect per-individual files via globbing
    R1_files=( "$READ_DIR/$locus/"*R1.fasta )
    R2_files=( "$READ_DIR/$locus/"*R2.fasta )
    UP_files=( "$READ_DIR/$locus/"*Up.fasta )

    concatenate_files "$R1out" "${R1_files[@]}"
    concatenate_files "$R2out" "${R2_files[@]}"
    concatenate_files "$Upout" "${UP_files[@]}"

    allreads="$outpath/${locus}.concatenated.allreads.fasta"
    cat "$R1out" "$R2out" "$Upout" > "$allreads"

    R1size=$(stat -c%s "$R1out" 2>/dev/null || echo 0)
    R2size=$(stat -c%s "$R2out" 2>/dev/null || echo 0)

    if [[ "$R1size" -eq 0 && "$R2size" -eq 0 ]]; then
        echo "    Skipping $locus — no paired reads." >&2
        continue
    fi

    # ── De novo assembly (fallback chain) ──
    if ! try_assemble "$locus" "$R1out" "$R2out" "$Upout" "$allreads" "$outpath"; then
        continue
    fi

    # ── Rename contigs with locus prefix ──
    renamed_dir="$outpath/Renamed_Assembledseq"
    mkdir -p "$renamed_dir"
    renamed_fasta="$renamed_dir/${locus}.rename.fasta"
    rename_contigs "$ASSEMBLED_FASTA" "$renamed_fasta" "$locus"
    RENAMED_FASTA_MAP["$locus"]="$renamed_fasta"

    # ── Determine TE consensus file ──
    te_name="${TE_INFO[$locus]:-}"
    if [[ -z "$te_name" ]]; then
        echo "    WARNING: no TE entry for locus $locus in TE list" >&2
        continue
    fi

    te_query="$TE_DIR/${te_name}.fasta"
    if [[ ! -f "$te_query" ]]; then
        echo "    WARNING: TE consensus file $te_query not found" >&2
        continue
    fi

    # ── BLAST contigs vs TE consensus ──
    te_blast_out="$outpath/${locus}.${te_name}.fasta.tabular.blast.out"
    run_blast "$te_query" "$renamed_fasta" "$te_blast_out"
    TE_BLAST_MAP["$locus"]="$te_blast_out"

    # ── BLAST contigs vs genomic sequence ──
    genome_query="$GENOME_DIR/${locus}.extract.seq.fa"
    genome_blast_out="$outpath/${locus}.extract.seq.fa.tabular.blast.out"
    if [[ -f "$genome_query" ]]; then
        run_blast "$genome_query" "$renamed_fasta" "$genome_blast_out"
        GENOME_BLAST_MAP["$locus"]="$genome_blast_out"
    else
        echo "    WARNING: genomic sequence $genome_query not found" >&2
    fi
done

echo "Assembly and BLAST complete. Running orientation + TSD analysis..."

###############################################################################
# Build manifest for the Python helper
###############################################################################
MANIFEST="$OUTPUT_PATH/.orient_manifest.tsv"
: > "$MANIFEST"

for locus in "${ALL_LOCI[@]}"; do
    renamed="${RENAMED_FASTA_MAP[$locus]:-}"
    te_blast="${TE_BLAST_MAP[$locus]:-}"
    genome_blast="${GENOME_BLAST_MAP[$locus]:-}"
    te_name="${TE_INFO[$locus]:-}"
    printf '%s\t%s\t%s\t%s\t%s\n' \
        "$locus" "$renamed" "$te_blast" "$genome_blast" "$te_name" >> "$MANIFEST"
done

###############################################################################
# Embedded Python3 helper: orientation, TSD finding, TE extraction
###############################################################################
python3 - "$MANIFEST" "$PREDICTION_FILE" "$TE_OUT_BASE" <<'PYEOF'
import sys, os

manifest_file   = sys.argv[1]
prediction_file = sys.argv[2]
te_out_base     = sys.argv[3]

# ─────────────────────────────────────────────────────────────────────────────
# BLAST parsing: keep highest-scoring hit per subject contig (pident > 95)
# ─────────────────────────────────────────────────────────────────────────────
def parse_blast(blast_file):
    hits = {}
    if not blast_file or not os.path.isfile(blast_file):
        return hits
    with open(blast_file) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            cols = line.split('\t')
            if len(cols) < 16:
                continue
            contig = cols[1]
            pident = float(cols[2])
            score  = float(cols[15])
            if pident <= 95:
                continue
            if contig in hits and hits[contig]['score'] >= score:
                continue
            hits[contig] = {
                'score':  score,
                'strand': cols[6],
                'sstart': int(cols[9]),
                'send':   int(cols[10]),
                'qid':    cols[0],
                'slen':   int(cols[5]),
            }
    return hits

# ─────────────────────────────────────────────────────────────────────────────
# FASTA I/O
# ─────────────────────────────────────────────────────────────────────────────
def read_fasta(path):
    seqs = {}
    if not path or not os.path.isfile(path):
        return seqs
    hdr = None
    buf = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip('\n')
            if line.startswith('>'):
                if hdr is not None:
                    seqs[hdr] = ''.join(buf)
                hdr = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
    if hdr is not None:
        seqs[hdr] = ''.join(buf)
    return seqs

def write_fasta(filepath, entries):
    with open(filepath, 'w') as fh:
        for hdr, seq in entries:
            fh.write('>' + hdr + '\n')
            for i in range(0, len(seq), 80):
                fh.write(seq[i:i+80] + '\n')

# ─────────────────────────────────────────────────────────────────────────────
# Reverse complement
# ─────────────────────────────────────────────────────────────────────────────
_COMP = str.maketrans('ACGTacgt', 'TGCAtgca')

def revcom(seq):
    return seq.translate(_COMP)[::-1]

# ─────────────────────────────────────────────────────────────────────────────
# K-mer generation for TSD detection
# direction=5 (left flank, from 5' end): k-mers extracted from tail of string
# direction=3 (right flank, from 3' end): k-mers extracted from head of string
# ─────────────────────────────────────────────────────────────────────────────
def generate_kmers(seq, direction):
    kmers = {}
    seqlen = len(seq)
    for klen in range(4, 25):
        kmers[klen] = {}
        if direction == 3:
            for i in range(0, seqlen - klen + 1):
                kmers[klen][i] = seq[i:i + klen]
        elif direction == 5:
            for i in range(klen, seqlen + 1):
                # Perl: substr($seq, -$i, $j)
                kmers[klen][i] = seq[-i:][:klen]
    return kmers

# ─────────────────────────────────────────────────────────────────────────────
# Compare left & right k-mers: if exactly one match at a given k size -> TSD
# ─────────────────────────────────────────────────────────────────────────────
def compare_kmers(left_kmers, right_kmers):
    matches = []
    for klen in sorted(left_kmers.keys()):
        if klen not in right_kmers:
            continue
        candidates = []
        for li, lseq in left_kmers[klen].items():
            for ri, rseq in right_kmers[klen].items():
                if lseq.upper() == rseq.upper():
                    candidates.append((klen, lseq, li, ri))
        if len(candidates) == 1:
            matches.append(candidates[0])
    return matches

# ─────────────────────────────────────────────────────────────────────────────
# TSD coordinate calculation (mirrors Perl findcord_bothtsds)
# ─────────────────────────────────────────────────────────────────────────────
def find_coords_both_tsds(te_start, te_end, strand, klen, tsd_seq, left_idx, right_idx):
    diff = left_idx - klen
    if diff >= 10:
        return (te_start, te_end, tsd_seq, False)

    if strand == 'plus':
        tsd1_start = (te_start + 5) - left_idx + 1
        tsd2_end   = (te_end - 5) + right_idx + klen
    else:
        tsd1_end   = (te_start + 5) - right_idx + 1
        tsd1_start = tsd1_end - klen
        tsd2_end   = (te_end - 5) + left_idx

    return (tsd1_start, tsd2_end, tsd_seq, True)

# ─────────────────────────────────────────────────────────────────────────────
# Main processing
# ─────────────────────────────────────────────────────────────────────────────
strand_prediction = {}   # locus -> {strand, fulllengTE, seq_id, tsd}
full_len_seqs     = []   # (header, sequence)
partial_seqs      = []   # (header, sequence)

# Read manifest produced by the bash loop
loci_order = []
manifest_rows = {}
with open(manifest_file) as fh:
    for line in fh:
        parts = line.rstrip('\n').split('\t')
        if len(parts) < 5:
            continue
        locus, renamed_fa, te_blast, genome_blast, te_name = parts
        loci_order.append(locus)
        manifest_rows[locus] = {
            'renamed_fa':   renamed_fa,
            'te_blast':     te_blast,
            'genome_blast': genome_blast,
            'te_name':      te_name,
        }

# ── Phase 1: orientation prediction ──
extract_contig_info = {}

for locus in loci_order:
    row = manifest_rows[locus]
    te_hits     = parse_blast(row['te_blast'])
    genome_hits = parse_blast(row['genome_blast'])

    if not te_hits:
        continue

    for contig in sorted(te_hits, key=lambda c: te_hits[c]['score'], reverse=True):
        if contig not in genome_hits:
            continue

        te_strand = te_hits[contig]['strand']
        g_strand  = genome_hits[contig]['strand']
        if te_strand != g_strand:
            strand_prediction[locus] = {'strand': '-'}
        else:
            strand_prediction[locus] = {'strand': '+'}

        extract_contig_info[contig] = {
            'sstart': te_hits[contig]['sstart'],
            'send':   te_hits[contig]['send'],
            'strand': te_hits[contig]['strand'],
            'qid':    te_hits[contig]['qid'],
            'slen':   te_hits[contig]['slen'],
            'locus':  locus,
        }
        break  # highest-scoring contig only

# ── Phase 2: load contig sequences ──
contig_sequences = {}
for contig, info in extract_contig_info.items():
    locus = info['locus']
    renamed_fa = manifest_rows[locus]['renamed_fa']
    seqs = read_fasta(renamed_fa)
    if contig in seqs:
        contig_sequences[contig] = seqs[contig]

# ── Phase 3: TSD finding and TE extraction ──
for contig, info in extract_contig_info.items():
    locus   = info['locus']
    sstart  = info['sstart']
    send    = info['send']
    strand  = info['strand']
    qid     = info['qid']

    seq = contig_sequences.get(contig, '')
    if not seq:
        continue

    contlen = len(seq)

    # Build newlocus identifier (mirrors Perl convention)
    if strand == 'plus':
        newlocus = '%s.%d.%d.%s' % (contig, sstart, send, strand)
    else:
        newlocus = '%s.%d.%d.%s' % (contig, send, sstart, strand)

    # Extract ~45 bp flanking on each side of TE alignment
    if strand == 'plus':
        ls = max(1, sstart - 40)
        le = sstart + 5
        rs = send - 5
        re_ = min(contlen, send + 40)
        leftflank  = seq[ls - 1 : le]
        rightflank = seq[rs - 1 : re_]
    else:
        ls = max(1, send - 40)
        le = send + 5
        rs = sstart - 5
        re_ = min(contlen, sstart + 40)
        raw_left  = seq[ls - 1 : le]
        raw_right = seq[rs - 1 : re_]
        rightflank = revcom(raw_left)
        leftflank  = revcom(raw_right)

    left_kmers  = generate_kmers(leftflank, 5)
    right_kmers = generate_kmers(rightflank, 3)
    tsd_matches = compare_kmers(left_kmers, right_kmers)

    genomeloc = locus

    if tsd_matches:
        klen, tsd_seq, left_idx, right_idx = tsd_matches[0]
        te_s, te_e, tsd_seq, success = find_coords_both_tsds(
            sstart, send, strand, klen, tsd_seq, left_idx, right_idx
        )

        if success:
            te_s = max(1, te_s)
            te_e = min(contlen, te_e)
            teseq = seq[te_s - 1 : te_e]
            if strand == 'minus':
                teseq = revcom(teseq)
            new_id = '%s.%s.%s' % (genomeloc, tsd_seq, qid)
            strand_prediction.setdefault(genomeloc, {})['fulllengTE'] = 'yes'
            strand_prediction[genomeloc]['seq_id'] = new_id
            strand_prediction[genomeloc].setdefault('tsd', tsd_seq)
            full_len_seqs.append((new_id, teseq))
        else:
            new_id = '%s.%s.noTSD' % (contig, qid)
            s = max(1, min(te_s, te_e))
            e = min(contlen, max(te_s, te_e))
            teseq = seq[s - 1 : e]
            if strand == 'minus':
                teseq = revcom(teseq)
            strand_prediction.setdefault(genomeloc, {})['fulllengTE'] = 'no'
            strand_prediction[genomeloc]['seq_id'] = new_id
            partial_seqs.append((new_id, teseq))
    else:
        if strand == 'plus':
            s, e = sstart, send
        else:
            s, e = send, sstart
        s = max(1, s)
        e = min(contlen, e)
        teseq = seq[s - 1 : e]
        if strand == 'minus':
            teseq = revcom(teseq)
        new_id = '%s.%s.noTSD' % (contig, qid)
        partial_seqs.append((new_id, teseq))
        strand_prediction.setdefault(genomeloc, {})['fulllengTE'] = 'no'
        strand_prediction[genomeloc]['seq_id'] = new_id
        strand_prediction[genomeloc].setdefault('strand', '?')

# ── Phase 4: fill loci with no TE candidate ──
for locus in loci_order:
    if locus not in strand_prediction:
        strand_prediction[locus] = {
            'fulllengTE': 'no',
            'strand':     '?',
            'seq_id':     'noTE',
        }

# ── Phase 5: write output files ──
write_fasta(te_out_base + '.full_len.fasta', full_len_seqs)
write_fasta(te_out_base + '.partial.fasta',  partial_seqs)

with open(prediction_file, 'w') as fh:
    for locus in sorted(strand_prediction.keys()):
        info = strand_prediction[locus]
        fl   = info.get('fulllengTE', 'no')
        st   = info.get('strand', '?')
        sid  = info.get('seq_id', '')
        if fl == 'yes':
            tsd = info.get('tsd', '')
            if not tsd and '.' in sid:
                parts = sid.split('.')
                if len(parts) > 1:
                    tsd = parts[1]
            fh.write('%s\t%s\t%s\t%s\t%s\n' % (locus, fl, st, sid, tsd))
        else:
            fh.write('%s\t%s\t%s\n' % (locus, fl, st))

print('Prediction written to %s' % prediction_file)
print('Full-length TEs: %d' % len(full_len_seqs))
print('Partial TEs: %d' % len(partial_seqs))
PYEOF

echo "Done. Output files:"
echo "  Prediction:          $PREDICTION_FILE"
echo "  Full-length TE FASTA: ${TE_OUT_BASE}.full_len.fasta"
echo "  Partial TE FASTA:     ${TE_OUT_BASE}.partial.fasta"
