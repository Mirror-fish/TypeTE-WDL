version 1.0

task AssembleAndOrient {
    input {
        String read_dir
        File genome
        File genome_index
        String te_dir
        File te_list
        String spades_dir
        String minia_dir
        String cap3_dir
        String blast_dir
        Int cpu = 3
        String samtools = "samtools"
        String bedtools = "bedtools"
        String bwa = "bwa"
        String parallel = "parallel"
    }

    command <<<
        set -euo pipefail

        # Assembly and TE orientation pipeline
        # Reimplements scripts/assemble_orient.sh

        SPADES="~{spades_dir}/spades.py"
        MINIA="~{minia_dir}/minia"
        CAP3="~{cap3_dir}/cap3"
        BLASTN="~{blast_dir}/blastn"
        MAKEBLASTDB="~{blast_dir}/makeblastdb"
        BWA="~{bwa}"
        SAMTOOLS="~{samtools}"
        BEDTOOLS="~{bedtools}"
        PARALLEL="~{parallel}"
        GENOME="~{genome}"
        TE_DIR="~{te_dir}"
        TE_LIST="~{te_list}"
        CPUS="~{cpu}"
        READ_DIR="~{read_dir}"

        mkdir -p assembly_output
        prediction_file="assembly_output/predictions.tsv"
        full_length_fasta="assembly_output/full_length.fasta"
        partial_fasta="assembly_output/partial.fasta"

        echo -e "#chr\tstart\tend\tTE_type\torientation\tlength\tfull_length\tcontig_name" > "$prediction_file"
        > "$full_length_fasta"
        > "$partial_fasta"

        # Process each locus directory
        for pos_dir in "$READ_DIR"/*/; do
            [ -d "$pos_dir" ] || continue
            pos_id=$(basename "$pos_dir")
            echo "Processing $pos_id" >&2

            # Parse position from directory name (chr_start_end)
            chrom=$(echo "$pos_id" | rev | cut -d_ -f3- | rev)
            start=$(echo "$pos_id" | rev | cut -d_ -f2 | rev)
            end=$(echo "$pos_id" | rev | cut -d_ -f1 | rev)

            # Collect all FASTQ files for this locus
            disc_fqs=$(find "$pos_dir" -name "*_disc.fastq" -size +0c 2>/dev/null | tr '\n' ',' | sed 's/,$//')
            clip_fqs=$(find "$pos_dir" -name "*_clip.fastq" -size +0c 2>/dev/null | tr '\n' ',' | sed 's/,$//')

            if [ -z "$disc_fqs" ] && [ -z "$clip_fqs" ]; then
                echo "WARNING: No reads for $pos_id, skipping assembly" >&2
                continue
            fi

            # Merge reads for assembly
            merged_fq="${pos_dir}/merged_reads.fastq"
            > "$merged_fq"
            for fq in $(echo "$disc_fqs,$clip_fqs" | tr ',' ' '); do
                [ -f "$fq" ] && cat "$fq" >> "$merged_fq"
            done

            # Step 1: Assemble with SPAdes (fallback to minia, then cap3)
            asm_dir="${pos_dir}/assembly"
            mkdir -p "$asm_dir"
            contigs=""

            # Try SPAdes first
            if [ -x "$SPADES" ] || command -v "$SPADES" &>/dev/null; then
                python3 "$SPADES" --only-assembler -s "$merged_fq" -o "${asm_dir}/spades" -t "$CPUS" 2>/dev/null || true
                if [ -s "${asm_dir}/spades/contigs.fasta" ]; then
                    contigs="${asm_dir}/spades/contigs.fasta"
                fi
            fi

            # Fallback: minia
            if [ -z "$contigs" ] && ([ -x "$MINIA" ] || command -v "$MINIA" &>/dev/null); then
                "$MINIA" -in "$merged_fq" -out "${asm_dir}/minia_out" -kmer-size 31 -abundance-min 2 2>/dev/null || true
                if [ -s "${asm_dir}/minia_out.contigs.fa" ]; then
                    contigs="${asm_dir}/minia_out.contigs.fa"
                fi
            fi

            # Fallback: cap3 (needs FASTA input)
            if [ -z "$contigs" ] && ([ -x "$CAP3" ] || command -v "$CAP3" &>/dev/null); then
                awk 'NR%4==1{print ">"substr($0,2)} NR%4==2{print}' "$merged_fq" > "${asm_dir}/reads.fa"
                "$CAP3" "${asm_dir}/reads.fa" > /dev/null 2>&1 || true
                if [ -s "${asm_dir}/reads.fa.cap.contigs" ]; then
                    contigs="${asm_dir}/reads.fa.cap.contigs"
                fi
            fi

            if [ -z "$contigs" ] || [ ! -s "$contigs" ]; then
                echo "WARNING: Assembly failed for $pos_id" >&2
                continue
            fi

            # Step 2: BLAST contigs against TE library to determine type and orientation
            while IFS=$'\t' read -r te_name te_file; do
                [[ -z "$te_name" || "$te_name" == \#* ]] && continue
                te_path="${TE_DIR}/${te_file}"
                [ -f "$te_path" ] || continue

                # Make BLAST database
                db_dir="${asm_dir}/blastdb_${te_name}"
                mkdir -p "$db_dir"
                "$MAKEBLASTDB" -in "$te_path" -dbtype nucl -out "${db_dir}/te_db" 2>/dev/null || continue

                # Run BLASTN
                "$BLASTN" -query "$contigs" -db "${db_dir}/te_db" \
                    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen" \
                    -evalue 1e-10 -num_threads "$CPUS" \
                    -out "${asm_dir}/blast_${te_name}.out" 2>/dev/null || continue

                if [ ! -s "${asm_dir}/blast_${te_name}.out" ]; then
                    continue
                fi

                # Parse best hit
                best=$(sort -k12,12 -rn "${asm_dir}/blast_${te_name}.out" | head -1)
                if [ -n "$best" ]; then
                    contig_name=$(echo "$best" | awk '{print $1}')
                    subject=$(echo "$best" | awk '{print $2}')
                    pident=$(echo "$best" | awk '{print $3}')
                    aln_len=$(echo "$best" | awk '{print $4}')
                    sstart=$(echo "$best" | awk '{print $9}')
                    send=$(echo "$best" | awk '{print $10}')
                    slen=$(echo "$best" | awk '{print $14}')
                    qlen=$(echo "$best" | awk '{print $13}')

                    # Determine orientation
                    if [ "$sstart" -le "$send" ]; then
                        orientation="+"
                    else
                        orientation="-"
                    fi

                    # Determine if full-length (>= 80% of TE reference length)
                    coverage=$(awk "BEGIN {printf \"%.2f\", $aln_len / $slen * 100}")
                    if awk "BEGIN {exit !($coverage >= 80)}"; then
                        is_full="YES"
                        # Extract contig sequence to full-length FASTA
                        awk -v cn="$contig_name" -v pid="$pos_id" '
                            /^>/ { p = ($1 == ">"cn || substr($1,2) == cn) }
                            p { if (/^>/) print ">"pid"_"cn; else print }
                        ' "$contigs" >> "$full_length_fasta"
                    else
                        is_full="NO"
                        awk -v cn="$contig_name" -v pid="$pos_id" '
                            /^>/ { p = ($1 == ">"cn || substr($1,2) == cn) }
                            p { if (/^>/) print ">"pid"_"cn; else print }
                        ' "$contigs" >> "$partial_fasta"
                    fi

                    echo -e "${chrom}\t${start}\t${end}\t${te_name}\t${orientation}\t${aln_len}\t${is_full}\t${contig_name}" >> "$prediction_file"
                    break  # Take best TE match
                fi
            done < "$TE_LIST"

        done

        n_pred=$(grep -v "^#" "$prediction_file" | wc -l)
        echo "Generated $n_pred predictions" >&2
    >>>

    output {
        File prediction_file = "assembly_output/predictions.tsv"
        File full_length_fasta = "assembly_output/full_length.fasta"
        File partial_fasta = "assembly_output/partial.fasta"
    }

    runtime {
        docker: "biocontainers/samtools:v1.9-4-deb_cv1"
        memory: "16 GB"
        cpu: cpu
    }
}
