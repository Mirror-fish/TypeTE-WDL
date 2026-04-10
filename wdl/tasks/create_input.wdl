version 1.0

task CreateInput {
    input {
        File input_table
        File prediction_file
        String repbase_dir
        File full_length_fasta
        File genome
        File genome_index
        String bedtools = "bedtools"
        File rm_fasta
        Int flank_size = 500
    }

    command <<<
        set -euo pipefail

        # Reimplements de_novo_create_input_v3.sh logic
        # Generates genotyping input: allele definitions for each MEI insertion

        BEDTOOLS="~{bedtools}"
        GENOME="~{genome}"
        GENOME_IDX="~{genome_index}"
        REPBASE_DIR="~{repbase_dir}"
        FLANK="~{flank_size}"

        mkdir -p genotype_input

        allele_file="genotype_input/allele_definitions.tsv"
        echo -e "#chr\tstart\tend\tTE_type\torientation\tref_allele\talt_allele\tflank_left\tflank_right\tte_seq_file" > "$allele_file"

        # For each prediction, create reference and alternative allele sequences
        while IFS=$'\t' read -r chrom start end te_type orientation aln_len is_full contig_name; do
            [[ -z "$chrom" || "$chrom" == \#* ]] && continue

            pos_id="${chrom}_${start}_${end}"

            # Extract flanking reference sequence
            flank_left_start=$((start - FLANK))
            if [ "$flank_left_start" -lt 0 ]; then
                flank_left_start=0
            fi
            flank_right_end=$((end + FLANK))

            # Left flank
            echo -e "${chrom}\t${flank_left_start}\t${start}" > "genotype_input/${pos_id}_left.bed"
            $BEDTOOLS getfasta -fi "$GENOME" -bed "genotype_input/${pos_id}_left.bed" -fo "genotype_input/${pos_id}_left.fa" 2>/dev/null

            # Right flank
            echo -e "${chrom}\t${end}\t${flank_right_end}" > "genotype_input/${pos_id}_right.bed"
            $BEDTOOLS getfasta -fi "$GENOME" -bed "genotype_input/${pos_id}_right.bed" -fo "genotype_input/${pos_id}_right.fa" 2>/dev/null

            # Reference allele (flanks concatenated, no insertion)
            ref_fa="genotype_input/${pos_id}_ref.fa"
            echo ">${pos_id}_ref" > "$ref_fa"
            left_seq=$(grep -v "^>" "genotype_input/${pos_id}_left.fa" | tr -d '\n')
            right_seq=$(grep -v "^>" "genotype_input/${pos_id}_right.fa" | tr -d '\n')
            echo "${left_seq}${right_seq}" >> "$ref_fa"

            # Alternative allele (flanks + TE insertion)
            alt_fa="genotype_input/${pos_id}_alt.fa"
            te_seq=""

            # Try to get TE sequence from full-length assembly first
            if [ -s "~{full_length_fasta}" ]; then
                te_seq=$(awk -v pid="$pos_id" '
                    /^>/ { p = (index($0, pid) > 0) }
                    p && !/^>/ { printf "%s", $0 }
                ' "~{full_length_fasta}")
            fi

            # Fallback: use RepBase/RM consensus
            if [ -z "$te_seq" ] && [ -s "~{rm_fasta}" ]; then
                te_seq=$(awk -v te="$te_type" '
                    /^>/ { p = (index($0, te) > 0) }
                    p && !/^>/ { printf "%s", $0 }
                ' "~{rm_fasta}" | head -c 10000)
            fi

            # Handle orientation
            if [ "$orientation" = "-" ] && [ -n "$te_seq" ]; then
                te_seq=$(echo "$te_seq" | tr 'ACGTacgt' 'TGCAtgca' | rev)
            fi

            echo ">${pos_id}_alt" > "$alt_fa"
            echo "${left_seq}${te_seq}${right_seq}" >> "$alt_fa"

            # TE sequence file for genotyper
            te_seq_file="genotype_input/${pos_id}_te.fa"
            echo ">${pos_id}_${te_type}" > "$te_seq_file"
            echo "$te_seq" >> "$te_seq_file"

            echo -e "${chrom}\t${start}\t${end}\t${te_type}\t${orientation}\t${ref_fa}\t${alt_fa}\t$(basename genotype_input/${pos_id}_left.fa)\t$(basename genotype_input/${pos_id}_right.fa)\t$(basename $te_seq_file)" >> "$allele_file"

        done < "~{prediction_file}"

        cp "$allele_file" allele_definitions.tsv
        n_alleles=$(grep -v "^#" allele_definitions.tsv | wc -l)
        echo "Created allele definitions for $n_alleles loci" >&2
    >>>

    output {
        File allele_file = "allele_definitions.tsv"
        Array[File] ref_fastas = glob("genotype_input/*_ref.fa")
        Array[File] alt_fastas = glob("genotype_input/*_alt.fa")
        Array[File] te_fastas = glob("genotype_input/*_te.fa")
    }

    runtime {
        docker: "biocontainers/bedtools:v2.28.0_cv2"
        memory: "8 GB"
        cpu: 2
    }
}
