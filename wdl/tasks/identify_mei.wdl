version 1.0

task IdentifyMEI {
    input {
        File locus_list
        String output_dir
        File rm_track
        String project_igv_dir
        String samtools = "samtools"
        String bedtools = "bedtools"
    }

    command <<<
        set -euo pipefail

        # Reimplements identify_mei_from_RM.sh directly in bash
        # For each MEI position:
        #   1. Enter IGV/pos directory, run samtools view -F 14 on each BAM to make .bed
        #   2. Concatenate individual BED files per locus
        #   3. Intersect with RepeatMasker track using bedtools

        SAMTOOLS="~{samtools}"
        BEDTOOLS="~{bedtools}"
        RM_TRACK="~{rm_track}"
        IGV_DIR="~{project_igv_dir}"

        mkdir -p "~{output_dir}"
        position_te_file="~{output_dir}/position_and_te.tsv"
        > "$position_te_file"

        echo -e "#chr\tstart\tend\tTE_type\tRM_class\tRM_family\toverlap_count" > "$position_te_file"

        # Process each locus from the locus list
        # Format: chr\tstart\tend\tTE_type\tstrand\tinfo
        while IFS=$'\t' read -r chrom start end te_type strand info; do
            [[ -z "$chrom" || "$chrom" == \#* ]] && continue

            pos_id="${chrom}_${start}_${end}"
            pos_dir="${IGV_DIR}/${pos_id}"

            # Skip if position directory does not exist
            if [ ! -d "$pos_dir" ]; then
                echo "WARNING: No IGV directory for $pos_id, skipping" >&2
                continue
            fi

            # Step 1: For each BAM in the position directory, extract discordant reads as BED
            concat_bed="${pos_dir}/all_individuals.bed"
            > "$concat_bed"

            for bam_file in "$pos_dir"/*.bam; do
                [ -f "$bam_file" ] || continue
                sample_name=$(basename "$bam_file" .bam)

                # Extract discordant reads (-F 14: not unmapped, mate not unmapped, not proper pair)
                # Convert to BED format: mate chromosome and mate position
                sample_bed="${pos_dir}/${sample_name}.bed"
                $SAMTOOLS view -F 14 "$bam_file" 2>/dev/null | \
                    awk -v OFS='\t' '{
                        if ($7 != "=" && $7 != "*") {
                            mate_chr = $7
                        } else if ($7 == "=") {
                            mate_chr = $3
                        } else {
                            next
                        }
                        mate_pos = $8
                        if (mate_pos > 0) {
                            print mate_chr, mate_pos, mate_pos+length($10), $1
                        }
                    }' > "$sample_bed" 2>/dev/null || true

                # Append to concatenated BED
                if [ -s "$sample_bed" ]; then
                    cat "$sample_bed" >> "$concat_bed"
                fi
            done

            # Step 2: Sort the concatenated BED
            if [ -s "$concat_bed" ]; then
                sort -k1,1 -k2,2n "$concat_bed" > "${concat_bed}.sorted"
                mv "${concat_bed}.sorted" "$concat_bed"
            else
                echo "WARNING: No discordant reads found for $pos_id" >&2
                echo -e "${chrom}\t${start}\t${end}\t${te_type}\tUNKNOWN\tUNKNOWN\t0" >> "$position_te_file"
                continue
            fi

            # Step 3: Intersect with RepeatMasker track
            # RM track BED format: chr start end repeat_name repeat_class/family
            rm_result=$($BEDTOOLS intersect -a "$concat_bed" -b "$RM_TRACK" -wa -wb 2>/dev/null || true)

            if [ -n "$rm_result" ]; then
                # Count overlaps and find most common TE class/family
                best_hit=$(echo "$rm_result" | \
                    awk -F'\t' '{print $(NF-1), $NF}' | \
                    sort | uniq -c | sort -rn | head -1)

                overlap_count=$(echo "$best_hit" | awk '{print $1}')
                rm_class=$(echo "$best_hit" | awk '{print $2}')
                rm_family=$(echo "$best_hit" | awk '{print $3}')

                echo -e "${chrom}\t${start}\t${end}\t${te_type}\t${rm_class}\t${rm_family}\t${overlap_count}" >> "$position_te_file"
            else
                echo -e "${chrom}\t${start}\t${end}\t${te_type}\tNO_HIT\tNO_HIT\t0" >> "$position_te_file"
            fi

            echo "Processed locus $pos_id" >&2

        done < "~{locus_list}"

        cp "$position_te_file" position_and_te.tsv
        n_loci=$(grep -v "^#" position_and_te.tsv | wc -l)
        echo "Identified TE for $n_loci loci" >&2
    >>>

    output {
        File position_and_te = "position_and_te.tsv"
    }

    runtime {
        docker: "biocontainers/samtools:v1.9-4-deb_cv1"
        memory: "8 GB"
        cpu: 2
    }
}
