version 1.0

task ExtractReads {
    input {
        File genome
        File genome_index
        File bam_table
        File split_file
        String bam_path
        String output_path
        Int window_size
        String samtools = "samtools"
    }

    command <<<
        set -euo pipefail

        # Extract reads from BAM/CRAM around MEI insertion sites
        # Reimplements scripts/extract_reads.sh

        mkdir -p "~{output_path}"

        SAMTOOLS="~{samtools}"
        GENOME="~{genome}"
        WINDOW="~{window_size}"
        BAM_PATH="~{bam_path}"

        # Process each line in the split file
        # Format: individual\tbam_path\tchr\tstart\tend\tTE_type\tstrand\tinfo
        while IFS=$'\t' read -r ind_name ind_bam chrom start end te_type strand info; do
            [[ -z "$ind_name" ]] && continue

            # Resolve BAM/CRAM path
            if [[ "$ind_bam" == /* ]]; then
                bam_file="$ind_bam"
            else
                bam_file="${BAM_PATH}/${ind_bam}"
            fi

            # Calculate extraction region with window
            region_start=$((start - WINDOW))
            if [ "$region_start" -lt 0 ]; then
                region_start=0
            fi
            region_end=$((end + WINDOW))
            region="${chrom}:${region_start}-${region_end}"

            # Create output directory structure: output_path/chr_start_end/
            pos_dir="~{output_path}/${chrom}_${start}_${end}"
            mkdir -p "$pos_dir"

            # Detect if CRAM and add reference if needed
            ref_opt=""
            if [[ "$bam_file" == *.cram ]] || [[ "$bam_file" == *.CRAM ]]; then
                ref_opt="--reference $GENOME"
            fi

            # Extract reads: discordant pairs (-F 14 = not unmapped, not mate unmapped, not proper pair)
            # and split reads (soft-clipped)
            out_bam="${pos_dir}/${ind_name}.bam"

            $SAMTOOLS view -b -h $ref_opt "$bam_file" "$region" > "$out_bam" 2>/dev/null || {
                echo "WARNING: Failed to extract reads for $ind_name at $region" >&2
                continue
            }

            # Index the extracted BAM
            $SAMTOOLS index "$out_bam" 2>/dev/null || true

            # Extract discordant reads to FASTQ for assembly
            disc_fq="${pos_dir}/${ind_name}_disc.fastq"
            $SAMTOOLS view -F 14 $ref_opt "$out_bam" | \
                awk '{print "@"$1"\n"$10"\n+\n"$11}' > "$disc_fq" 2>/dev/null || true

            # Extract soft-clipped reads
            clip_fq="${pos_dir}/${ind_name}_clip.fastq"
            $SAMTOOLS view $ref_opt "$out_bam" | \
                awk '$6 ~ /S/ {print "@"$1"\n"$10"\n+\n"$11}' > "$clip_fq" 2>/dev/null || true

            echo "Extracted reads for $ind_name at $region" >&2

        done < "~{split_file}"

        echo "Read extraction complete" >&2
    >>>

    output {
        Array[File] extracted_bams = glob("~{output_path}/*/*.bam")
        Array[File] disc_fastqs = glob("~{output_path}/*/*_disc.fastq")
        Array[File] clip_fastqs = glob("~{output_path}/*/*_clip.fastq")
    }

    runtime {
        docker: "biocontainers/samtools:v1.9-4-deb_cv1"
        memory: "8 GB"
        cpu: 2
    }
}
