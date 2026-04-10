version 1.0

task MergeVCF {
    input {
        Array[File] sample_vcfs
        String project_name
        String bgzip = "bgzip"
        String tabix = "tabix"
    }

    command <<<
        set -euo pipefail

        BGZIP="~{bgzip}"
        TABIX="~{tabix}"
        PROJECT="~{project_name}"

        mkdir -p merge_work

        # bgzip and tabix index each individual VCF
        vcf_gz_list=""
        for vcf in ~{sep=' ' sample_vcfs}; do
            [ -f "$vcf" ] || continue

            base=$(basename "$vcf")
            cp "$vcf" "merge_work/${base}"

            # Sort VCF body while preserving header
            grep "^#" "merge_work/${base}" > "merge_work/${base}.sorted"
            grep -v "^#" "merge_work/${base}" | sort -k1,1V -k2,2n >> "merge_work/${base}.sorted" || true
            mv "merge_work/${base}.sorted" "merge_work/${base}"

            # bgzip
            $BGZIP -c "merge_work/${base}" > "merge_work/${base}.gz"

            # tabix index
            $TABIX -p vcf "merge_work/${base}.gz" 2>/dev/null || {
                echo "WARNING: tabix indexing failed for $base, attempting with -f" >&2
                $TABIX -f -p vcf "merge_work/${base}.gz" || true
            }

            vcf_gz_list="${vcf_gz_list} merge_work/${base}.gz"
        done

        # Count input VCFs
        n_vcfs=$(echo $vcf_gz_list | wc -w)
        echo "Merging $n_vcfs VCF files" >&2

        if [ "$n_vcfs" -eq 0 ]; then
            echo "ERROR: No VCF files to merge" >&2
            # Create empty output
            echo "##fileformat=VCFv4.2" > "${PROJECT}_merged.vcf"
            echo -e "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT" >> "${PROJECT}_merged.vcf"
        elif [ "$n_vcfs" -eq 1 ]; then
            # Single VCF, just decompress
            $BGZIP -d -c $vcf_gz_list > "${PROJECT}_merged.vcf"
        else
            # Merge VCFs using vcf-merge (from vcftools) or bcftools
            if command -v bcftools &>/dev/null; then
                bcftools merge $vcf_gz_list > "${PROJECT}_merged.vcf" 2>/dev/null
            elif command -v vcf-merge &>/dev/null; then
                vcf-merge $vcf_gz_list > "${PROJECT}_merged.vcf" 2>/dev/null
            else
                # Manual merge: combine headers then interleave sorted records
                # Collect all sample names
                all_samples=""
                for gz in $vcf_gz_list; do
                    sample=$($BGZIP -d -c "$gz" | grep "^#CHROM" | cut -f10- || true)
                    all_samples="${all_samples}\t${sample}"
                done

                # Write merged header from first VCF
                first_gz=$(echo $vcf_gz_list | awk '{print $1}')
                $BGZIP -d -c "$first_gz" | grep "^##" > "${PROJECT}_merged.vcf"

                # Write merged CHROM line
                echo -e "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT${all_samples}" >> "${PROJECT}_merged.vcf"

                # Merge records: for each unique position, collect genotypes from all samples
                # Extract all positions
                for gz in $vcf_gz_list; do
                    $BGZIP -d -c "$gz" | grep -v "^#"
                done | sort -k1,1V -k2,2n -k3,3 | \
                awk -F'\t' -v OFS='\t' '
                {
                    key = $1"\t"$2"\t"$3
                    if (key != prev_key && prev_key != "") {
                        print prev_line
                    }
                    if (key != prev_key) {
                        prev_line = $0
                    } else {
                        # Append sample genotype columns
                        for (i = 10; i <= NF; i++) {
                            prev_line = prev_line"\t"$i
                        }
                    }
                    prev_key = key
                }
                END { if (prev_key != "") print prev_line }
                ' >> "${PROJECT}_merged.vcf"
            fi
        fi

        n_merged=$(grep -v "^#" "${PROJECT}_merged.vcf" | wc -l)
        echo "Merged VCF contains $n_merged variant records" >&2
    >>>

    output {
        File merged_vcf = "~{project_name}_merged.vcf"
    }

    runtime {
        docker: "biocontainers/vcftools:v0.1.16-1-deb_cv1"
        memory: "4 GB"
        cpu: 2
    }
}
