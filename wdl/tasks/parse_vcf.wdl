version 1.0

task ParseVCF {
    input {
        File vcf_file
        String project_name
        String output_dir
    }

    command <<<
        set -euo pipefail

        mkdir -p "~{output_dir}"

        # Parse xTea/MELT VCF to extract MEI insertion coordinates
        # Output format: chr start end TE_type strand sample_info
        # This reimplements scripts/parse_xTea_vcf.sh logic

        vcf="~{vcf_file}"
        out_table="~{output_dir}/~{project_name}_input_table.tsv"

        echo -e "#chr\tstart\tend\tTE_type\tstrand\tinfo" > "$out_table"

        # Skip header lines, parse INFO field for SVTYPE/MEI type
        grep -v "^#" "$vcf" | while IFS=$'\t' read -r chrom pos id ref alt qual filter info format rest; do
            # Extract TE type from INFO field (handles xTea and MELT formats)
            te_type=""
            if echo "$info" | grep -qo "SVTYPE=[^;]*"; then
                svtype=$(echo "$info" | grep -o "SVTYPE=[^;]*" | cut -d= -f2)
            fi
            if echo "$info" | grep -qo "METYPE=[^;]*"; then
                te_type=$(echo "$info" | grep -o "METYPE=[^;]*" | cut -d= -f2)
            elif echo "$info" | grep -qo "SUBTYPE=[^;]*"; then
                te_type=$(echo "$info" | grep -o "SUBTYPE=[^;]*" | cut -d= -f2)
            elif echo "$info" | grep -qo "MEI=[^;]*"; then
                te_type=$(echo "$info" | grep -o "MEI=[^;]*" | cut -d= -f2)
            else
                te_type="${svtype:-INS}"
            fi

            # Extract strand if available
            strand="+"
            if echo "$info" | grep -qo "STRAND=[^;]*"; then
                strand=$(echo "$info" | grep -o "STRAND=[^;]*" | cut -d= -f2)
            fi

            # Extract end position
            end_pos="$pos"
            if echo "$info" | grep -qo "END=[^;]*"; then
                end_pos=$(echo "$info" | grep -o "END=[^;]*" | cut -d= -f2)
            fi

            echo -e "${chrom}\t${pos}\t${end_pos}\t${te_type}\t${strand}\t${id}"
        done >> "$out_table"

        cp "$out_table" input_table.tsv
    >>>

    output {
        File input_table = "input_table.tsv"
    }

    runtime {
        docker: "ubuntu:20.04"
        memory: "4 GB"
        cpu: 1
    }
}
