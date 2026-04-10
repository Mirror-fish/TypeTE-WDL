version 1.0

task MakeList {
    input {
        File bam_table
        File input_table
    }

    command <<<
        set -euo pipefail

        # Reimplements makelist_v1.0.pl in bash
        # For each individual in bam_table, for each line in input_table,
        # print "individual\tline"
        # bam_table format: individual_name\tbam_path
        # input_table format: chr\tstart\tend\tTE_type\tstrand\tinfo

        output_file="file_list.tsv"
        > "$output_file"

        # Read input_table lines (skip header if present)
        mapfile -t mei_lines < <(grep -v "^#" "~{input_table}")

        # For each individual, pair with each MEI coordinate line
        while IFS=$'\t' read -r ind_name ind_bam rest; do
            # Skip empty lines and comments
            [[ -z "$ind_name" || "$ind_name" == \#* ]] && continue

            for mei_line in "${mei_lines[@]}"; do
                [[ -z "$mei_line" ]] && continue
                echo -e "${ind_name}\t${ind_bam}\t${mei_line}" >> "$output_file"
            done
        done < "~{bam_table}"

        # Report stats
        n_ind=$(grep -v "^#" "~{bam_table}" | grep -c . || true)
        n_mei=$(echo "${#mei_lines[@]}")
        n_total=$(wc -l < "$output_file")
        echo "Created file_list with $n_total entries ($n_ind individuals x $n_mei MEI sites)" >&2
    >>>

    output {
        File file_list = "file_list.tsv"
    }

    runtime {
        docker: "ubuntu:20.04"
        memory: "2 GB"
        cpu: 1
    }
}
