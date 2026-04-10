version 1.0

task SplitFile {
    input {
        File file_list
        Int individual_nb
    }

    command <<<
        set -euo pipefail

        # Reimplements 02_splitfile_jt_v3.0_pipeline.pl in bash
        # Sort by individual name (column 1), then split into chunks
        # where each chunk contains lines for individual_nb distinct individuals

        mkdir -p split_output

        # Sort the file list by individual name (first column)
        sort -k1,1 "~{file_list}" > sorted_list.tsv

        # Split into chunks based on number of distinct individuals per chunk
        chunk_idx=0
        current_count=0
        prev_individual=""
        current_file="split_output/split_$(printf '%04d' $chunk_idx).tsv"

        while IFS=$'\t' read -r line; do
            individual=$(echo "$line" | cut -f1)

            # Detect new individual
            if [ "$individual" != "$prev_individual" ]; then
                if [ "$current_count" -ge "~{individual_nb}" ] && [ "$current_count" -gt 0 ]; then
                    chunk_idx=$((chunk_idx + 1))
                    current_count=0
                    current_file="split_output/split_$(printf '%04d' $chunk_idx).tsv"
                fi
                current_count=$((current_count + 1))
                prev_individual="$individual"
            fi

            echo "$line" >> "$current_file"
        done < sorted_list.tsv

        # List output files
        n_chunks=$(ls split_output/split_*.tsv 2>/dev/null | wc -l)
        echo "Split into $n_chunks chunk files" >&2
        ls split_output/split_*.tsv
    >>>

    output {
        Array[File] split_files = glob("split_output/split_*.tsv")
    }

    runtime {
        docker: "ubuntu:20.04"
        memory: "2 GB"
        cpu: 1
    }
}
