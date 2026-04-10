version 1.0

struct SampleInfo {
    String name
    File alignment_file
}

task DetectInputFormat {
    input {
        File alignment_file
    }

    command <<<
        set -euo pipefail

        filename="~{alignment_file}"
        extension="${filename##*.}"

        if [ "$extension" = "cram" ] || [ "$extension" = "CRAM" ]; then
            echo "CRAM" > format.txt
        elif [ "$extension" = "bam" ] || [ "$extension" = "BAM" ]; then
            echo "BAM" > format.txt
        else
            # Try to detect via magic bytes
            header=$(xxd -l 4 "~{alignment_file}" 2>/dev/null | head -1 || true)
            if echo "$header" | grep -q "4241 4d01"; then
                echo "BAM" > format.txt
            elif echo "$header" | grep -q "4352 414d"; then
                echo "CRAM" > format.txt
            else
                echo "UNKNOWN" > format.txt
            fi
        fi

        cat format.txt
    >>>

    output {
        String format = read_string("format.txt")
    }

    runtime {
        docker: "ubuntu:20.04"
        memory: "1 GB"
        cpu: 1
    }
}
