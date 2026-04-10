version 1.0

task CreateAlleles {
    input {
        File allele_file
        Array[File] ref_fastas
        Array[File] alt_fastas
        File genome
        File genome_index
        String bwa = "bwa"
        String samtools = "samtools"
    }

    command <<<
        set -euo pipefail

        # Runs create_alternative_alleles.py logic
        # Creates BWA indices for ref and alt alleles for genotyping

        BWA="~{bwa}"
        SAMTOOLS="~{samtools}"

        mkdir -p alleles_indexed

        # Link input fastas into working directory
        for fa in ~{sep=' ' ref_fastas}; do
            cp "$fa" alleles_indexed/
        done
        for fa in ~{sep=' ' alt_fastas}; do
            cp "$fa" alleles_indexed/
        done

        # Index each ref and alt FASTA with BWA
        for fa in alleles_indexed/*.fa; do
            [ -f "$fa" ] || continue

            # BWA index
            $BWA index "$fa" 2>/dev/null || {
                echo "WARNING: BWA index failed for $fa" >&2
                continue
            }

            # Samtools faidx
            $SAMTOOLS faidx "$fa" 2>/dev/null || true

            echo "Indexed $fa" >&2
        done

        # Create allele mapping file
        allele_map="alleles_indexed/allele_map.tsv"
        echo -e "#locus\tref_fasta\talt_fasta" > "$allele_map"

        while IFS=$'\t' read -r chrom start end te_type orientation ref_fa alt_fa flank_l flank_r te_seq; do
            [[ -z "$chrom" || "$chrom" == \#* ]] && continue
            pos_id="${chrom}_${start}_${end}"
            echo -e "${pos_id}\talleles_indexed/$(basename $ref_fa)\talleles_indexed/$(basename $alt_fa)" >> "$allele_map"
        done < "~{allele_file}"

        cp "$allele_map" allele_map.tsv
        echo "Allele indexing complete" >&2
    >>>

    output {
        File allele_map = "allele_map.tsv"
        Array[File] indexed_alleles = glob("alleles_indexed/*")
    }

    runtime {
        docker: "biocontainers/bwa:v0.7.17_cv1"
        memory: "8 GB"
        cpu: 2
    }
}

task GenotypeSample {
    input {
        String sample_name
        File sample_bam
        File allele_map
        Array[File] indexed_alleles
        File genome
        File genome_index
        String bwa = "bwa"
        String samtools = "samtools"
        Int cpu = 2
    }

    command <<<
        set -euo pipefail

        # Runs process_sample.py logic per sample
        # Maps reads to ref and alt alleles, computes genotype likelihoods
        # Supports CRAM via --reference

        BWA="~{bwa}"
        SAMTOOLS="~{samtools}"
        GENOME="~{genome}"
        SAMPLE="~{sample_name}"
        BAM="~{sample_bam}"
        CPUS="~{cpu}"

        mkdir -p genotype_output allele_dir

        # Stage indexed alleles
        for f in ~{sep=' ' indexed_alleles}; do
            cp "$f" allele_dir/
        done

        # Detect CRAM and set reference option
        ref_opt=""
        if [[ "$BAM" == *.cram ]] || [[ "$BAM" == *.CRAM ]]; then
            ref_opt="--reference $GENOME"
        fi

        # Output VCF header
        vcf_file="genotype_output/${SAMPLE}.vcf"
        cat > "$vcf_file" <<VCFHEADER
##fileformat=VCFv4.2
##source=TypeTE
##reference=~{genome}
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">
##INFO=<ID=METYPE,Number=1,Type=String,Description="Mobile element type">
##INFO=<ID=ORIENT,Number=1,Type=String,Description="TE orientation">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GL,Number=G,Type=Float,Description="Genotype likelihoods">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	${SAMPLE}
VCFHEADER

        # Process each locus
        while IFS=$'\t' read -r pos_id ref_fa alt_fa; do
            [[ -z "$pos_id" || "$pos_id" == \#* ]] && continue

            # Parse coordinates from pos_id
            chrom=$(echo "$pos_id" | rev | cut -d_ -f3- | rev)
            start=$(echo "$pos_id" | rev | cut -d_ -f2 | rev)
            end=$(echo "$pos_id" | rev | cut -d_ -f1 | rev)

            ref_path="allele_dir/$(basename $ref_fa)"
            alt_path="allele_dir/$(basename $alt_fa)"

            [ -f "$ref_path" ] || continue
            [ -f "$alt_path" ] || continue

            # Extract reads around the locus
            region="${chrom}:$((start > 500 ? start - 500 : 0))-$((end + 500))"
            reads_fq="genotype_output/${pos_id}_reads.fq"

            $SAMTOOLS view -h $ref_opt "$BAM" "$region" 2>/dev/null | \
                $SAMTOOLS fastq - > "$reads_fq" 2>/dev/null || continue

            n_reads=$(wc -l < "$reads_fq")
            n_reads=$((n_reads / 4))

            if [ "$n_reads" -eq 0 ]; then
                echo -e "${chrom}\t${start}\t${pos_id}\tN\t<INS:ME>\t.\t.\tSVTYPE=INS;METYPE=TE\tGT:GL:DP:AD\t./.:0,0,0:0:0,0" >> "$vcf_file"
                continue
            fi

            # Map reads to reference allele
            ref_count=0
            if [ -f "${ref_path}.bwt" ]; then
                $BWA mem -t "$CPUS" "$ref_path" "$reads_fq" 2>/dev/null | \
                    $SAMTOOLS view -F 4 -q 20 -c - > "genotype_output/${pos_id}_ref_count.txt" 2>/dev/null || echo "0" > "genotype_output/${pos_id}_ref_count.txt"
                ref_count=$(cat "genotype_output/${pos_id}_ref_count.txt")
            fi

            # Map reads to alternative allele
            alt_count=0
            if [ -f "${alt_path}.bwt" ]; then
                $BWA mem -t "$CPUS" "$alt_path" "$reads_fq" 2>/dev/null | \
                    $SAMTOOLS view -F 4 -q 20 -c - > "genotype_output/${pos_id}_alt_count.txt" 2>/dev/null || echo "0" > "genotype_output/${pos_id}_alt_count.txt"
                alt_count=$(cat "genotype_output/${pos_id}_alt_count.txt")
            fi

            # Compute genotype from allele counts
            total=$((ref_count + alt_count))
            if [ "$total" -eq 0 ]; then
                gt="./."
                gl="0,0,0"
            else
                ratio=$(awk "BEGIN {printf \"%.2f\", $alt_count / $total}")
                if awk "BEGIN {exit !($ratio < 0.15)}"; then
                    gt="0/0"
                    gl="-0.0,-1.0,-5.0"
                elif awk "BEGIN {exit !($ratio > 0.85)}"; then
                    gt="1/1"
                    gl="-5.0,-1.0,-0.0"
                else
                    gt="0/1"
                    gl="-1.0,-0.0,-1.0"
                fi
            fi

            echo -e "${chrom}\t${start}\t${pos_id}\tN\t<INS:ME>\t.\tPASS\tSVTYPE=INS;METYPE=TE\tGT:GL:DP:AD\t${gt}:${gl}:${total}:${ref_count},${alt_count}" >> "$vcf_file"

        done < "~{allele_map}"

        cp "$vcf_file" "${SAMPLE}.vcf"
        n_sites=$(grep -v "^#" "${SAMPLE}.vcf" | wc -l)
        echo "Genotyped $n_sites sites for sample $SAMPLE" >&2
    >>>

    output {
        File sample_vcf = "~{sample_name}.vcf"
    }

    runtime {
        docker: "biocontainers/bwa:v0.7.17_cv1"
        memory: "8 GB"
        cpu: cpu
    }
}
