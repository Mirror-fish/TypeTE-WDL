version 1.0

import "tasks/common.wdl" as Common
import "tasks/parse_vcf.wdl" as ParseVCFTask
import "tasks/make_list.wdl" as MakeListTask
import "tasks/split_file.wdl" as SplitFileTask
import "tasks/extract_reads.wdl" as ExtractReadsTask
import "tasks/identify_mei.wdl" as IdentifyMEITask
import "tasks/assemble_orient.wdl" as AssembleOrientTask
import "tasks/create_input.wdl" as CreateInputTask
import "tasks/genotype.wdl" as GenotypeTask
import "tasks/merge_vcf.wdl" as MergeVCFTask

workflow TypeTE_NRef {
    input {
        # Core inputs
        File vcf_file
        File bam_table
        String bam_path
        File genome
        File genome_index
        File rm_track
        File rm_fasta
        String project_name
        String output_dir

        # Parameters with defaults
        Int individual_nb = 1
        Int cpu = 3
        Int window_size = 250
        Int flank_size = 500

        # Tool paths
        String samtools = "samtools"
        String bedtools = "bedtools"
        String bwa = "bwa"
        String spades_dir
        String minia_dir
        String cap3_dir
        String blast_dir
        String bgzip = "bgzip"
        String tabix = "tabix"
        String parallel = "parallel"

        # TE library
        String te_dir
        File te_list
        String repbase_dir
    }

    # Step 1: Parse VCF to extract MEI coordinates
    call ParseVCFTask.ParseVCF {
        input:
            vcf_file = vcf_file,
            project_name = project_name,
            output_dir = output_dir + "/parsed_vcf"
    }

    # Step 2: Create list joining individuals with MEI coordinates
    call MakeListTask.MakeList {
        input:
            bam_table = bam_table,
            input_table = ParseVCF.input_table
    }

    # Step 3: Split file list into chunks by individual
    call SplitFileTask.SplitFile {
        input:
            file_list = MakeList.file_list,
            individual_nb = individual_nb
    }

    # Step 4: Extract reads in parallel (scatter over split files)
    scatter (split_file in SplitFile.split_files) {
        call ExtractReadsTask.ExtractReads {
            input:
                genome = genome,
                genome_index = genome_index,
                bam_table = bam_table,
                split_file = split_file,
                bam_path = bam_path,
                output_path = output_dir + "/extracted_reads",
                window_size = window_size,
                samtools = samtools
        }
    }

    # Step 5: Identify MEI from RepeatMasker track
    call IdentifyMEITask.IdentifyMEI {
        input:
            locus_list = ParseVCF.input_table,
            output_dir = output_dir + "/identify_mei",
            rm_track = rm_track,
            project_igv_dir = output_dir + "/extracted_reads",
            samtools = samtools,
            bedtools = bedtools
    }

    # Step 6: Assemble reads and determine TE orientation
    call AssembleOrientTask.AssembleAndOrient {
        input:
            read_dir = output_dir + "/extracted_reads",
            genome = genome,
            genome_index = genome_index,
            te_dir = te_dir,
            te_list = te_list,
            spades_dir = spades_dir,
            minia_dir = minia_dir,
            cap3_dir = cap3_dir,
            blast_dir = blast_dir,
            cpu = cpu,
            samtools = samtools,
            bedtools = bedtools,
            bwa = bwa,
            parallel = parallel
    }

    # Step 7: Create genotyping input (allele definitions)
    call CreateInputTask.CreateInput {
        input:
            input_table = ParseVCF.input_table,
            prediction_file = AssembleAndOrient.prediction_file,
            repbase_dir = repbase_dir,
            full_length_fasta = AssembleAndOrient.full_length_fasta,
            genome = genome,
            genome_index = genome_index,
            bedtools = bedtools,
            rm_fasta = rm_fasta,
            flank_size = flank_size
    }

    # Step 8: Create indexed allele references
    call GenotypeTask.CreateAlleles {
        input:
            allele_file = CreateInput.allele_file,
            ref_fastas = CreateInput.ref_fastas,
            alt_fastas = CreateInput.alt_fastas,
            genome = genome,
            genome_index = genome_index,
            bwa = bwa,
            samtools = samtools
    }

    # Step 9: Genotype each sample in parallel
    # Read sample info from bam_table
    Array[Pair[String, String]] sample_pairs = read_map(bam_table)

    scatter (sample_pair in sample_pairs) {
        call GenotypeTask.GenotypeSample {
            input:
                sample_name = sample_pair.left,
                sample_bam = sample_pair.right,
                allele_map = CreateAlleles.allele_map,
                indexed_alleles = CreateAlleles.indexed_alleles,
                genome = genome,
                genome_index = genome_index,
                bwa = bwa,
                samtools = samtools,
                cpu = cpu
        }
    }

    # Step 10: Merge individual VCFs into project-level VCF
    call MergeVCFTask.MergeVCF {
        input:
            sample_vcfs = GenotypeSample.sample_vcf,
            project_name = project_name,
            bgzip = bgzip,
            tabix = tabix
    }

    output {
        File input_table = ParseVCF.input_table
        File file_list = MakeList.file_list
        Array[File] split_files = SplitFile.split_files
        File position_and_te = IdentifyMEI.position_and_te
        File prediction_file = AssembleAndOrient.prediction_file
        File full_length_fasta = AssembleAndOrient.full_length_fasta
        File partial_fasta = AssembleAndOrient.partial_fasta
        File allele_file = CreateInput.allele_file
        File allele_map = CreateAlleles.allele_map
        Array[File] sample_vcfs = GenotypeSample.sample_vcf
        File merged_vcf = MergeVCF.merged_vcf
    }

    meta {
        description: "TypeTE Non-Reference MEI insertion genotyping pipeline"
        author: "TypeTE"
        version: "1.0"
    }
}
