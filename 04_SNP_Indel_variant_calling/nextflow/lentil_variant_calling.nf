nextflow.enable.dsl=2

/*
 * Lentil variant calling: reads -> marked BAMs -> gVCFs -> GenomicsDB -> joint VCFs -> merged VCF
 */

/*
 * =========================
 * BASE DIRECTORY
 * =========================
 */

def baseDir = workflow.projectDir

/*
 * =========================
 * INPUTS
 * =========================
 */

params.reads        = "${baseDir}/fastp/*_{1,2}.clean.fastq.gz"
params.index        = "${baseDir}/reference/Lcu.2RBY.chromosomes.fa"
params.intervals    = "${baseDir}/reference/intervals/*.interval_list"

/*
 * =========================
 * OUTPUT STRUCTURE
 * =========================
 */

params.outdir       = "${baseDir}/results"
params.dedup        = "${params.outdir}/alignments/marked_duplicates"
params.gvcf_dir     = "${baseDir}/gvcfs"
params.genomics_db  = "${params.outdir}/genomics_db/shards"
params.joint        = "${params.outdir}/joint_genotyping"
params.merged       = "${params.outdir}/joint_genotyping/merged"

/*
 * =========================
 * GENERAL SETTINGS
 * =========================
 */

params.vcf_prefix   = "Lentil_238"
params.import_chunk = 5000000     // bp per GenomicsDB partition / GenotypeGVCFs piece
params.db_mode      = "create"    // or "update"


workflow {

        /*
         * =========================
         * INPUT CHANNELS
         * =========================
         */

        intervals_ch = Channel.fromPath(params.intervals)
                .map { file ->
                        def id = file.simpleName.tokenize('-')[0]
                        tuple(id, file)
                }

        ref_index = file(params.index + ".*")

        /*
         * =========================
         * ALIGNMENT + MARK DUPLICATES
         * (only for samples without a published marked BAM)
         * =========================
         */

        reads_ch = Channel.fromFilePairs(params.reads)
                .filter { id, reads -> !file("${params.dedup}/${id}.marked.bam").exists() }
                .map { id, reads -> tuple(id, reads[0], reads[1]) }

        mapped = mapping(reads_ch, ref_index)

        new_bams = mark_duplicates(mapped)
                .map { id, bam, csi, metrics -> tuple(id, bam, csi) }

        existing_bams = Channel.fromPath("${params.dedup}/*.marked.bam")
                .map { bam -> tuple(bam.name.replace('.marked.bam', ''), bam, file("${bam}.csi")) }

        marked_bam = new_bams.mix(existing_bams)

        /*
         * =========================
         * HAPLOTYPE CALLER
         * (only for sample x interval pairs without a gVCF in gvcf_dir)
         * =========================
         */

        marked_with_intervals = marked_bam.combine(intervals_ch)
                .filter { id, bam, csi, interval_id, interval_file ->
                        !file("${params.gvcf_dir}/${id}.${interval_id}.round1.g.vcf").exists()
                }

        existing_gvcf = Channel.fromPath("${params.gvcf_dir}/*.round1.g.vcf")
                .map { g ->
                        def (id, interval_id) = g.name.tokenize('.')
                        tuple(id, interval_id, g, file("${g}.idx"))
                }

        gvcf = haplotype_caller(marked_with_intervals, ref_index).mix(existing_gvcf)

        /*
         * =========================
         * GROUP GVCFs BY INTERVAL
         * =========================
         */

        gvcf_by_interval = gvcf
                .map { id, interval_id, gvcf_file, idx -> tuple(interval_id, gvcf_file, idx) }
                .groupTuple()
                .join(intervals_ch)
                .map { interval_id, gvcfs, idxs, interval_file -> tuple(interval_id, gvcfs, idxs, interval_file) }
                // intervals whose joint VCF already exists need no import or genotyping
                .filter { interval_id, gvcfs, idxs, interval_file ->
                        !file("${params.joint}/${params.vcf_prefix}.${interval_id}.round1.vcf").exists()
                }

        /*
         * =========================
         * GENOMICSDB IMPORT
         * (emits the workspace and the split interval list it was built with)
         * =========================
         */

        genomicsdb_ready = genomicsdb_import(gvcf_by_interval)

        /*
         * =========================
         * JOINT CALLING
         * (existing VCFs in results/joint_genotyping are reused)
         * =========================
         */

        existing_vcf = Channel.fromPath("${params.joint}/${params.vcf_prefix}.*.round1.vcf")
                .map { v -> tuple(v.name.tokenize('.')[1], v, file("${v}.idx")) }

        genotyped = genotype_gvcfs(genomicsdb_ready, ref_index).mix(existing_vcf)

        /*
         * =========================
         * FINAL MERGE (ORDERED IN SHELL)
         * =========================
         */

        vcf_files_ch = genotyped
                .map { interval_id, vcf, idx -> tuple(vcf, idx) }
                .collect()

        concat_vcfs(vcf_files_ch)
}


process mapping {

        tag "$id"

        container 'oras://community.wave.seqera.io/library/bcftools_bwa_fastp_gatk4_samtools:0fe683a5007bf05c'

        input:
        tuple val(id), path(r1), path(r2)
        path(ref_index_files)

        output:
        tuple val(id),
                path("${id}.sorted.bam"),
                path("${id}.sorted.bam.csi")

        script:
        """
        echo "Mapping sample ${id}"

        bwa mem \
                -t 16 \
                -R "@RG\\tID:${id}\\tSM:${id}\\tPL:ILLUMINA\\tLB:${id}\\tPU:${id}" \
                ${params.index} \
                ${r1} \
                ${r2} | \
        samtools sort \
                -@ 16 \
                -o ${id}.sorted.bam

        samtools index -c ${id}.sorted.bam

        echo "Finished mapping: ${id}"
        """
}

process mark_duplicates {

        tag "$id"

        container 'oras://community.wave.seqera.io/library/bcftools_bwa_fastp_gatk4_samtools:0fe683a5007bf05c'

        publishDir "${params.dedup}", mode: 'copy'

        input:
        tuple val(id), path(bam), path(csi)

        output:
        tuple val(id),
                path("${id}.marked.bam"),
                path("${id}.marked.bam.csi"),
                path("${id}.dup_metrics.txt")

        script:
        """
        echo "Marking duplicates for ${id}"

        mkdir -p tmp

        gatk --java-options "-Xmx48g" MarkDuplicates \
                -I ${bam} \
                -O ${id}.marked.bam \
                -M ${id}.dup_metrics.txt \
                --CREATE_INDEX false \
                --VALIDATION_STRINGENCY SILENT \
                --TMP_DIR tmp

        samtools index -c ${id}.marked.bam

        echo "Finished duplicate marking for ${id}"
        """
}

process haplotype_caller {

        tag "${id}_${interval_id}"

        container 'oras://community.wave.seqera.io/library/bcftools_bwa_fastp_gatk4_samtools:0fe683a5007bf05c'

        publishDir "${params.gvcf_dir}", mode: 'link'

        input:
        tuple val(id), path(marked_bam), path(csi), val(interval_id), path(interval_file)
        path(ref_index)

        output:
        tuple val(id), val(interval_id),
                path("${id}.${interval_id}.round1.g.vcf"),
                path("${id}.${interval_id}.round1.g.vcf.idx")

        script:
        """
        echo "Running HaplotypeCaller for ${id} on interval ${interval_id}"

        gatk --java-options "-Xmx4g" HaplotypeCaller \
                -R ${params.index} \
                -I ${marked_bam} \
                -L ${interval_file} \
                -O ${id}.${interval_id}.round1.g.vcf \
                -ERC GVCF \
                --native-pair-hmm-threads 8

        gatk IndexFeatureFile \
                -I ${id}.${interval_id}.round1.g.vcf

        echo "Finished HaplotypeCaller for ${id} on interval ${interval_id}"
        """
}

process genomicsdb_import {

        tag "$interval_id"

        container 'oras://community.wave.seqera.io/library/bcftools_bwa_fastp_gatk4_samtools:0fe683a5007bf05c'

        publishDir "${params.genomics_db}", mode: 'copy'

        input:
        tuple val(interval_id), path(gvcfs), path(idxs), path(interval_file)

        output:
        tuple val(interval_id),
                path("genomicsdb_${interval_id}"),
                path("${interval_id}.split.interval_list")

        script:

        def local_workspace = "genomicsdb_${interval_id}"
        def existing_workspace = "${params.genomics_db}/genomicsdb_${interval_id}"

        def vcf_args = gvcfs.collect { "-V ${it}" }.join(" ")

        // split the interval into params.import_chunk bp pieces (one GenomicsDB partition each)
        def split_cmd = "awk -v c=${params.import_chunk} 'BEGIN{OFS=\"\\t\"} /^@/{print; next} {for (s=\$2; s<=\$3; s+=c) {e=s+c-1; if (e>\$3) e=\$3; print \$1,s,e,\$4,\$5}}' ${interval_file} > ${interval_id}.split.interval_list"

        if (params.db_mode == 'update') {

                """
                echo "Updating GenomicsDB for interval ${interval_id}"

                ${split_cmd}

                gatk --java-options "-Xmx6g" GenomicsDBImport \
                        --genomicsdb-update-workspace-path ${existing_workspace} \
                        --batch-size 50 \
                        --max-num-intervals-to-import-in-parallel ${task.cpus} \
                        --genomicsdb-shared-posixfs-optimizations \
                        --tmp-dir . \
                        ${vcf_args}

                echo "Finished updating ${interval_id}"
                ln -s ${existing_workspace} ${local_workspace}
                """
        }
        else {

                """
                echo "Creating GenomicsDBImport for interval ${interval_id}"

                ${split_cmd}

                gatk --java-options "-Xmx6g" GenomicsDBImport \
                        --genomicsdb-workspace-path ${local_workspace} \
                        --batch-size 50 \
                        -L ${interval_id}.split.interval_list \
                        --interval-merging-rule OVERLAPPING_ONLY \
                        --max-num-intervals-to-import-in-parallel ${task.cpus} \
                        --genomicsdb-shared-posixfs-optimizations \
                        --tmp-dir . \
                        ${vcf_args}

                echo "Finished GenomicsDBImport for ${interval_id}"
                """
        }
}

process genotype_gvcfs {

        tag "$interval_id"

        container 'oras://community.wave.seqera.io/library/bcftools_bwa_fastp_gatk4_samtools:0fe683a5007bf05c'

        publishDir "${params.joint}", mode: 'copy'

        input:
        tuple val(interval_id), path(genomicsdb_workspace), path(interval_file)
        path(ref_index)   // staged like in haplotype_caller so the reference folder is visible in the container

        output:
        tuple val(interval_id),
                path("${params.vcf_prefix}.${interval_id}.round1.vcf"),
                path("${params.vcf_prefix}.${interval_id}.round1.vcf.idx")

        script:
        def xmx = ((task.memory.toGiga() / task.cpus) * 0.5) as int   // per parallel GenotypeGVCFs; rest for GenomicsDB native memory

        """
        echo "Genotyping interval ${interval_id}"

        # one GenotypeGVCFs per piece (same pieces as the GenomicsDB partitions), ${task.cpus} at a time;
        # each piece is a fresh process, so memory does not build up across the interval
        awk '/^@/{h=h \$0 "\\n"; next} {n++; f=sprintf("piece_%03d.interval_list", n); printf "%s%s\\n", h, \$0 > f; close(f)}' ${interval_file}

        ls piece_*.interval_list | xargs -P ${task.cpus} -I{} sh -c 'gatk --java-options "-Xmx${xmx}g" GenotypeGVCFs \
                -R ${params.index} \
                -V gendb://${genomicsdb_workspace} \
                -L {} \
                --only-output-calls-starting-in-intervals \
                --genomicsdb-shared-posixfs-optimizations \
                --tmp-dir . \
                -O {}.vcf > {}.log 2>&1'

        bcftools concat -Ov -o ${params.vcf_prefix}.${interval_id}.round1.vcf piece_*.interval_list.vcf

        gatk IndexFeatureFile \
                -I ${params.vcf_prefix}.${interval_id}.round1.vcf

        rm -f piece_*.vcf piece_*.vcf.idx

        echo "Done interval ${interval_id}"
        """
}

process concat_vcfs {

        tag "final_cohort_merge"

        container 'oras://community.wave.seqera.io/library/bcftools_bwa_fastp_gatk4_samtools:0fe683a5007bf05c'

        publishDir "${params.merged}", mode: 'copy'

        input:
        path(vcf_pairs)

        output:
        tuple path("${params.vcf_prefix}.merged.raw.round1.vcf.gz"),
                path("${params.vcf_prefix}.merged.raw.round1.vcf.gz.csi")

        script:
        """
        echo "Merging VCFs"

        ls *.vcf | sort -V > vcfs.list

        bcftools concat -Oz \
                -o ${params.vcf_prefix}.merged.raw.round1.vcf.gz \
                -f vcfs.list

        echo "Indexing final VCF"

        bcftools index --csi ${params.vcf_prefix}.merged.raw.round1.vcf.gz
        """
}

