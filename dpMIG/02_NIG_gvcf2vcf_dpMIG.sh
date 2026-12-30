#!/bin/bash

# パイプの途中で失敗したコマンドも検知できるようにする
set -o pipefail

#######################################
# 0. ソフトウェア実行用関数の定義（保守・アップデート用）
#######################################
# バージョンやパスが変わった場合はここを変更

run_gatk() { singularity exec /usr/local/biotools/g/gatk4:4.6.2.0--py310hdfd78af_0 gatk --java-options "-Xmx${JAVA_MEM_MB}m" "$@"; }
run_picard() { singularity exec /usr/local/biotools/p/picard:3.4.0--hdfd78af_0 picard "-Xmx${JAVA_MEM_MB}m" "$@"; }
run_samtools() { singularity exec /usr/local/biotools/s/samtools:1.23.1--ha83d96e_0 samtools "$@"; }
run_bcftools() { singularity exec /usr/local/biotools/b/bcftools:1.22--h3a4d415_1 bcftools "$@"; }

# Javaのメモリ上限 (MB)：ジョブに割り当てられたメモリの8割
# 残りの2割は、Java以外の部分（GenomicsDBのライブラリなど）が使う
# sbatch の --mem-per-cpu と --cpus-per-task を変更すれば、自動で変わる
JAVA_MEM_MB=$(( ${SLURM_MEM_PER_CPU:-16384} * ${SLURM_CPUS_PER_TASK:-1} * 80 / 100 ))

#######################################
# 1．オプションの設定
#######################################
#デフォルト値
MODE="setup"
IN_DIRS=()
OUT_DIR=""
STEP="all"
REF_FILE=""
PARTITION="epyc"
INCLUDE_NON_VARIANT="false"   # true の場合、変異のないサイトも raw VCF に出力する

VALID_STEPS="all genomicsdbimport genotypegvcfs concatenate calculate_threshold gatk_filtering"

usage() {
    echo "Usage: $0 -o <out_dir> [options]"
    echo ""
    echo "Options:"
    echo "  -i, --input <dir>         Input gvcf directory(s)"
    echo "  -o, --output <dir>        Output directory (required)"
    echo "  -r, --reference <fasta>   Reference fasta file"
    echo "  -p, --partition <name>    SLURM partition to use(epyc/rome/medium). Default is 'epyc'."
    echo "  -v, --virtual-env <path>  Path to Python virtual environment for threshold calculation."
    echo "  --py, --python-script <path> Path to Python script directory for threshold calculation."
    echo "  --include-non-variant-sites  Also output non-variant sites to the raw VCF (steps 'all'/'genotypegvcfs')."
    echo "  -s, --step <step>         Step to execute. Default is 'all'."
    echo "                            Valid steps: ${VALID_STEPS}"
    echo "  -m, --mode <mode>         Internal use for SLURM job submission."
    echo "  -h, --help                Show this help message"
    exit 1
}

require_arg() {
    local opt="$1"
    local value="$2"
    if [[ -z "${value}" || "${value}" == -* ]]; then
        echo "Error: ${opt} requires a non-empty value." >&2
        usage
    fi
}

#オプション設定
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--input)
            require_arg "$1" "$2"; IN_DIRS+=("$2"); shift 2 ;;
        -o|--output)
            require_arg "$1" "$2"; OUT_DIR="$2"; shift 2 ;;
        -r|--reference)
            require_arg "$1" "$2"; REF_FILE="$2"; shift 2 ;;
        -p|--partition)
            require_arg "$1" "$2"; PARTITION="$2"; shift 2 ;;
        -s|--step)
            require_arg "$1" "$2"; STEP="$2"; shift 2 ;;
        -v|--virtual-env)
            require_arg "$1" "$2"; virtual_env_py="$2"; shift 2 ;;
        --py|--python-script|-py)
            require_arg "$1" "$2"; python_script="$2"; shift 2 ;;
        -m|--mode)
            require_arg "$1" "$2"; MODE="$2"; shift 2 ;;
        --include-non-variant-sites)
            INCLUDE_NON_VARIANT="true"; shift ;;
        -h|--help)      usage ;;
        *) echo "ERROR: Invalid option '$1'." >&2; usage ;;
    esac
done

#オプションが指定されていない際のエラー処理
: "${OUT_DIR:?Error: -o or --output is required.}"

if [[ ! " $VALID_STEPS " =~ " $STEP " ]]; then
    echo "Error: Invalid step '$STEP'." >&2
    echo "Valid steps are: $VALID_STEPS" >&2
    exit 1
fi

#各ステップで必要なオプションのチェック
if [[ "$MODE" == "setup" ]]; then
    if [[ "$STEP" == "all" || "$STEP" == "genomicsdbimport" || "$STEP" == "genotypegvcfs" ]]; then
        if [ ${#IN_DIRS[@]} -eq 0 ]; then
            echo "Error: -i or --input is required for step '$STEP'." >&2
            exit 1
        fi
    fi

    if [[ "$STEP" == "all" || "$STEP" == "genomicsdbimport" || "$STEP" == "genotypegvcfs" || "$STEP" == "concatenate" ]]; then
        : "${REF_FILE:?Error: -r or --reference is required.}"
    fi
elif [[ "$MODE" == "genotype" || "$MODE" == "merge_bam" ]]; then
    : "${REF_FILE:?Error: -r or --reference is required for genotype mode.}"
fi

# calculate_thresholdステップで必要なオプションのチェック
if [[ "$STEP" == "all" || "$STEP" == "calculate_threshold" ]]; then
    : "${virtual_env_py:?Error: -v or --virtual-env is required for calculate_threshold step.}"
    : "${python_script:?Error: --py or --python-script is required for calculate_threshold step.}"
fi

# スクリプト自身の絶対パスを取得
SCRIPT_PATH=$(realpath "$0")

#######################################
# 2. 共通変数の作成
#######################################
IN_DIR_NAMES=$(for d in "${IN_DIRS[@]}"; do basename "$d"; done | tr '\n' ' ' | sed 's/ $//')  # 複数ディレクトリのbasenameをスペース区切りで

# 各種ディレクトリへのパス
log="$OUT_DIR/log"
error="$OUT_DIR/error"
output_genomicsdbimport="$OUT_DIR/genomicsdb"
output_genotypegvcfs="$OUT_DIR/rawvcf"
samplelist_dir="$OUT_DIR/intermediate/samplelists"
chrlist_dir="$OUT_DIR/intermediate/chrlists"
combined_gvcf_dir="$OUT_DIR/combined_gvcf"
gatk_filtering_dir="$OUT_DIR/gatk_filtered_vcf"
snp_count_dir="$OUT_DIR/snp_counts"

#共通変数の設定
if [[ -n "$REF_FILE" ]]; then
    chrlist="${chrlist_dir}/$(basename "${REF_FILE}" .fna).txt"
else
    chrlist="${chrlist_dir}/chrlist.txt"
fi
samplemap="${samplelist_dir}/sample_map_gvcf2vcf.txt"
merge_bam_list="${samplelist_dir}/merge_bam_list.txt"   # BAMの結合が必要な個体のリスト（個体名とBAMのパスをタブ区切り）
merged_bam_dir="$OUT_DIR/intermediate/merged_bam"

# sbatch に渡す追加オプション
sbatch_extra_args=()
if [[ -n "$REF_FILE" ]]; then
    sbatch_extra_args+=(--reference "$REF_FILE")
fi
if [[ -n "$virtual_env_py" ]]; then
    sbatch_extra_args+=(--virtual-env "$virtual_env_py")
fi
if [[ -n "$python_script" ]]; then
    sbatch_extra_args+=(--python-script "$python_script")
fi
if [[ "$INCLUDE_NON_VARIANT" == "true" ]]; then
    sbatch_extra_args+=(--include-non-variant-sites)
fi


#######################################
# 3. モード別の処理分岐
#######################################
case "$MODE" in
    ###################################
    # [setup]準備とジョブ投入
    ###################################
    setup)
        echo "=== [Setup] Starting Pipeline for ${IN_DIRS} (Step: ${STEP}) ==="

        if [[ -d "$error" || -d "$log" ]] && [[ "$STEP" == "all" ]]; then
            echo "Cleaning up old error and logs of this script..."
            #このスクリプトが作成したファイルだけを削除する（同じ出力先にある fastq2gvcf のログは残す）
            rm -f "$log"/merge_bam_*.log "$log"/genotype_*.log "$log"/concatenate_vcf.log "$log"/calculate_threshold.log "$log"/gatk_filtering.log \
                  "$error"/merge_bam_* "$error"/genomicsdbimport_* "$error"/genotypegvcfs_* "$error"/concatenate_vcf "$error"/calculate_threshold "$error"/gatk_filtering_*
        fi

        #各種ディレクトリの作成
        mkdir -p "$OUT_DIR" "$log" "$error" \
                 "$output_genomicsdbimport" "$output_genotypegvcfs" \
                 "$samplelist_dir" "$chrlist_dir" "$combined_gvcf_dir" "$gatk_filtering_dir" "$snp_count_dir"
        
        if [[ "$STEP" == "all" || "$STEP" == "genomicsdbimport" || "$STEP" == "genotypegvcfs" ]]; then
            #gvcfファイルの一覧（個体名、実際のパス、見つかったパス）の作成
            #同じファイルが複数の経路で見つかった場合は1つにまとめ、このスクリプトが作成したgvcfは除く
            gvcf_table="${samplelist_dir}/gvcf_table_gvcf2vcf.txt"
            combined_real=$(realpath "$combined_gvcf_dir")
            find -L "${IN_DIRS[@]}" -type f -name "*.g.vcf.gz" | sort | while IFS= read -r gvcf; do
                gvcf_real=$(realpath "$gvcf")
                [[ "$gvcf_real" == "$combined_real"/* ]] && continue
                printf '%s\t%s\t%s\n' "$(basename "$gvcf" .g.vcf.gz)" "$gvcf_real" "$gvcf"
            done | awk -F '\t' '!seen[$1 FS $2]++' > "${gvcf_table}"

            #サンプルリストの作成
            samplelist=${samplelist_dir}/sample_list_gvcf2vcf.txt
            cut -f 1 "${gvcf_table}" | sort -u > "${samplelist}"
            if [ ! -s "${samplelist}" ]; then
                echo "Error: No *.g.vcf.gz files found in: ${IN_DIRS[*]}" >&2
                exit 1
            fi
        fi

        if [[ "$STEP" == "all" || "$STEP" == "genomicsdbimport" ]]; then
            #samplemapの作成
            #gvcfが1つの個体はそのファイルを使う
            #複数ある個体は、gvcfではなく元のBAMを結合して変異を検出し直したgvcfを使う（merge_bam で作成）
            echo "Creating sample map..."
            : > "${samplemap}"
            : > "${merge_bam_list}"
            missing_bam=0
            while IFS= read -r ID; do
                mapfile -t gvcfs < <(awk -F '\t' -v id="$ID" '($1 "") == (id "") {print $2}' "${gvcf_table}")
                if [ ${#gvcfs[@]} -eq 1 ]; then
                    gvcfpath=$(awk -F '\t' -v id="$ID" '($1 "") == (id "") {print $3}' "${gvcf_table}")
                else
                    echo "  ${ID}: ${#gvcfs[@]} gVCF files found. Their BAM files will be merged."
                    bams=()
                    for gvcf in "${gvcfs[@]}"; do
                        #fastq2gvcf の出力先では、gvcf/ と同じ階層の intermediate/bam/ に最終BAMがある
                        bam_dir="$(dirname "$(dirname "$gvcf")")/intermediate/bam"
                        bam=""
                        for f in "${bam_dir}/${ID}_merged_sorted_mkdup.bam" "${bam_dir}/${ID}_sorted_mkdup.bam"; do
                            #両方ある場合は新しいほうを使う
                            if [[ -s "$f" ]] && [[ -z "$bam" || "$f" -nt "$bam" ]]; then bam="$f"; fi
                        done
                        if [[ -z "$bam" ]]; then
                            echo "Error: BAM file for ${gvcf} not found in ${bam_dir}" >&2
                            missing_bam=$((missing_bam + 1))
                        else
                            bams+=("$bam")
                        fi
                    done
                    (IFS=$'\t'; echo "${ID}"$'\t'"${bams[*]}") >> "${merge_bam_list}"
                    gvcfpath="${combined_gvcf_dir}/${ID}.g.vcf.gz"
                fi
                printf '%s\t%s\n' "${ID}" "${gvcfpath}" >> "${samplemap}"
            done < "${samplelist}"

            if [ "$missing_bam" -gt 0 ]; then
                echo "Error: ${missing_bam} BAM file(s) required for merging were not found. No jobs were submitted." >&2
                echo "Run the fastq2gvcf script with all FASTQ files of the individual in one input directory, and use only that gVCF." >&2
                exit 1
            fi
        fi

        if [[ -n "$REF_FILE" ]]; then
            #染色体リストの作成
            grep ">" "${REF_FILE}" | sed 's/>//' | awk '{print $1}' > "${chrlist}"
            TOTAL_CHRS=$(wc -l < "${chrlist}")
            echo "Total Chromosomes: ${TOTAL_CHRS}"
        else
            if [[ "$STEP" == "genotype" || "$STEP" == "concatenate" || "$STEP" == "all" ]]; then
                echo "Error: --reference is required to build chrlist for step '$STEP'." >&2
                exit 1
            fi
        fi

        #ジョブの投入
        #同じ個体のBAMの結合と変異の再検出（必要な個体がある場合のみ）
        dependency_merge=""
        if [[ "$STEP" == "all" || "$STEP" == "genomicsdbimport" ]] && [[ -s "${merge_bam_list}" ]]; then
            job_id_merge=$(sbatch --parsable \
                --job-name="mergebam_${IN_DIR_NAMES}" \
                --partition=${PARTITION} --mem-per-cpu=8G --cpus-per-task=1 --time=0-06:00:00 \
                --array=1-$(wc -l < "${merge_bam_list}") \
                --output="/dev/null" --error="/dev/null" \
                "$SCRIPT_PATH" --input null --output "${OUT_DIR}" "${sbatch_extra_args[@]}" \
                --mode merge_bam --step "${STEP}")
            if [[ -z "$job_id_merge" ]]; then
                echo "Error: Failed to submit the BAM merging job." >&2
                exit 1
            fi
            dependency_merge="--dependency=afterok:$job_id_merge"
            echo "Submitted BAM Merging Array Job ID: $job_id_merge"
        fi

        if [[ "$STEP" == "all" || "$STEP" == "genomicsdbimport" || "$STEP" == "genotypegvcfs" ]]; then
            job_id=$(sbatch ${dependency_merge} --parsable \
                --job-name="gvcf2vcf_${IN_DIR_NAMES}" \
                --partition=${PARTITION} --mem-per-cpu=32G --cpus-per-task=1 --time=1-00:00:00 \
                --array=1-${TOTAL_CHRS} \
                --output="/dev/null" --error="/dev/null" \
                "$SCRIPT_PATH" --input null --output "${OUT_DIR}" "${sbatch_extra_args[@]}" \
                --mode genotype --step "${STEP}")
                echo "Submitted GenotypeGVCFs Array Job ID: $job_id"
        fi
        
        if [[ "$STEP" == "all" || "$STEP" == "concatenate" ]]; then
            dependency=""
            if [[ -n "$job_id" ]]; then
                dependency="--dependency=afterok:$job_id"
            fi
            job_id2=$(sbatch ${dependency} --parsable --job-name="concat_${IN_DIR_NAMES}" \
                --partition=${PARTITION} --mem-per-cpu=16G --cpus-per-task=8 --time=0-12:00:00 \
                --output="/dev/null" --error="/dev/null" \
                "$SCRIPT_PATH" --input null --output "${OUT_DIR}" "${sbatch_extra_args[@]}" \
                --mode concatenate --step "${STEP}")
            if [[ "$STEP" == "concatenate" ]]; then
                echo "Submitted Concatenation Job ID: $job_id2"
            elif [[ "$STEP" == "all" ]]; then
                echo "Submitted Concatenation Job with dependency on GenotypeGVCFs Array Job ID: $job_id"
            fi

        fi

        if [[ "$STEP" == "all" || "$STEP" == "calculate_threshold" ]]; then
            dependency_concat=""
            if [[ -n "$job_id2" ]]; then
                dependency_concat="--dependency=afterok:$job_id2"
            fi

            job_id3=$(sbatch ${dependency_concat} --parsable --job-name="threshold_${IN_DIR_NAMES}" \
                --partition=${PARTITION} --mem-per-cpu=64G --cpus-per-task=4 --time=0-12:00:00 \
                --output="/dev/null" --error="/dev/null" \
                "$SCRIPT_PATH" --input null --output "${OUT_DIR}" "${sbatch_extra_args[@]}" \
                --mode calculate_threshold --step "${STEP}")

            if [[ "$STEP" == "calculate_threshold" ]]; then
                echo "Submitted Threshold Calculation Job ID: $job_id3"
            elif [[ "$STEP" == "all" ]]; then
                echo "Submitted Threshold Calculation Job with dependency on GenotypeGVCFs Array Job ID: $job_id2"
            fi
        fi

        if [[ "$STEP" == "all" || "$STEP" == "gatk_filtering" ]]; then
            dependency_threshold=""
            if [[ -n "$job_id3" ]]; then
                dependency_threshold="--dependency=afterok:$job_id3"
            fi

            job_id4=$(sbatch ${dependency_threshold} --parsable --job-name="gatk_filtering_${IN_DIR_NAMES}" \
                --partition=${PARTITION} --mem-per-cpu=16G --cpus-per-task=1 --time=0-12:00:00 \
                --output="/dev/null" --error="/dev/null" \
                "$SCRIPT_PATH" --input null --output "${OUT_DIR}" "${sbatch_extra_args[@]}" \
                --mode gatk_filtering --step "${STEP}")

            if [[ "$STEP" == "gatk_filtering" ]]; then
                echo "Submitted GATK Filtering Job ID: $job_id4"
            elif [[ "$STEP" == "all" ]]; then
                echo "Submitted GATK Filtering Job with dependency on Threshold Calculation Job ID: $job_id3"
            fi
        fi
        ;;
    
    ###################################
    # [merge_bam]同じ個体のBAMの結合と変異の再検出
    ###################################
    merge_bam)
        IFS=$'\t' read -r -a fields < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "${merge_bam_list}")
        ID="${fields[0]}"
        bams=("${fields[@]:1}")

        exec > "${log}/merge_bam_${ID}.log" 2>&1
        echo "Merging BAM files for ${ID}:"
        printf '  %s\n' "${bams[@]}"

        fail_merge_bam() {
            echo "BAM merging failed for ${ID}: $1" >&2
            echo "${ID}: $1" >> "${error}/merge_bam_${ID}"
            exit 1
        }

        mkdir -p "${merged_bam_dir}"
        merged_bam="${merged_bam_dir}/${ID}_merged.bam"
        mkdup_bam="${merged_bam_dir}/${ID}_merged_mkdup.bam"
        out_gvcf="${combined_gvcf_dir}/${ID}.g.vcf.gz"

        #前回と同じBAM（パス、サイズ、更新時刻）から作成済みの場合はスキップする
        source_record="${combined_gvcf_dir}/${ID}.source_bams.txt"
        source_info=$(stat -L -c '%n %s %Y' "${bams[@]}") || fail_merge_bam "input BAM not found"
        if [[ -s "$out_gvcf" && -s "${out_gvcf}.tbi" && -f "$source_record" && "$(cat "$source_record")" == "$source_info" ]]; then
            echo "[Skip] Already processed: ${ID}"
            exit 0
        fi
        rm -f "$source_record"

        run_samtools merge -f -@ "${SLURM_CPUS_PER_TASK:-1}" -o "${merged_bam}" "${bams[@]}" || fail_merge_bam "samtools merge"
        run_samtools quickcheck -v "${merged_bam}" || fail_merge_bam "samtools quickcheck"

        #重複の処理と変異検出の設定は、fastq2gvcf のスクリプトと同じ
        run_picard MarkDuplicates \
            -I "${merged_bam}" -O "${mkdup_bam}" -M "${merged_bam_dir}/${ID}_mkdup_metrics.txt" \
            --REMOVE_SEQUENCING_DUPLICATES true --OPTICAL_DUPLICATE_PIXEL_DISTANCE 2500 \
            --CREATE_INDEX true --VALIDATION_STRINGENCY LENIENT || fail_merge_bam "MarkDuplicates"
        run_samtools quickcheck -v "${mkdup_bam}" || fail_merge_bam "samtools quickcheck"
        rm -f "${merged_bam}"

        run_gatk HaplotypeCaller \
            -I "${mkdup_bam}" -ERC GVCF -R "${REF_FILE}" -O "${out_gvcf}" \
            --heterozygosity 0.001 --indel-heterozygosity 0.001 --disable-read-filter NotDuplicateReadFilter || fail_merge_bam "HaplotypeCaller"
        [[ -s "$out_gvcf" && -s "${out_gvcf}.tbi" ]] || fail_merge_bam "gVCF or its index not found"

        echo "$source_info" > "$source_record"
        echo "Finished successfully: ${ID}"
        ;;

    ###################################
    # [genotype]ジョブスクリプトの作成と投入
    ###################################
    genotype)
        chr_num=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${chrlist}")
        mkdir -p "${output_genotypegvcfs}/${chr_num}"

        exec > "${log}/genotype_${chr_num}_${STEP}.log" 2>&1

        echo "Processing Chromosome: ${chr_num}"

        ###############################
        #GenomicsDBImport
        ###############################
        if [[ "$STEP" == "all" || "$STEP" == "genomicsdbimport" ]]; then
            echo "Running GenomicsDBImport for ${chr_num}..."

            #既存のGenomicsDBImportの結果ディレクトリを削除する
            if [ -d "${output_genomicsdbimport}/${chr_num}" ]; then
                echo "Removing existing GenomicsDBImport directory for ${chr_num}..."
                rm -rf "${output_genomicsdbimport}/${chr_num}"
            fi

            #GenomicsDBImportの実行
            run_gatk GenomicsDBImport \
            --sample-name-map ${samplemap} \
            -L ${chr_num} \
            --genomicsdb-workspace-path ${output_genomicsdbimport}/${chr_num}

            #エラーリストの作成
            if [ $? -ne 0 ]; then
                echo "GenomicsDBImport failed for ${chr_num}" >&2
                echo "${chr_num}" >> ${error}/genomicsdbimport_${chr_num}_$(date +%Y%m%d)
                exit 1
            fi

        fi

        ###############################
        #GenotypeGVCFs
        ###############################

        if [[ "$STEP" == "all" || "$STEP" == "genotypegvcfs" ]]; then
            echo "Running GenotypeGVCFs for ${chr_num}..."
            #変異のないサイトも出力する場合のオプション
            genotype_extra_args=()
            if [[ "$INCLUDE_NON_VARIANT" == "true" ]]; then
                genotype_extra_args+=(--include-non-variant-sites)
            fi

            #GenotypeGVCFsの実行
            run_gatk GenotypeGVCFs \
            -R ${REF_FILE} \
            -V gendb://${output_genomicsdbimport}/${chr_num} \
            -L ${chr_num} \
            -O ${output_genotypegvcfs}/${chr_num}/${chr_num}.vcf.gz \
            "${genotype_extra_args[@]}"

            #エラーリストの作成
            if [ $? -ne 0 ]; then
                echo "GenotypeGVCFs failed for ${chr_num}" >&2
                echo "${chr_num}" >> ${error}/genotypegvcfs_${chr_num}_$(date +%Y%m%d)
                exit 1
            else
                echo "Finished successfully: ${chr_num}"
            fi

        fi
        ;;

    concatenate)
        exec > "${log}/concatenate_vcf.log" 2>&1

        if [[ "$STEP" == "all" || "$STEP" == "concatenate" ]]; then
            echo "Concatenation vcf files per chromosome into a single vcf file..."

            #######################################
            #染色体ごとのVCFを結合
            #######################################
            sample_number=$(wc -l < "${samplelist_dir}/sample_list_gvcf2vcf.txt")
            vcf_list="${samplelist_dir}/vcf_list_concatenate.txt"
            raw_vcf="${output_genotypegvcfs}/raw_${sample_number}.vcf.gz"

            #結合の失敗を記録して終了する関数
            fail_concatenate() {
                echo "Concatenation failed: $1" >&2
                echo "Concatenation failed: $1" >> "${error}/concatenate_vcf"
                exit 1
            }

            #染色体ごとのVCFのリストを作成（1つでも欠けている場合は結合しない）
            : > "${vcf_list}"  # ファイルを空にして上書き
            missing_chrs=()
            while read -r chrom; do
                chr_vcf="${output_genotypegvcfs}/${chrom}/${chrom}.vcf.gz"
                if [ -s "${chr_vcf}" ]; then
                    echo "${chr_vcf}" >> "${vcf_list}"
                else
                    missing_chrs+=("${chrom}")
                fi
            done < "${chrlist}"
            if [ ${#missing_chrs[@]} -gt 0 ]; then
                fail_concatenate "VCF not found for: ${missing_chrs[*]}"
            fi

            #結合が成功した場合だけ、最終的なファイル名に変更する
            run_bcftools concat --threads ${SLURM_CPUS_PER_TASK} -O u -f "${vcf_list}" \
            | run_bcftools sort -T ~/ -O z -o "${raw_vcf}.partial" \
            || fail_concatenate "bcftools concat/sort"
            mv -f "${raw_vcf}.partial" "${raw_vcf}" || fail_concatenate "rename"

            #インデックス作成
            run_gatk IndexFeatureFile -I "${raw_vcf}" || fail_concatenate "IndexFeatureFile"

        fi
        ;;

    calculate_threshold)
        exec > "${log}/calculate_threshold.log" 2>&1

        if [[ "$STEP" == "all" || "$STEP" == "calculate_threshold" ]]; then
            echo "Calculating hardfiltering thresholds for GenotypeGVCFs output..."

            #閾値の計算の失敗を記録して終了する関数
            fail_threshold() {
                echo "Threshold calculation failed: $1" >&2
                echo "Threshold calculation failed: $1" >> "${error}/calculate_threshold"
                exit 1
            }

            sample_number=$(wc -l < "${samplelist_dir}/sample_list_gvcf2vcf.txt")
            #最後に残すのはSNPだけなので、閾値もSNPだけで計算する（INDELと変異のないサイトは除く）
            snp_vcf="${output_genotypegvcfs}/raw_${sample_number}_snps.vcf.gz"
            run_gatk SelectVariants \
            -V ${output_genotypegvcfs}/raw_${sample_number}.vcf.gz \
            --select-type-to-include SNP \
            -O "${snp_vcf}" || fail_threshold "SelectVariants"

            #ハードフィルタリング項目の値の抜き出し
            run_gatk VariantsToTable \
            -V "${snp_vcf}" \
            -F CHROM -F POS -F QD -F SOR -F FS -F MQ -F MQRankSum -F ReadPosRankSum \
            -O ${output_genotypegvcfs}/raw_${sample_number}_gatk_filtering_metrics.tsv || fail_threshold "VariantsToTable"
            rm -f "${snp_vcf}" "${snp_vcf}.tbi"

            #デプス分布の抽出（変異のないサイトは除く）
            run_bcftools query -i 'N_ALT>0' -H -f '%CHROM\t%POS[\t%DP]\n' ${output_genotypegvcfs}/raw_${sample_number}.vcf.gz > ${output_genotypegvcfs}/raw_${sample_number}_dp_matrix.tsv

            #仮想環境を有効にする
            source ${virtual_env_py}/bin/activate

            #描画用ライブラリのインストール確認
            echo "Checking for required Python libraries..."
            python3 -c "import matplotlib, pandas, seaborn" 2>/dev/null
            if [ $? -ne 0 ]; then
                echo "Libraries not found. Installing via pip..."
                python3 -m pip install matplotlib pandas seaborn
            fi

            #ハードフィルタリング項目の値をグラフにする
            python ${python_script}/plot_annotations.py \
            -i ${output_genotypegvcfs}/raw_${sample_number}_gatk_filtering_metrics.tsv \
            -o ${output_genotypegvcfs}/raw_${sample_number}_gatk_filtering_metrics.png

            #ハードフィルタリング項目の閾値を算出する（デフォルトは下位5%）
            python ${python_script}/threshold_annotations.py \
            -i ${output_genotypegvcfs}/raw_${sample_number}_gatk_filtering_metrics.tsv \
            -o ${output_genotypegvcfs}/raw_${sample_number}_gatk_filtering_metrics_threshold.tsv || fail_threshold "threshold_annotations.py"

            #デプス分布の描画
            python ${python_script}/plot_indDP.py \
            -i ${output_genotypegvcfs}/raw_${sample_number}_dp_matrix.tsv \
            -o ${output_genotypegvcfs}/raw_${sample_number}_dp_distribution.png

        fi
        ;;
        gatk_filtering)
            exec > "${log}/gatk_filtering.log" 2>&1

            if [[ "$STEP" == "all" || "$STEP" == "gatk_filtering" ]]; then
                echo "Applying hard filters to GenotypeGVCFs output..."
                sample_number=$(wc -l < "${samplelist_dir}/sample_list_gvcf2vcf.txt")

                #閾値の読み込み（このtsvファイルに、QD, FS, MQ, SOR, MQRankSum, ReadPosRankSumの閾値が記載されている）
                threshold_file="${output_genotypegvcfs}/raw_${sample_number}_gatk_filtering_metrics_threshold.tsv"
                source ${threshold_file}

                #ハードフィルタリングの実行
                run_gatk VariantFiltration \
                    -V ${output_genotypegvcfs}/raw_${sample_number}.vcf.gz \
                    -filter "QD < ${THRES_QD_LOWER}" --filter-name "QD${THRES_QD_LOWER}" \
                    -filter "FS > ${THRES_FS_UPPER}" --filter-name "FS${THRES_FS_UPPER}" \
                    -filter "MQ < ${THRES_MQ_LOWER}" --filter-name "MQ${THRES_MQ_LOWER}" \
                    -filter "SOR > ${THRES_SOR_UPPER}" --filter-name "SOR${THRES_SOR_UPPER}" \
                    -filter "MQRankSum < ${THRES_MQRankSum_LOWER}" --filter-name "MQRankSum${THRES_MQRankSum_LOWER}" \
                    -filter "MQRankSum > ${THRES_MQRankSum_UPPER}" --filter-name "MQRankSum${THRES_MQRankSum_UPPER}" \
                    -filter "ReadPosRankSum < ${THRES_ReadPosRankSum_LOWER}" --filter-name "ReadPosRankSum${THRES_ReadPosRankSum_LOWER}" \
                    -filter "ReadPosRankSum > ${THRES_ReadPosRankSum_UPPER}" --filter-name "ReadPosRankSum${THRES_ReadPosRankSum_UPPER}" \
                    -O ${gatk_filtering_dir}/gatk_marked_${sample_number}.vcf.gz \
                    --verbosity ERROR
                
                #フィルタリング前のSNP数の記録
                run_bcftools +counts ${gatk_filtering_dir}/gatk_marked_${sample_number}.vcf.gz > ${snp_count_dir}/raw_${sample_number}_counts.txt

                run_gatk SelectVariants \
                    -V ${gatk_filtering_dir}/gatk_marked_${sample_number}.vcf.gz \
                    --exclude-filtered \
                    --set-filtered-gt-to-nocall \
                    --select-type-to-include SNP \
                    -O ${gatk_filtering_dir}/gatk_filtered_${sample_number}.vcf.gz

                #フィルタリング後のSNP数の記録
                run_bcftools +counts ${gatk_filtering_dir}/gatk_filtered_${sample_number}.vcf.gz > ${snp_count_dir}/gatk_filtered_${sample_number}_counts.txt

                #エラーリストの作成
                if [ $? -ne 0 ]; then
                    echo "GATK hard filtering failed" >&2
                    echo "GATK hard filtering failed" >> ${error}/gatk_filtering_${STEP}
                    exit 1
                fi
            fi
        ;;
esac