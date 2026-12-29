#!/bin/bash

# パイプの途中で失敗したコマンドも検知できるようにする
set -o pipefail

#######################################
# 0. ソフトウェア実行用関数の定義（保守・アップデート用）
#######################################
# バージョンやパスが変わった場合はここを変更

run_gatk() { singularity exec /usr/local/biotools/g/gatk4:4.6.2.0--py310hdfd78af_0 gatk "$@"; }
run_bcftools() { singularity exec /usr/local/biotools/b/bcftools:1.22--h3a4d415_1 bcftools "$@"; }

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
elif [[ "$MODE" == "genotype" ]]; then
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
            rm -f "$log"/genotype_*.log "$log"/concatenate_vcf.log "$log"/calculate_threshold.log "$log"/gatk_filtering.log \
                  "$error"/genomicsdbimport_* "$error"/genotypegvcfs_* "$error"/concatenate_vcf "$error"/gatk_filtering_*
        fi

        #各種ディレクトリの作成
        mkdir -p "$OUT_DIR" "$log" "$error" \
                 "$output_genomicsdbimport" "$output_genotypegvcfs" \
                 "$samplelist_dir" "$chrlist_dir" "$combined_gvcf_dir" "$gatk_filtering_dir" "$snp_count_dir"
        
        if [[ "$STEP" == "all" || "$STEP" == "genomicsdbimport" || "$STEP" == "genotypegvcfs" ]]; then
            #genomicsDBImport用のサンプルリストの作成
            samplelist=${samplelist_dir}/sample_list_gvcf2vcf.txt
            find -L "${IN_DIRS[@]}" -type f -name "*.g.vcf.gz" | xargs -n 1 basename | sort | uniq > ${samplelist}
        fi

        if [[ "$STEP" == "all" || "$STEP" == "genomicsdbimport" ]]; then
            echo "Merging gVCF files for samples with multiple gVCF files..."
            while read ID; do
                ID=$(basename ${ID} .g.vcf.gz)
                files=$(find -L "${IN_DIRS[@]}" -type f -name "${ID}.g.vcf.gz")
                count=$(echo "$files" | wc -l)
                out_gvcf="${combined_gvcf_dir}/${ID}.g.vcf.gz"

                # 既に存在する場合はスキップ
                if [ -s "$out_gvcf" ] && [ -s "$out_gvcf".tbi ]; then
                    echo "  [Skip] Already processed: $ID"
                    continue
                fi
                
                if [ "$count" -gt 1 ]; then
                    echo "  Merging $count files for $ID..."
                    v_args=""
                    for f in $files; do v_args="${v_args} -V $f"; done
                    
                    # Singularityを介して実行
                    singularity exec /usr/local/biotools/g/gatk4:4.6.2.0--py310hdfd78af_0 \
                    gatk --java-options "-Xmx16g" CombineGVCFs \
                      -R "${REF_FILE}" ${v_args} -O "${out_gvcf}"
                fi
            done < ${samplelist}

            #samplemapの作成
            #与えられているのはサンプル名なので，サンプル名でinputディレクトリ内を探索して複数ファイルがあればマージディレクトリを参照する
            echo "Creating sample map..."
            > ${samplemap}  # ファイルを空にして上書き
            while read GVCF; do
                #サンプル名のみの抜き出し
                ID=$(basename ${GVCF} .g.vcf.gz)
                #探索
                filepaths=$(find -L "${IN_DIRS[@]}" -type f -name "${ID}.g.vcf.gz")
                count=$(echo "$filepaths" | wc -l)
                #条件分岐 
                if [ "$count" -gt 1 ]; then
                    gvcfpath=$(find "${combined_gvcf_dir}" -name "${ID}.g.vcf.gz")
                else
                    gvcfpath="${filepaths}"
                fi
                #gvcfが見つからない個体がある場合は、ジョブを投入せずに終了する
                if [ -z "${gvcfpath}" ]; then
                    echo "Error: gVCF file not found for sample '${ID}'." >&2
                    exit 1
                fi
                echo -e "${ID}\t${gvcfpath}" >> ${samplemap}
            done < ${samplelist}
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
        if [[ "$STEP" == "all" || "$STEP" == "genomicsdbimport" || "$STEP" == "genotypegvcfs" ]]; then
            job_id=$(sbatch --parsable \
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
            run_gatk --java-options '-Xmx32g' GenomicsDBImport \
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
            #GenotypeGVCFsの実行
            run_gatk --java-options '-Xmx32g' GenotypeGVCFs \
            -R ${REF_FILE} \
            -V gendb://${output_genomicsdbimport}/${chr_num} \
            -L ${chr_num} \
            -O ${output_genotypegvcfs}/${chr_num}/${chr_num}.vcf.gz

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

            sample_number=$(wc -l < "${samplelist_dir}/sample_list_gvcf2vcf.txt")
            #ハードフィルタリング項目の値の抜き出し
            run_gatk VariantsToTable \
            -V ${output_genotypegvcfs}/raw_${sample_number}.vcf.gz \
            -F CHROM -F POS -F QD -F SOR -F FS -F MQ -F MQRankSum -F ReadPosRankSum \
            -O ${output_genotypegvcfs}/raw_${sample_number}_gatk_filtering_metrics.tsv

            #デプス分布の抽出
            run_bcftools query -H -f '%CHROM\t%POS[\t%DP]\n' ${output_genotypegvcfs}/raw_${sample_number}.vcf.gz > ${output_genotypegvcfs}/raw_${sample_number}_dp_matrix.tsv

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
            -o ${output_genotypegvcfs}/raw_${sample_number}_gatk_filtering_metrics_threshold.tsv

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