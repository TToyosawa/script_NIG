#!/bin/bash

# パイプの途中で失敗したコマンドも検知できるようにする（予期しないエラーの取りこぼし防止）
set -o pipefail

#######################################
# 0. ソフトウェア実行用関数の定義 (保守・アップデート用)
#######################################
# バージョンやパスが変わった場合は、ここのみを変更

run_fastqc()   { singularity exec /usr/local/biotools/f/fastqc:0.12.1--hdfd78af_0 fastqc "$@"; }
run_fastp()    { singularity exec /usr/local/biotools/f/fastp:1.3.2--h43da1c4_0 fastp "$@"; }
run_bwa()      { singularity exec /usr/local/biotools/b/bwa-mem2:2.3--he70b90d_0 bwa-mem2 "$@"; }
run_samtools() { singularity exec /usr/local/biotools/s/samtools:1.23.1--ha83d96e_0 samtools "$@"; }
run_picard()   { singularity exec /usr/local/biotools/p/picard:3.4.0--hdfd78af_0 picard "$@"; }
run_gatk()     { singularity exec /usr/local/biotools/g/gatk4:4.6.2.0--py310hdfd78af_0 gatk "$@"; }
run_multiqc()  { singularity exec /usr/local/biotools/m/multiqc:1.33--pyhdfd78af_0 multiqc "$@"; }
run_qualimap() { singularity exec /usr/local/biotools/q/qualimap:2.3--hdfd78af_0 qualimap "$@"; }

# run_xxx 関数の定義文から singularity イメージのパスを抽出する
# （イメージパスの記述を run_xxx 関数に一元化したまま、バージョンログ用に再利用するため）
container_image_of() {
    declare -f "$1" | grep -oE '/usr/local/biotools/[^ ]+' | head -n1
}

# ツール1つ分のバージョン情報をログに出力する内部ヘルパー
#   第1引数: 表示用ラベル / 第2引数以降: 実行するバージョン取得コマンド (run_xxx ...)
#   バージョン出力は stdout/stderr の双方に出力され得るため 2>&1 でまとめて取得する
_log_one_version() {
    local label="$1"; shift
    local func="$1"
    echo ""
    echo "----- ${label} -----"
    echo "image: $(container_image_of "$func")"
    if ! "$@" 2>&1; then
        echo "Actually, this is error message of ${label}..."
    fi
}

# 各ソフトウェアのバージョンをログファイルに出力する（解析の再現性確保・トラブルシュート用）
# 指定ファイルに追記するため、再実行時もタイムスタンプ付きで履歴が残る
log_versions() {
    local logfile="$1"
    {
        echo "==================================================="
        echo " Software Versions"
        echo " Date: $(date '+%Y-%m-%d %H:%M:%S')"
        echo " Host: $(hostname 2>/dev/null)"
        echo "==================================================="
        _log_one_version "FastQC"   run_fastqc   --version
        _log_one_version "fastp"    run_fastp    --version
        _log_one_version "bwa-mem2" run_bwa      version
        _log_one_version "samtools" run_samtools --version
        _log_one_version "Picard"   run_picard   MarkDuplicates --version
        _log_one_version "GATK"     run_gatk     --version
        _log_one_version "MultiQC"  run_multiqc  --version
        _log_one_version "Qualimap" run_qualimap --version
        echo ""
        echo "==================================================="
        echo ""
    } >> "$logfile"
}

# MultiQC を「入力ディレクトリに集計対象ファイルが存在する場合のみ」実行する安全ラッパー
# （対象が無い状態で multiqc を呼ぶとエラー終了するため、各step単独実行時の頑健性を確保）
run_multiqc_safe() {
    local module="$1" indir="$2" outdir="$3"
    if [[ -d "$indir" ]] && [[ -n "$(find "$indir" -type f -print -quit 2>/dev/null)" ]]; then
        run_multiqc -m "$module" "$indir" -d -o "$outdir"
    else
        echo "Skip MultiQC (${module}): no input files found in ${indir}"
    fi
}

# R1 のファイル名からサンプル名を抽出する（複数の命名規則に対応）
#   1) *_DKDL*_1.(fq|fastq)[.gz]     -> _DKDL 以降を削除
#   2) *_L<digits>*_1.(fq|fastq)[.gz] -> _L<digits> 以降を削除
#   3) *_1.(fq|fastq)[.gz]            -> 末尾の _1.<ext> のみ削除（レーン表記なし）
derive_sample_name() {
    local fn="$1"
    if [[ "$fn" == *DKDL* ]]; then
        echo "$fn" | sed -E 's/_DKDL.*//'
    elif [[ "$fn" =~ _L[0-9]+ ]]; then
        echo "$fn" | sed -E 's/_L[0-9]+.*//'
    else
        echo "$fn" | sed -E 's/_1\.(fastq|fq)(\.gz)?$//'
    fi
}


# BAMファイルが空でなく、途中で切れていないかを確認する
check_bam() {
    [[ -s "$1" ]] && run_samtools quickcheck -v "$1"
}

# 指定されたファイルを削除する（STEP が all の場合のみ）
# 必ず、そのファイルを入力とする処理の成功を確認した後に呼び出す
remove_files() {
    [[ "$STEP" == "all" ]] || return 0
    local f
    for f in "$@"; do
        if [[ -f "$f" ]]; then
            rm -f -- "$f" && echo "[Delete] $f"
        fi
    done
    return 0
}

# 不要になった中間ファイルを削除する（--delete-intermediate を指定した場合のみ）
remove_intermediate() {
    [[ "$DELETE_INTERMEDIATE" == "true" ]] || return 0
    remove_files "$@"
}

# 処理の失敗を記録し、その個体の処理を終了する（失敗した処理の入力ファイルは残る）
#   第1引数: エラーリストの名前 / 第2引数: 記録する内容
fail_sample() {
    echo "$2" >> "${error}/$1_${sample_name}"
    echo "Error: $1 failed for ${sample_name} ($2). Input files are kept." >&2
    exit 1
}

#######################################
# 1. オプションの設定
#######################################
#デフォルト値
MODE="setup"
IN_DIR=""
OUT_DIR=""
STEP="all"
ADAPTER_FILE=""   # デフォルト値をセットする場合はここに記述
REF_FILE=""       # デフォルト値をセットする場合はここに記述
DELETE_INTERMEDIATE="false"   # true の場合、不要になった中間ファイルを順次削除する
DELETE_FINAL_BAM="false"      # true の場合、gvcf の作成後に最終BAM (*_mkdup.bam) を削除する

#モードのリスト（変数名を VALID_STEPS に統一）
VALID_STEPS="all fastqc_raw fastp fastqc_trim bwa qualimap picard gatk multiqc"

#ヘルプメッセージ
usage() {
  echo "Usage: $0 -i <input_dir> -o <output_dir> [options]"
  echo ""
  echo "Options:"
  echo "  -i, --input <dir>         Input directory (required)"
  echo "  -o, --output <dir>        Output directory (required)"
  #echo "  -a, --adapter <fasta>     Adapter fasta file"
  echo "  -r, --reference <fasta>   Reference fasta file"
  echo "  -s, --step <step>         Step to execute. Default is 'all'."
  echo "                            Valid steps: ${VALID_STEPS}"
  echo "      --delete-intermediate Delete intermediate files (trimmed FASTQ, pre-markdup BAM) once they are no longer needed (step 'all' only)."
  echo "      --delete-final-bam    Delete the final BAM (*_mkdup.bam) after GVCF creation (step 'all' only)."
  #echo "  -m, --mode <mode>         Internal use for SLURM job submission."
  echo "  -h, --help                Show this help message"
  exit 1
}

# オプションが値を必要とするのに値が無い（次のオプションを食ってしまう）ケースを防ぐ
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
        -i|--input)     require_arg "$1" "$2"; IN_DIR="$2"; shift 2 ;;
        -o|--output)    require_arg "$1" "$2"; OUT_DIR="$2"; shift 2 ;;
        -a|--adapter)   require_arg "$1" "$2"; ADAPTER_FILE="$2"; shift 2 ;;
        -r|--reference) require_arg "$1" "$2"; REF_FILE="$2"; shift 2 ;;
        -m|--mode)      require_arg "$1" "$2"; MODE="$2"; shift 2 ;;
        -s|--step)      require_arg "$1" "$2"; STEP="$2"; shift 2 ;;
        --delete-intermediate) DELETE_INTERMEDIATE="true"; shift ;;
        --delete-final-bam) DELETE_FINAL_BAM="true"; shift ;;
        -h|--help)      usage ;;
        *) echo "Error: Invalid option '$1'." >&2; usage ;;
    esac
done

: "${IN_DIR:?Error: -i or --input is required.}"
: "${OUT_DIR:?Error: -o or --output is required.}"

if [[ ! " $VALID_STEPS " =~ " $STEP " ]]; then
    echo "Error: Invalid step '$STEP'." >&2
    echo "Valid steps are: $VALID_STEPS" >&2
    exit 1
fi

# STEPに応じた必須オプションのチェック
#if [[ "$STEP" == "all" || "$STEP" == "fastp" ]]; then
#    : "${ADAPTER_FILE:?Error: -a or --adapter is required for step '$STEP'.}"
#fi

if [[ "$STEP" == "all" || "$STEP" == "bwa" || "$STEP" == "gatk" ]]; then
    : "${REF_FILE:?Error: -r or --reference is required for step '$STEP'.}"
fi

# 指定されたファイルが実在するかを早期にチェック（投入後のジョブが無駄に失敗するのを防ぐ）
#if [[ -n "$ADAPTER_FILE" && ! -f "$ADAPTER_FILE" ]]; then
#    echo "Error: adapter fasta not found: ${ADAPTER_FILE}" >&2; exit 1
#fi
if [[ -n "$REF_FILE" && ! -f "$REF_FILE" ]]; then
    echo "Error: reference fasta not found: ${REF_FILE}" >&2; exit 1
fi

# スクリプト自身の絶対パスを取得（SLURM投入用）
SCRIPT_PATH=$(readlink -f "$0")

# SLURM 環境変数が未設定でも動くように既定値を用意（スパコン外/手動実行への頑健性）
THREADS="${SLURM_CPUS_PER_TASK:-1}"
TASK_ID="${SLURM_ARRAY_TASK_ID:-1}"

#######################################
# 2. 共通変数の作成
#######################################
IN_DIR_NAME=$(basename "$IN_DIR")
seq_method="WGS"

# 各種ディレクトリパス
samplelist_dir="$OUT_DIR/intermediate/samplelists"
log_dir="$OUT_DIR/log"
output_raw_fastqc="$OUT_DIR/intermediate/fastqc_rawdata"
output_trim="$OUT_DIR/intermediate/trimdata"
output_trim_fastqc="$OUT_DIR/intermediate/fastqc_trimdata"
output_bam="$OUT_DIR/intermediate/bam"
output_map_result="$OUT_DIR/intermediate/map_result"
output_multiqc="$OUT_DIR/multiqc"
output_gvcf="$OUT_DIR/gvcf"
error="$OUT_DIR/error"

samplelist="${samplelist_dir}/sample_list_${IN_DIR_NAME}.txt"

#######################################
# 3. モード別の処理分岐
#######################################
case "$MODE" in
    ###################################
    # [setup]準備とジョブ投入
    ###################################
    setup)
        echo "=== [Setup] Starting Pipeline for ${IN_DIR_NAME} (Step: ${STEP}) ==="

        # 削除のオプションは STEP が all の場合だけ有効
        if [[ "$STEP" != "all" && ( "$DELETE_INTERMEDIATE" == "true" || "$DELETE_FINAL_BAM" == "true" ) ]]; then
            echo "Warning: --delete-intermediate and --delete-final-bam are ignored unless the step is 'all'." >&2
        fi

        # 入力ディレクトリの存在チェック
        if [[ ! -d "$IN_DIR" ]]; then
            echo "Error: input directory not found: ${IN_DIR}" >&2; exit 1
        fi

        # STEPに応じたディレクトリ作成
        mkdir -p "$OUT_DIR" "$samplelist_dir" "$log_dir" "$error"

        # 使用する各ソフトウェアのバージョンをログに記録（再現性確保のため）
        log_versions "${log_dir}/software_versions.log"
        echo "Software versions logged to: ${log_dir}/software_versions.log"

        if [[ "$STEP" == "all" || "$STEP" == "fastqc_raw" ]]; then
            mkdir -p "$output_raw_fastqc"
        fi
        if [[ "$STEP" == "all" || "$STEP" == "fastp" ]]; then
            mkdir -p "$output_trim/trimmed" "$output_trim/unpaired" \
                     "$output_trim/html_reports" "$output_trim/json_reports"
        fi
        if [[ "$STEP" == "all" || "$STEP" == "fastqc_trim" ]]; then
            mkdir -p "$output_trim_fastqc"
        fi
        if [[ "$STEP" == "all" || "$STEP" == "bwa" || "$STEP" == "qualimap" || "$STEP" == "picard" ]]; then
            mkdir -p "$output_bam" "$output_map_result"
        fi
        if [[ "$STEP" == "all" || "$STEP" == "gatk" ]]; then
            mkdir -p "$output_gvcf"
        fi
        if [[ "$STEP" == "all" || "$STEP" == "multiqc" ]]; then
            mkdir -p "$output_multiqc"
        fi

        #リファレンスのインデックス作成（REF_FILEが必要なSTEPのみ）
        if [[ "$STEP" == "all" || "$STEP" == "bwa" || "$STEP" == "gatk" ]]; then
            if [ ! -f "${REF_FILE}.bwt.2bit.64" ] && [ ! -f "${REF_FILE}.bwt.8bit.32" ]; then
                run_bwa index "${REF_FILE}"
            fi
            if [ ! -f "${REF_FILE}.fai" ]; then
                run_samtools faidx "${REF_FILE}"
            fi
            dict_file="${REF_FILE%.*}.dict"
            if [ ! -f "$dict_file" ]; then
                run_picard CreateSequenceDictionary -R "${REF_FILE}" -O "$dict_file"
            fi
        fi

        # Uniqueなサンプル名のリスト作成（複数の命名規則に対応・空白を含むパスにも頑健）
        find "$IN_DIR" -regextype posix-extended -regex ".*_1\.(fq|fastq)(\.gz)?" -print 2>/dev/null \
        | while IFS= read -r filepath; do
            derive_sample_name "$(basename "$filepath")"
        done | sort -u > "$samplelist"

        TOTAL_FILES=$(wc -l < "$samplelist")
        if [ "$TOTAL_FILES" -eq 0 ]; then
            echo "Error: No samples found in ${IN_DIR} (expected *_1.{fq,fastq}[.gz])." >&2
            exit 1
        fi
        echo "Total unique samples to process: $TOTAL_FILES"

        # stepごとに必要なファイルのチェック（前段の成果物が無い状態での実行を防ぐ）
        if [[ "$STEP" == "fastqc_trim" || "$STEP" == "bwa" ]]; then
            if ! find "$output_trim" -type f -name "*_1_trimmed.fq.gz" -print -quit 2>/dev/null | grep -q .; then
                echo "Error: No trimmed FASTQ files found in ${output_trim}. Please run the 'fastp' step first." >&2
                exit 1
            fi
        fi
        if [[ "$STEP" == "picard" ]]; then
            if ! find "$output_bam" -type f -name "*_sorted.bam" -print -quit 2>/dev/null | grep -q .; then
                echo "Error: No sorted BAM files found in ${output_bam}. Please run the 'bwa' step first." >&2
                exit 1
            fi
        fi
        if [[ "$STEP" == "qualimap" || "$STEP" == "gatk" ]]; then
            if ! find "$output_bam" -type f -name "*mkdup.bam" -print -quit 2>/dev/null | grep -q .; then
                echo "Error: No duplicate marked BAM files found in ${output_bam}. Please run the 'picard' step first." >&2
                exit 1
            fi
        fi

        # sbatch に渡す追加オプション
        sbatch_extra_args=()
        if [[ -n "$ADAPTER_FILE" ]]; then
            sbatch_extra_args+=(--adapter "$ADAPTER_FILE")
        fi
        if [[ -n "$REF_FILE" ]]; then
            sbatch_extra_args+=(--reference "$REF_FILE")
        fi
        if [[ "$DELETE_INTERMEDIATE" == "true" ]]; then
            sbatch_extra_args+=(--delete-intermediate)
        fi
        if [[ "$DELETE_FINAL_BAM" == "true" ]]; then
            sbatch_extra_args+=(--delete-final-bam)
        fi

        job_id=""
        if [[ "$STEP" != "multiqc" ]]; then
            job_id=$(sbatch --parsable \
                --job-name="vc_${IN_DIR_NAME}" \
                --partition=epyc --mem-per-cpu=16G --cpus-per-task=16 --time=2-00:00:00 \
                --array=1-${TOTAL_FILES} \
                --output="/dev/null" --error="/dev/null" \
                "$SCRIPT_PATH" --input "$IN_DIR" --output "$OUT_DIR" "${sbatch_extra_args[@]}" \
                --mode variant_calling --step "$STEP")
            echo "Submitted Variant Calling Array Job ID: $job_id"
        fi

        if [[ "$STEP" == "all" || "$STEP" == "multiqc" ]]; then
            dependency=""
            if [[ -n "$job_id" ]]; then dependency="--dependency=afterany:$job_id"; fi
            sbatch $dependency \
                --job-name="mqc_${IN_DIR_NAME}" \
                --partition=epyc --mem-per-cpu=16G --cpus-per-task=1 --time=0-08:00:00 \
                --output="/dev/null" --error="/dev/null" \
                "$SCRIPT_PATH" --input "$IN_DIR" --output "$OUT_DIR" "${sbatch_extra_args[@]}" \
                --mode multiqc --step "$STEP"
            echo "Submitted MultiQC Job."
        fi
    ;;

    # ==========================================
    # 【variant_calling】レーン別マッピング ＆ BAMマージ
    # ==========================================
    variant_calling)
        # samplelist の存在チェック（setup を経ずに直接実行された場合への頑健性）
        if [[ ! -f "$samplelist" ]]; then
            echo "Error: sample list not found: ${samplelist}. Please run the setup mode first." >&2
            exit 1
        fi
        sample_name=$(sed -n "${TASK_ID}p" "$samplelist")
        if [[ -z "$sample_name" ]]; then
            echo "Error: no sample found for array task id ${TASK_ID} in ${samplelist}." >&2
            exit 1
        fi

        mkdir -p "$log_dir" "$error"
        exec > "${log_dir}/${sample_name}_${STEP}.log" 2>&1
        echo "=== Processing Sample: ${sample_name} (Task ID: ${TASK_ID}, Step: ${STEP}) ==="

        # フォワードリードのファイルのみを取得（複数の命名規則に対応・前方一致の誤一致を防ぐ）
        # ${sample_name} の直後に (レーン表記 | DKDL | 無し) が来るパターンのみ一致させる
        r1_regex=".*/${sample_name}(_L[0-9]+[^/]*|_DKDL[^/]*|)_1\.(fq|fastq)(\.gz)?"
        mapfile -t R1_FILES < <(find "$IN_DIR" -regextype posix-extended -regex "$r1_regex" -print 2>/dev/null | sort)

        if [[ ${#R1_FILES[@]} -eq 0 ]]; then
            echo "Error: No R1 FASTQ files found for sample '${sample_name}' in ${IN_DIR}." >&2
            exit 1
        fi

        LANE_BAMS=() # マージ用配列
        lane_index=1 # レーン表記が無い場合に代わりに使う連番カウンタ
        declare -A lane_count=() # 同じレーン番号が何回出てきたかを数える（出力ファイルの上書き防止）

        # レーン（ファイル）ごとのループ処理
        for FASTQ_PATH in "${R1_FILES[@]}"; do
            # R2(_2) のパスは「ファイル名末尾の _1.<ext>」だけを _2.<ext> に置換して導出（親ディレクトリ名の _1. に誤反応しない）
            r1_base=$(basename "$FASTQ_PATH")
            r1_dir=$(dirname "$FASTQ_PATH")
            r2_base=$(echo "$r1_base" | sed -E 's/_1(\.(fq|fastq)(\.gz)?)$/_2\1/')
            FASTQ_PATH_rev="${r1_dir}/${r2_base}"

            if [[ ! -f "$FASTQ_PATH_rev" ]]; then
                echo "Warning: paired R2 file not found for ${FASTQ_PATH}. Skipping this lane."
                echo "${FASTQ_PATH}" >> "${error}/missing_R2_${sample_name}"
                continue
            fi

            # RG_ID (Read Group ID) 用のレーン番号の抽出
            #   ファイル名に _L<digits> トークンが有ればそれを使用する
            #   無い場合は、複数レーンに分かれているとき（R1が複数）のみ、
            #   出力ファイル名の衝突防止のために連番を割り当てる（単一レーンならレーン番号は付けない）
            lane_id=$(echo "$r1_base" | grep -oE '_L[0-9]+' | head -n1 | sed 's/^_//')
            if [[ -z "$lane_id" && ${#R1_FILES[@]} -gt 1 ]]; then
                lane_id=$(printf 'L%03d' "$lane_index")
            fi
            lane_index=$((lane_index + 1))

            # 同じ個体に同じレーン番号のファイルが複数ある場合（別のフローセルなど）は、
            # 2つ目以降に連番を付けて区別する（例: L1, L1_2, L1_3）
            if [[ -n "$lane_id" ]]; then
                lane_count[$lane_id]=$(( ${lane_count[$lane_id]:-0} + 1 ))
                if [[ ${lane_count[$lane_id]} -gt 1 ]]; then
                    lane_id="${lane_id}_${lane_count[$lane_id]}"
                fi
            fi

            # レーン番号の有無に応じて、ファイル名プレフィックス(unit)と RG ID を決める
            if [[ -n "$lane_id" ]]; then
                unit="${sample_name}_${lane_id}"
                rg_id="${lane_id}"
            else
                unit="${sample_name}"
                rg_id="${sample_name}"
            fi

            TRIMMED_DIR="${output_trim}/trimmed"
            UNPAIRED_DIR="${output_trim}/unpaired"
            out_fwd="${TRIMMED_DIR}/${unit}_1_trimmed.fq.gz"
            out_rev="${TRIMMED_DIR}/${unit}_2_trimmed.fq.gz"

            lane_bam="${output_bam}/${unit}_sorted.bam"

            # [1] FastQC (Raw)
            if [[ "$STEP" == "all" || "$STEP" == "fastqc_raw" ]]; then
                mkdir -p "${output_raw_fastqc}"
                run_fastqc --nogroup -q -t "${THREADS}" -o "${output_raw_fastqc}" "${FASTQ_PATH}" "${FASTQ_PATH_rev}" || echo "${FASTQ_PATH}" >> "${error}/fastqc_${sample_name}"
            fi

            # [2] fastp
            if [[ "$STEP" == "all" || "$STEP" == "fastp" ]]; then
                mkdir -p "${TRIMMED_DIR}" "${UNPAIRED_DIR}" "${output_trim}/html_reports" "${output_trim}/json_reports"
                run_fastp -i "${FASTQ_PATH}" -I "${FASTQ_PATH_rev}" -o "${out_fwd}" -O "${out_rev}" \
                --unpaired1 "${UNPAIRED_DIR}/${unit}_1_unpaired.fq.gz" --unpaired2 "${UNPAIRED_DIR}/${unit}_2_unpaired.fq.gz" \
                --html "${output_trim}/html_reports/${unit}_fastp_report.html" --json "${output_trim}/json_reports/${unit}_fastp_report.json" \
                --allow_gap_overlap_trimming -l 50 -g -3 --cut_tail_mean_quality 30 -c -w "${THREADS}" || fail_sample trim "${unit}"

                # unpaired FASTQ は以降の処理で使わないため削除
                remove_intermediate "${UNPAIRED_DIR}/${unit}_1_unpaired.fq.gz" "${UNPAIRED_DIR}/${unit}_2_unpaired.fq.gz"
            fi

            # [3] FastQC (Trimmed)
            trim_fastqc_ok="true"
            if [[ "$STEP" == "all" || "$STEP" == "fastqc_trim" ]]; then
                mkdir -p "${output_trim_fastqc}"
                run_fastqc --nogroup -q -t "${THREADS}" -o "${output_trim_fastqc}" "${out_fwd}" "${out_rev}" || { trim_fastqc_ok="false"; echo "${unit}" >> "${error}/trim_fastqc_${sample_name}"; }
            fi

            # [4] Mapping (BWA-MEM2 -> Samtools Sort)
            if [[ "$STEP" == "all" || "$STEP" == "bwa" ]]; then
                mkdir -p "${output_bam}"
                run_bwa mem \
                    -t "${THREADS}" -M -R "@RG\tID:${rg_id}\tLB:WGS\tPL:ILLUMINA\tPU:${rg_id}\tSM:${sample_name}" \
                    "${REF_FILE}" "${out_fwd}" "${out_rev}" | \
                run_samtools sort -@ "${THREADS}" > "${lane_bam}" || fail_sample bwa "${FASTQ_PATH}"

                run_samtools index -@ "${THREADS}" "${lane_bam}" || fail_sample bwa "${FASTQ_PATH}"
                check_bam "${lane_bam}" || fail_sample bwa "${FASTQ_PATH}"

                # トリミング後 FASTQ の削除（FastQC が失敗した場合は、再実行できるように残す）
                if [[ "$trim_fastqc_ok" == "true" ]]; then
                    remove_intermediate "${out_fwd}" "${out_rev}"
                fi
            fi

            LANE_BAMS+=("${lane_bam}")
        done

        # --- ここから Sample 単位の処理 ---
        merged_sorted_bam="${output_bam}/${sample_name}_merged_sorted.bam"
        mkdup_bam="${output_bam}/${sample_name}_merged_sorted_mkdup.bam"

        #MarkDuplicates時の入力ファイル変数の定義
        if [ ${#LANE_BAMS[@]} -eq 1 ]; then
            picard_input="${LANE_BAMS[0]}"
            picard_output="${output_bam}/${sample_name}_sorted_mkdup.bam"
        else
            picard_input="${merged_sorted_bam}"
            picard_output="${mkdup_bam}"
        fi

        # [4.5] BAMファイルの結合 (Samtools merge)
        if [[ "$STEP" == "all" || "$STEP" == "bwa" ]]; then
            if [ ${#LANE_BAMS[@]} -gt 1 ]; then
                echo "Merging ${#LANE_BAMS[@]} BAM files for ${sample_name}..."
                run_samtools merge -f -@ "${THREADS}" -o "${merged_sorted_bam}" "${LANE_BAMS[@]}" || fail_sample merge "${sample_name}"
                run_samtools index -@ "${THREADS}" "${merged_sorted_bam}" || fail_sample merge "${sample_name}"
                check_bam "${merged_sorted_bam}" || fail_sample merge "${sample_name}"

                # 結合前のレーン別 BAM を削除
                for lane_bam in "${LANE_BAMS[@]}"; do
                    remove_intermediate "${lane_bam}" "${lane_bam}.bai"
                done
            else
                echo "Only 1 lane found for ${sample_name}. Skipping merge process."
            fi
        fi

        # [5] MarkDuplicates (Merged BAM に対して実行)
        map_qc_ok="true"
        if [[ "$STEP" == "all" || "$STEP" == "picard" ]]; then
            mkdir -p "${output_bam}" "${output_map_result}"
            if [[ ! -f "$picard_input" ]]; then
                echo "Error: input BAM not found for ${sample_name} (looked for ${picard_input}). Please run the 'bwa' step first." >&2
                fail_sample mkdup "${sample_name}"
            else
                echo "Running Picard MarkDuplicates..."
                run_picard MarkDuplicates \
                    -I "${picard_input}" -O "${picard_output}" -M "${output_map_result}/${sample_name}_mkdup_metrics.txt" \
                    --REMOVE_DUPLICATES true --OPTICAL_DUPLICATE_PIXEL_DISTANCE 2500 \
                    --CREATE_INDEX true --VALIDATION_STRINGENCY LENIENT \
                    || fail_sample mkdup "${sample_name}"
                check_bam "${picard_output}" || fail_sample mkdup "${sample_name}"

                # 重複除去前の BAM を削除
                remove_intermediate "${picard_input}" "${picard_input}.bai"
            fi
        fi

        # 以降で使う mkdup BAM を決める
        #   今回作成した場合はそのファイルを、作成していない場合は実在するファイルを使う
        if [[ "$STEP" == "all" || "$STEP" == "picard" ]]; then
            final_bam="${picard_output}"
        elif [ -f "${output_bam}/${sample_name}_merged_sorted_mkdup.bam" ]; then
            final_bam="${output_bam}/${sample_name}_merged_sorted_mkdup.bam"
        else
            final_bam="${output_bam}/${sample_name}_sorted_mkdup.bam"
        fi

        # [5.5] マッピング結果の QC (Samtools stats と Qualimap)
        if [[ "$STEP" == "all" || "$STEP" == "picard" || "$STEP" == "qualimap" ]]; then
            mkdir -p "${output_map_result}"
            if [[ ! -f "$final_bam" ]]; then
                echo "Error: mkdup BAM not found for ${sample_name} (looked for ${final_bam}). Please run the 'picard' step first." >&2
                fail_sample map_qc "${sample_name}"
            fi
            run_samtools stats -@ "${THREADS}" "${final_bam}" > "${output_map_result}/${sample_name}_map_result_samtools.txt" \
                || { map_qc_ok="false"; echo "${sample_name}" >> "${error}/map_qc_${sample_name}"; }
            run_qualimap bamqc -bam "${final_bam}" -nt "${THREADS}" -outdir "${output_map_result}/${sample_name}_qualimap" \
                || { map_qc_ok="false"; echo "${sample_name}" >> "${error}/map_qc_${sample_name}"; }
        fi

        # [6] GATK HaplotypeCaller
        if [[ "$STEP" == "all" || "$STEP" == "gatk" ]]; then
            mkdir -p "${output_gvcf}"

            gatk_input="${final_bam}"

            if [[ ! -f "$gatk_input" ]]; then
                echo "Error: mkdup BAM not found for ${sample_name} (looked for ${gatk_input}). Please run the 'picard' step first." >&2
                fail_sample gatk "${sample_name}"
            else
                echo "Running GATK HaplotypeCaller..."
                run_gatk HaplotypeCaller \
                    -I "${gatk_input}" -ERC GVCF -R "${REF_FILE}" -O "${output_gvcf}/${sample_name}.g.vcf.gz" \
                    --heterozygosity 0.001 --indel-heterozygosity 0.001 \
                    || fail_sample gatk "${sample_name}"
                if [[ ! -s "${output_gvcf}/${sample_name}.g.vcf.gz" || ! -s "${output_gvcf}/${sample_name}.g.vcf.gz.tbi" ]]; then
                    fail_sample gatk "${sample_name}"
                fi

                # 最終 BAM の削除（--delete-final-bam を指定し、マッピングの QC も成功した場合のみ）
                if [[ "$DELETE_FINAL_BAM" == "true" && "$map_qc_ok" == "true" ]]; then
                    remove_files "${gatk_input}" "${gatk_input%.bam}.bai"
                fi
            fi
        fi

        echo "=== Completed Sample: ${sample_name} ==="
    ;;

    # ==========================================
    # 【multiqc】
    # ==========================================
    multiqc)
        mkdir -p "$log_dir" "$output_multiqc"
        exec > "${log_dir}/multiqc_$STEP.log" 2>&1
        echo "=== [Task] Starting MultiQC ==="

        # [1] FastQC (Raw)
        if [[ "$STEP" == "all" || "$STEP" == "multiqc" ]]; then
            run_multiqc_safe fastqc "${output_raw_fastqc}" "${output_multiqc}/multiqc_fastqc_raw_${IN_DIR_NAME}"
        fi

        # [2] FastQC (Trimmed)
        if [[ "$STEP" == "all" || "$STEP" == "multiqc" ]]; then
            run_multiqc_safe fastqc "${output_trim_fastqc}" "${output_multiqc}/multiqc_fastqc_trim_${IN_DIR_NAME}"
        fi

        # [3] Qualimap のみ抽出
        if [[ "$STEP" == "all" || "$STEP" == "multiqc" ]]; then
            run_multiqc_safe qualimap "${output_map_result}" "${output_multiqc}/multiqc_qualimap_${IN_DIR_NAME}"
        fi

        # [4] Samtools (stats等) のみ抽出
        if [[ "$STEP" == "all" || "$STEP" == "multiqc" ]]; then
            run_multiqc_safe samtools "${output_map_result}" "${output_multiqc}/multiqc_samtools_${IN_DIR_NAME}"
        fi

        # [5] Picard (MarkDuplicates等) のみ抽出
        if [[ "$STEP" == "all" || "$STEP" == "multiqc" ]]; then
            run_multiqc_safe picard "${output_map_result}" "${output_multiqc}/multiqc_picard_${IN_DIR_NAME}"
        fi

        echo "=== MultiQC Completed ==="
        ;;

esac
