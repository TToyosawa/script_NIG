#!/bin/bash

#######################################
#入力ディレクトリの指定
#######################################
IN_DIR=$1
# 入力チェック
if [ -z "$IN_DIR" ]; then
    echo "Error: Input directory not specified."
    exit 1
fi
IN_DIR_NAME=$(basename "$IN_DIR")

#######################################
#ライブラリ調整方法，アダプター/リファレンスファイル，染色体数の指定
#######################################
seq_method="WGS"
adapter_file=""
reference_file="${HOME}/reference/Lmacu_1.1_genome_nscaffold.fna"

#最終BAM（*_sorted_fixmate_mkdup.bam）を残すかどうか
#true=残す, false=gvcfの作成が成功した後に削除する
keep_final_bam="true"

#######################################
#出力ディレクトリの指定
#######################################
#各ディレクトリ変数
samplelist_dir="${HOME}/samplelists/${seq_method}"
merged_fastq_dir="${HOME}/merged_data/${seq_method}/${IN_DIR_NAME}"
log_dir="${HOME}/log/${seq_method}/${IN_DIR_NAME}"
output_raw_fastqc="${HOME}/fastqc_rawdata/${seq_method}/${IN_DIR_NAME}"
output_trim="${HOME}/trimdata/${seq_method}/${IN_DIR_NAME}"
output_trim_fastqc="${HOME}/fastqc_trimdata/${seq_method}/${IN_DIR_NAME}"
output_bam="${HOME}/bam/${seq_method}/${IN_DIR_NAME}"
output_map_result="${HOME}/map_result/${seq_method}/${IN_DIR_NAME}"
output_multiqc="${HOME}/multiqc/${seq_method}/${IN_DIR_NAME}"
output_gvcf="${HOME}/gvcf/${seq_method}/${IN_DIR_NAME}"
error="${HOME}/error/${seq_method}/${IN_DIR_NAME}"
tmp="${HOME}/tmp"

#出力ディレクトリがない場合に作成
mkdir -p ${samplelist_dir}
mkdir -p ${merged_fastq_dir}
mkdir -p ${log_dir}
mkdir -p ${output_raw_fastqc}
mkdir -p ${output_trim}
mkdir -p ${output_trim_fastqc}
mkdir -p ${output_bam}
mkdir -p ${output_map_result}
mkdir -p ${output_multiqc}
mkdir -p ${output_gvcf}
mkdir -p ${error}
mkdir -p ${tmp}

#######################################
# インデックス作成（ジョブ投入前に1回だけ実行）
# ※ 既に存在する場合はスキップ
#######################################
echo "Checking/Building indexes..."
# BWA Index
if [ ! -f "${reference_file}.bwt.2bit.64" ] && [ ! -f "${reference_file}.bwt.8bit.32" ]; then
    singularity exec /usr/local/biotools/b/bwa-mem2:2.3--he70b90d_0 bwa-mem2 index "${reference_file}"
fi
# Samtools Index
if [ ! -f "${reference_file}.fai" ]; then
    singularity exec /usr/local/biotools/s/samtools:1.9--h91753b0_8 samtools faidx "${reference_file}"
fi
# Picard Dictionary (拡張子を.dictに置換)
dict_file="${reference_file%.*}.dict"
if [ ! -f "$dict_file" ]; then
    singularity exec /usr/local/biotools/p/picard:3.4.0--hdfd78af_0 picard CreateSequenceDictionary -R "${reference_file}" -O "$dict_file"
fi

#######################################
#同一個体のFASTQマージ処理
#######################################
echo "Starting FASTQ merge process..."

# 1. 全ファイルから「個体名(SampleID)」のリストを抽出
#    ファイル名から _Lxxx や _DKDL 等を取り除き、ユニークなIDだけにする
#    拡張子は「fq.gz」,「fastq/gz」,「fq」,「fastq」に対応
#    (例: SampleA_L001_1.fq.gz -> SampleA)
find "$IN_DIR" -regextype posix-extended -regex ".*_1\.(fq|fastq)(\.gz)?" | xargs -n 1 basename | \
while read filename; do
    if [[ "$filename" == *DKDL* ]]; then
        # DKDLを含む場合の個体名抽出
        echo "$filename" | sed -E 's/_DKDL.*//'
    elif [[ "$filename" == *_L[0-9]+* ]]; then
        # レーン名が含まれる場合の個体名抽出
        echo "$filename" | sed -E 's/_L[0-9]+.*//'
    else
        # 通常の個体名抽出
        echo "$filename" | sed -E 's/_1\.fastq\.gz//'
    fi
done | sort | uniq > "${tmp}/unique_samples_${IN_DIR_NAME}.txt"

# ジョブ内で削除してよいマージ済みFASTQのリスト
# （IN_DIR内の複数ファイルから再作成できるものだけを記録する）
removable_fastq_list=$(mktemp "${tmp}/removable_fastq_${IN_DIR_NAME}_XXXXXX.txt")

# マージ後のファイルサイズが、元ファイルの合計サイズと一致するかを確認する関数
# 使い方: is_complete_merge マージ後ファイル 元ファイル...
is_complete_merge() {
    local merged=$1
    shift
    [ -f "$merged" ] && [ ! -L "$merged" ] || return 1
    local source_size
    source_size=$(stat -L -c %s "$@" | awk '{s += $1} END {printf "%.0f", s}')
    [ "$(stat -c %s "$merged")" = "$source_size" ]
}

# 2. 個体名ごとにファイルをマージまたはリンク
while read sample_id; do

    # ファイル検索
    files_r1=$(find "$IN_DIR" -regextype posix-extended -regex ".*${sample_id}_.*1\.(fq|fastq)(\.gz)?" | sort)
    
    # 拡張子の抽出（リストの1行目だけを使って抽出するように変更）
    first_file=$(echo "$files_r1" | head -n 1)
    extention="${first_file#*.}"

    # 出力先パス
    merged_r1="${merged_fastq_dir}/${sample_id}_1.${extention}"
    merged_r2="${merged_fastq_dir}/${sample_id}_2.${extention}"

    # ファイル数をカウント
    count=$(echo "$files_r1" | wc -l)

    if [ -s "$merged_r1" ] && [ -s "$merged_r2" ]; then
        # 既に存在する場合はスキップ
        echo "  [Skip] Already processed: $sample_id"

    elif [ "$count" -eq 1 ]; then
        # ファイルが1つならシンボリックリンクを作成
        echo "  [Link] Linking single file for $sample_id ..."
        
        # R1のリンク
        src_r1=$(echo "$files_r1") # 改行を含まないようにする
        ln -s "$src_r1" "$merged_r1"
        
        # R2のリンク
        src_r2="${src_r1/_1.fq.gz/_2.fq.gz}"
        ln -s "$src_r2" "$merged_r2"
        
    elif [ "$count" -gt 1 ]; then
        # ファイルが複数あるなら cat で結合
        echo "  [Merge] Merging $count files for $sample_id ..."
        
        # R1のマージ
        cat $files_r1 > "$merged_r1"
        
        # R2のマージ
        files_r2=$(echo "$files_r1" | sed 's/_1\.fq\.gz/_2\.fq\.gz/')
        cat $files_r2 > "$merged_r2"
    else
        echo "Warning: No files found for ID: $sample_id"
    fi

    # 複数ファイルから正しくマージされたものだけを、削除してよいファイルとして記録
    if [ "$count" -gt 1 ]; then
        files_r2=$(echo "$files_r1" | sed 's/_1\.fq\.gz/_2\.fq\.gz/')
        if is_complete_merge "$merged_r1" $files_r1 && is_complete_merge "$merged_r2" $files_r2; then
            echo "$merged_r1" >> "$removable_fastq_list"
        else
            echo "  [Warning] Merged FASTQ does not match its source files (will not be deleted): $sample_id"
        fi
    fi

done < "${tmp}/unique_samples_${IN_DIR_NAME}.txt"

echo "Merge process completed."

#######################################
#サンプルリストの作成
#######################################
samplelist=${samplelist_dir}/sample_list_${IN_DIR_NAME}.txt
find -L "${merged_fastq_dir}" -regextype posix-extended -regex ".*_1\.(fq|fastq)(\.gz)?" > $samplelist

#チェック処理
TOTAL_FILES=$(wc -l < "$samplelist")
if [ "$TOTAL_FILES" -eq 0 ]; then
    echo "Error: No *_1.fq.gz files found in ${merged_fastq_dir}"
    exit 1
fi
echo "Total samples to process: $TOTAL_FILES"

#######################################
#スクリプト作成
#######################################
analysis_script=$(mktemp ${tmp}/${IN_DIR_NAME}_XXXXXX.sh)
cat << EOF > $analysis_script
#!/bin/bash

#SBATCH --job-name variant_calling_${IN_DIR_NAME}
#SBATCH --partition=epyc
#SBATCH --mem-per-cpu=16G
#SBATCH --cpus-per-task=16
#SBATCH --time 1-00:00:00
#SBATCH --array=1-${TOTAL_FILES}
#SBATCH --output ${log_dir}/null_o.log
#SBATCH --error ${log_dir}/null_e.log

# タスクIDに対応するパスを取得
FASTQ_PATH=\$(sed -n "\${SLURM_ARRAY_TASK_ID}p" "$samplelist")

# ファイル名 (例: SampleA_1.fq.gz)
sample_file=\$(basename "\${FASTQ_PATH}")

# 個体名の取得
sample_name=\$(echo "\${sample_file}" | sed -E 's/_1\.(fastq|fq)(\.gz)?$//')

#ログファイルの書き換え
exec > "${log_dir}/\${sample_name}.log" 2>&1
rm ${log_dir}/null*

#パイプの途中（bwa-mem2など）の失敗も検出する
set -o pipefail

#######################################
#中間ファイル削除用の関数
#######################################
#各ステップの成功を確認した後にだけ、その入力ファイルを削除する
#失敗した場合は入力ファイルを残し、その個体の処理を終了する

#bamファイルが途中で切れていないかを確認
check_bam() {
    [ -s "\$1" ] && singularity exec /usr/local/biotools/s/samtools:1.22.1--h96c455f_0 samtools quickcheck -v "\$1"
}

#中間ファイルの削除
remove_files() {
    local f
    for f in "\$@"; do
        if [ -f "\$f" ]; then
            rm -f -- "\$f" && echo "[Delete] \$f"
        fi
    done
}

#######################################
#fastqc
#######################################

#fastqcの実行
singularity exec /usr/local/biotools/f/fastqc:0.12.1--hdfd78af_0 fastqc \\
--nogroup -q -t \${SLURM_CPUS_PER_TASK} \\
-o ${output_raw_fastqc} \\
\${FASTQ_PATH} \${FASTQ_PATH/_1./_2.}

#エラーリストの作成
raw_fastqc_status=\$?
if [ \$raw_fastqc_status -ne 0 ]; then
    echo \${FASTQ_PATH} > ${error}/fastqc_\${sample_name}
fi

#######################################
#fastpによるトリミング
#######################################

#出力ディレクトリではtrimmed, unpaired, html_reports, json_reportsの4種類のディレクトリが生成される
#f17=5'末端のアダプター除去後のファイル, logs=logファイル
#trimmed=トリミング後のファイル, unpaired=ペアの片方が除去されてしまったファイル, html/json_reports=html/jsonレポートを保存する

###個別出力ディレクトリの作成###
#トリミング後fastq
TRIMMED_DIR="${output_trim}/trimmed"
#unpaired_fastq
UNPAIRED_DIR="${output_trim}/unpaired"
#htmlレポート
HTML_REPORTS_DIR="${output_trim}/html_reports"
#jsonレポート
JSON_REPORTS_DIR="${output_trim}/json_reports"
#ディレクトリ作成
mkdir -p "${output_trim}/trimmed"
mkdir -p "${output_trim}/unpaired"
mkdir -p "${output_trim}/html_reports"
mkdir -p "${output_trim}/json_reports"

  
# リバースファイルを指定 (_1.fq.gz -> _2.fq.gz)
FASTQ_PATH_rev=\$(echo "\${FASTQ_PATH}" | sed 's/_1\./_2\./')

#出力ファイル名の指定
out_fwd="\$TRIMMED_DIR/\${sample_name}_1_trimmed.fq.gz"
out_rev="\$TRIMMED_DIR/\${sample_name}_2_trimmed.fq.gz"
out_fwd_unpaired="\$UNPAIRED_DIR/\${sample_name}_1_unpaired.fq.gz"
out_rev_unpaired="\$UNPAIRED_DIR/\${sample_name}_2_unpaired.fq.gz"

#fastpによる低クオリティリード/塩基、アダプター配列、poly-G、短リードの除去
fastp-1.1.0 \\
-i "\${FASTQ_PATH}" \\
-I "\${FASTQ_PATH_rev}" \\
-o "\$out_fwd" \\
-O "\$out_rev" \\
--unpaired1 "\$out_fwd_unpaired" \\
--unpaired2 "\$out_rev_unpaired" \\
--html "\$HTML_REPORTS_DIR/\${sample_name}_fastp_report.html" \\
--json "\$JSON_REPORTS_DIR/\${sample_name}_fastp_report.json" \\
--detect_adapter_for_pe \\
--allow_gap_overlap_trimming \\
-l 50 \\
-g \\
-3 \\
--cut_tail_mean_quality 30 \\
-c \\
-w \${SLURM_CPUS_PER_TASK}

#エラーリスト作成
if [ \$? -ne 0 ]; then
    echo \${sample_name} > ${error}/trim_\${sample_name}
    exit 1
fi

#unpaired fastqは以降の処理で使わないため削除
remove_files "\$out_fwd_unpaired" "\$out_rev_unpaired"

#マージ済みfastqの削除（元データへのリンクや、元データから再作成できないものは削除しない）
if [ \$raw_fastqc_status -eq 0 ] && grep -Fxq -- "\${FASTQ_PATH}" "${removable_fastq_list}" \
&& [ ! -L "\${FASTQ_PATH}" ] && [ ! -L "\${FASTQ_PATH_rev}" ]; then
    remove_files "\${FASTQ_PATH}" "\${FASTQ_PATH_rev}"
fi

#######################################
#トリム後fastqc
#######################################

#fastqcの実行
singularity exec /usr/local/biotools/f/fastqc:0.12.1--hdfd78af_0 fastqc \\
--nogroup -q -t \${SLURM_CPUS_PER_TASK} \\
-o ${output_trim_fastqc} \\
\${out_fwd} \${out_rev}

#エラーリストの作成
trim_fastqc_status=\$?
if [ \$trim_fastqc_status -ne 0 ]; then
    echo \${sample_name} > ${error}/trim_fastqc_\${sample_name}
fi

#######################################
#bwa-memマッピング
#######################################

#マッピングの実行とソート
singularity exec /usr/local/biotools/b/bwa-mem2:2.3--he70b90d_0 bwa-mem2 mem \\
-t \${SLURM_CPUS_PER_TASK} \\
-M \\
-R "@RG\tID:\${sample_name}\tLB:Hackflex_practice\tPL:ILLUMINA\tPU:NovaseqX\tSM:\${sample_name}" \\
${reference_file} \\
\${out_fwd} \\
\${out_rev} \\
| singularity exec /usr/local/biotools/s/samtools:1.22.1--h96c455f_0 samtools \\
sort -@ \${SLURM_CPUS_PER_TASK} \\
> ${output_bam}/\${sample_name}_sorted.bam

#エラーリスト作成
if [ \$? -ne 0 ]; then
    echo \${FASTQ_PATH} > ${error}/bwa_\${sample_name}
    exit 1
fi

#ソート後bamファイルのインデックス作成
singularity exec /usr/local/biotools/s/samtools:1.22.1--h96c455f_0 samtools index \\
${output_bam}/\${sample_name}_sorted.bam \\
-@ \${SLURM_CPUS_PER_TASK}

#エラーリスト作成
if [ \$? -ne 0 ] || ! check_bam ${output_bam}/\${sample_name}_sorted.bam; then
    echo \${FASTQ_PATH} > ${error}/bwa_\${sample_name}
    exit 1
fi

#トリミング後fastqの削除（fastqcが失敗した場合は再実行できるように残す）
if [ \$trim_fastqc_status -eq 0 ]; then
    remove_files "\$out_fwd" "\$out_rev"
fi

#######################################
#bamファイル編集
#######################################

#リードペアの情報を入力
singularity exec /usr/local/biotools/p/picard:3.4.0--hdfd78af_0 picard \\
FixMateInformation \\
-I ${output_bam}/\${sample_name}_sorted.bam \\
-O ${output_bam}/\${sample_name}_sorted_fixmate.bam \\
--SORT_ORDER coordinate \\
--ADD_MATE_CIGAR true \\
--CREATE_INDEX true \\
--VALIDATION_STRINGENCY LENIENT

#エラーリスト作成
if [ \$? -ne 0 ] || ! check_bam ${output_bam}/\${sample_name}_sorted_fixmate.bam; then
    echo \${FASTQ_PATH} > ${error}/fixmate_\${sample_name}
    exit 1
fi

#ソート後bamファイルの削除
remove_files ${output_bam}/\${sample_name}_sorted.bam ${output_bam}/\${sample_name}_sorted.bam.bai

#######################################
#重複リードの除去
#######################################

#重複リードのマークと除去
singularity exec /usr/local/biotools/p/picard:3.4.0--hdfd78af_0 picard \\
MarkDuplicates \\
-I ${output_bam}/\${sample_name}_sorted_fixmate.bam \\
-O ${output_bam}/\${sample_name}_sorted_fixmate_mkdup.bam \\
-M ${output_map_result}/\${sample_name}_mkdup_metrics.txt \\
--REMOVE_DUPLICATES true \\
--OPTICAL_DUPLICATE_PIXEL_DISTANCE 2500 \\
--CREATE_INDEX true \\
--VALIDATION_STRINGENCY LENIENT

#エラーリスト作成
if [ \$? -ne 0 ] || ! check_bam ${output_bam}/\${sample_name}_sorted_fixmate_mkdup.bam; then
    echo \${FASTQ_PATH} > ${error}/mkdup_\${sample_name}
    exit 1
fi

#FixMateInformation後bamファイルの削除
remove_files ${output_bam}/\${sample_name}_sorted_fixmate.bam ${output_bam}/\${sample_name}_sorted_fixmate.bai

#######################################
#マッピング結果の確認
#######################################

#samtools statsによるマッピング結果の確認
singularity exec /usr/local/biotools/s/samtools:1.22.1--h96c455f_0 \\
samtools stats -@ \${SLURM_CPUS_PER_TASK} ${output_bam}/\${sample_name}_sorted_fixmate_mkdup.bam > ${output_map_result}/\${sample_name}_map_result_samtools.txt

#qualimapによるマッピング結果の確認
singularity exec /usr/local/biotools/q/qualimap:2.3--hdfd78af_0 \\
qualimap bamqc -bam ${output_bam}/\${sample_name}_sorted_fixmate_mkdup.bam \\
-nt \${SLURM_CPUS_PER_TASK} \\
-outdir ${output_map_result}/\${sample_name}_qualimap


#######################################
#HaplotypeCallerによるSNPコール
#######################################

#gatkによるSNPコール
singularity exec /usr/local/biotools/g/gatk4:4.6.2.0--py310hdfd78af_0 gatk \\
HaplotypeCaller \\
-I ${output_bam}/\${sample_name}_sorted_fixmate_mkdup.bam \\
-ERC GVCF \\
-R ${reference_file} \\
-O ${output_gvcf}/\${sample_name}.g.vcf.gz \\
--heterozygosity 0.001 \\
--indel-heterozygosity 0.001 \\
--disable-read-filter NotDuplicateReadFilter

#エラーリスト作成
if [ \$? -ne 0 ] || [ ! -s ${output_gvcf}/\${sample_name}.g.vcf.gz ] || [ ! -s ${output_gvcf}/\${sample_name}.g.vcf.gz.tbi ]; then
    echo \${FASTQ_PATH} > ${error}/haplotypecaller_\${sample_name}
    exit 1
fi

#最終bamファイルの削除（keep_final_bam="false"の場合のみ）
if [ "${keep_final_bam}" = "false" ]; then
    remove_files ${output_bam}/\${sample_name}_sorted_fixmate_mkdup.bam ${output_bam}/\${sample_name}_sorted_fixmate_mkdup.bai
fi

echo "Finished successfully: \${sample_name}"

EOF


#######################################
# 2. MultiQC用スクリプト作成
#######################################
qc_script=$(mktemp ${tmp}/multiqc_${IN_DIR_NAME}_XXXXXX.sh)
cat << QC_EOF > $qc_script
#!/bin/bash

#SBATCH --job-name multiqc_${IN_DIR_NAME}
#SBATCH --partition=epyc
#SBATCH --mem-per-cpu=8G
#SBATCH --cpus-per-task=1
#SBATCH --time 0-01:00:00
#SBATCH --output ${log_dir}/null_o.log
#SBATCH --error ${log_dir}/null_e.log

#ログファイルの置き換え
exec > "${log_dir}/multiqc.log" 2>&1
rm ${log_dir}/null*

#######################################
#multiqc
#######################################
echo "Starting MultiQC..."

#生データfastqcの統合
# typo修正: singurality -> singularity
singularity exec /usr/local/biotools/m/multiqc:1.31--pyhdfd78af_0 \\
multiqc ${output_raw_fastqc} -d -o ${output_multiqc}/multiqc_fastqc_raw_${IN_DIR_NAME}

#トリム後fastqcの統合
singularity exec /usr/local/biotools/m/multiqc:1.31--pyhdfd78af_0 \\
multiqc ${output_trim_fastqc} -d -o ${output_multiqc}/multiqc_fastqc_trim_${IN_DIR_NAME}

#マッピング結果の統合
singularity exec /usr/local/biotools/m/multiqc:1.31--pyhdfd78af_0 \\
multiqc ${output_map_result} -d -o ${output_multiqc}/multiqc_map_${IN_DIR_NAME}

echo "MultiQC completed."
QC_EOF


#######################################
# 3. ジョブの連続投入
#######################################

# アレイジョブを投入し、ジョブIDを取得 (--parsableオプション使用)
job_id=$(sbatch --parsable $analysis_script)
echo "Submitted Analysis Array Job ID: $job_id"

# アレイジョブの終了(afterany:成功失敗問わず)を待ってMultiQCを投入
sbatch --dependency=afterany:$job_id $qc_script
echo "Submitted MultiQC Job (Dependent on $job_id)"

#dpMIGとの変更点
#サンプルIDリストの作成
#WGSではより単純なファイル名でも扱えるようにしている
#fastp
#5'側のトリミングを行っていない
#アダプターfastaファイルを指定していない
#Markduplicates
#重複リードは除去するようにしている
#中間ファイル
#各ステップの成功を確認した後，不要になった中間ファイルを削除している
#途中のステップが失敗した場合は，その個体の処理を終了する

