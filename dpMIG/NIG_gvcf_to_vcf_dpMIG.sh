#!/bin/bash

#######################################
#入力ディレクトリの指定（g.vcf.gzが入っているディレクトリを指定する）
#######################################
IN_DIR=$1
# 入力チェック
if [ -z "$IN_DIR" ]; then
    echo "Error: Input directory not specified."
    exit 1
fi

#######################################
#ライブラリ調整方法，リファレンスファイルの指定
#######################################
seq_method="dpMIG"
reference_file="${HOME}/reference/Lmacu_1.1_genome_nscaffold.fna"

#######################################
#出力ディレクトリの指定
#######################################
#各ディレクトリ変数
samplelist_dir="${HOME}/samplelists/${seq_method}"
chrlist_dir="${HOME}/chrlists"
combined_gvcf_dir="${HOME}/combined_gvcf/${seq_method}"
log_dir="${HOME}/log/joint_genotyping/${seq_method}"
output_genomicsdbimport="${HOME}/genomicsdb/${seq_method}"
output_rawvcf="${HOME}/rawvcf/${seq_method}"
error="${HOME}/error/joint_genotyping/${seq_method}"
tmp="${HOME}/tmp"

#出力ディレクトリがない場合に作成
mkdir -p ${samplelist_dir}
mkdir -p ${chrlist_dir}
mkdir -p ${combined_gvcf_dir}
mkdir -p ${log_dir}
mkdir -p ${output_genomicsdbimport}
mkdir -p ${output_rawvcf}
mkdir -p ${error}

#######################################
#GenomicsDBImport用のサンプルリストの作成
#######################################
samplelist=${samplelist_dir}/joint_sample_list_$(date +%Y%m%d).txt
find -L "${IN_DIR}" -type f -name "*.g.vcf.gz" | xargs -n 1 basename | sort | uniq > ${samplelist}

#チェック処理
TOTAL_FILES=$(wc -l < "$samplelist")
if [ "$TOTAL_FILES" -eq 0 ]; then
    echo "Error: No *.g.vcf.gz files found in ${IN_DIR}"
    exit 1
fi
echo "Total samples to process: $TOTAL_FILES"

#サンプルリスト名の更新
mv ${samplelist} ${samplelist_dir}/joint_sample_list_$(date +%Y%m%d)_${TOTAL_FILES}.txt
samplelist=${samplelist_dir}/joint_sample_list_$(date +%Y%m%d)_${TOTAL_FILES}.txt

#######################################
#同一個体のマージ
#######################################
mkdir -p "${HOME}/combined_gvcf"
while read ID; do
    ID=$(basename ${ID} .g.vcf.gz)
    files=$(find "${IN_DIR}" -name "${ID}.g.vcf.gz")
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
          -R "${reference_file}" ${v_args} -O "${out_gvcf}"
    else
        # 1つの場合はシンボリックリンクを作成
        echo "  Linking single file for $ID..."
        ln -sf $(echo "${files}") "${out_gvcf}"
        ln -sf $(echo "${files}.tbi") "${out_gvcf}.tbi"
    fi
done < ${samplelist}

#######################################
#染色体リストの作成
#######################################
chrlist="${chrlist_dir}/$(basename ${reference_file} .fna).txt"
grep ">" ${reference_file} | sed 's/>//' | awk '{print $1}' > ${chrlist}
TOTAL_CHRS=$(wc -l < "${chrlist}")
echo "Total Chromosomes: ${TOTAL_CHRS}"

#######################################
#samplemapの作成
#######################################
samplepath="${samplelist_dir}/joint_samplepath.txt"
find ${combined_gvcf_dir} -name "*.g.vcf.gz" > ${samplepath}
sample_number=$(cat ${samplepath} | wc -l)
samplemap="${samplelist_dir}/samplemap_${sample_number}.txt"

echo "Creating sample map..."
while read GVCF; do
    #サンプル名のみの抜き出し
    ID=$(basename ${GVCF} .g.vcf.gz)
    echo -e "${ID}\t${GVCF}" >> ${samplemap}
done < ${samplepath}

rm -f ${samplepath}

#######################################
#スクリプト作成
#######################################
script=$(mktemp ${tmp}/joint_genotyping_${seq_method}_XXXXXX.sh)

cat << EOF > $script
#!/bin/bash

#SBATCH --job-name joint_genotyping_$(date +%Y%m%d)
#SBATCH --partition=epyc
#SBATCH --mem-per-cpu=64G
#SBATCH --cpus-per-task=1
#SBATCH --time 1-00:00:00
#SBATCH --array=1-${TOTAL_CHRS}
#SBATCH --output ${log_dir}/null_o.log
#SBATCH --error ${log_dir}/null_e.log

#タスクIDに対応する染色体番号を取得
chr_num=\$(sed -n "\${SLURM_ARRAY_TASK_ID}p" "${chrlist}")

#染色体毎のアウトプットディレクトリの作成
GENDB="${output_genomicsdbimport}/\${chr_num}"
RAWVCF="${output_rawvcf}/\${chr_num}"
mkdir -p \${RAWVCF}

#ログファイルの書き換え
exec > "${log_dir}/\${chr_num}_$(date +%Y%m%d)_${sample_number}.log" 2>&1
rm ${log_dir}/null*

echo "Processing Chromosome: \${chr_num}"

#######################################
#GenomicsDBImport
#######################################

# 既存のGenomicsDBImportの結果ディレクトリを削除する
if [ -d "\${GENDB}" ]; then rm -rf "\${GENDB}"; fi

#GenomicsDBImportの実行
singularity exec /usr/local/biotools/g/gatk4:4.6.2.0--py310hdfd78af_0 \\
gatk --java-options '-Xmx64g' GenomicsDBImport \\
--sample-name-map ${samplemap} \\
-L \${chr_num} \\
--genomicsdb-workspace-path \${GENDB}

#エラーリストの作成
if [ \$? -ne 0 ]; then
    echo \${chr_num} >> ${error}/genomicsdbimport_\${chr_num}_$(date +%Y%m%d)
fi

#######################################
#GenotypeGVCFs
#######################################

#GenotypeGVCFsの実行
singularity exec /usr/local/biotools/g/gatk4:4.6.2.0--py310hdfd78af_0 \\
gatk --java-options '-Xmx64g' GenotypeGVCFs \\
-R ${reference_file} \\
-V gendb://\${GENDB} \\
-L \${chr_num} \\
-O \${RAWVCF}/\${chr_num}.vcf.gz

#エラーリストの作成
if [ \$? -ne 0 ]; then
    echo \${chr_num} >> ${error}/genotypegvcfs_\${chr_num}_$(date +%Y%m%d)
else
    echo "Finished successfully: \${chr_num}"
fi

EOF

#######################################
#変異がない領域も含めてvcfファイルを作成（時間がかかるので別スクリプトとして投げる）
#######################################
include_non_variant_sites_script=$(mktemp ${tmp}/include_non_variant_sites_XXXXXX.sh)
cat << nvar_EOF > ${include_non_variant_sites_script}
#!/bin/bash

#SBATCH --job-name include_non_variant_sites_$(date +%Y%m%d)
#SBATCH --partition=epyc
#SBATCH --mem-per-cpu=64G
#SBATCH --cpus-per-task=1
#SBATCH --time 1-00:00:00
#SBATCH --array=1-${TOTAL_CHRS}
#SBATCH --output ${log_dir}/null_o.log
#SBATCH --error ${log_dir}/null_e.log

#タスクIDに対応する染色体番号を取得
chr_num=\$(sed -n "\${SLURM_ARRAY_TASK_ID}p" "${chrlist}")

#染色体毎のアウトプットディレクトリの作成
GENDB="${output_genomicsdbimport}/\${chr_num}"
RAWVCF="${output_rawvcf}/\${chr_num}"
mkdir -p \${RAWVCF}

#ログファイルの書き換え
exec > "${log_dir}/include_non_variant_sites\${chr_num}_$(date +%Y%m%d)_${sample_number}.log" 2>&1
rm ${log_dir}/null*

echo "Processing Chromosome: \${chr_num}"

#GenotypeGVCFsの実行
singularity exec /usr/local/biotools/g/gatk4:4.6.2.0--py310hdfd78af_0 \\
gatk --java-options '-Xmx64g' GenotypeGVCFs \\
-R ${reference_file} \\
-V gendb://\${GENDB} \\
-L \${chr_num} \\
-O \${RAWVCF}/\${chr_num}_include_non_variant_sites.vcf.gz \\
--include_non_variant_sites true

#エラーリストの作成
if [ \$? -ne 0 ]; then
    echo \${chr_num} >> ${error}/genotypegvcfs_nvar_\${chr_num}_$(date +%Y%m%d)
else
    echo "Finished successfully: \${chr_num}"
fi

nvar_EOF

# アレイジョブを投入し、ジョブIDを取得 (--parsableオプション使用)
job_id=$(sbatch --parsable ${script})
echo "Submitted joint genotyping Array Job ID: $job_id"

# アレイジョブの終了(afterok:成功した場合のみ)を待って--include_non_variant_sitesを投入
sbatch --dependency=afterok:$job_id ${include_non_variant_sites_script}
echo "Submitted include non variant sites Job (Dependent on $job_id)"