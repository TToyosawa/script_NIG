#!/bin/bash

#######################################
#入力ディレクトリの指定（rawvcfディレクトリを指定）
#######################################
output_rawvcf=$1
# 入力チェック
if [ -z "$output_rawvcf" ]; then
    echo "Error: input(rawvcf) directory not specified."
    exit 1
fi

#######################################
#ライブラリ調整方法，リファレンスファイルの指定
#マーク後/フィルタリング後ファイル名の指定
#######################################
seq_method="dpMIG"
reference_file="${HOME}/reference/Lmacu_1.1_genome_nscaffold.fna"
marked_vcf="default_dp5_500_marked.vcf.gz"
filtered_vcf="default_dp5_500_filtered.vcf.gz"

#######################################
#出力ディレクトリの指定
#######################################
#各ディレクトリ変数
output_gvcf="${HOME}/gvcf/${seq_method}"
samplelist_dir="${HOME}/samplelists/${seq_method}"
chrlist_dir="${HOME}/chrlists"
output_hardfiltering="${HOME}/hardfiltering/${seq_method}"
log_dir="${HOME}/log/hardfiltering/${seq_method}"
error="${HOME}/error/hardfiltering/${seq_method}"
tmp="${HOME}/tmp"

#出力ディレクトリがない場合に作成
mkdir -p ${output_gvcf}
mkdir -p ${samplelist_dir}
mkdir -p ${chrlist_dir}
mkdir -p ${output_hardfiltering}
mkdir -p ${log_dir}
mkdir -p ${error}

#サンプル数の取得
sample_number=\$(find -L "${output_gvcf}" -type f -name "*.g.vcf.gz" | xargs -n 1 basename | sort | uniq | wc -l)

#######################################
#スクリプトの作成
#######################################
script=$(mktemp ${tmp}/hardfiltering_${seq_method}_XXXXXX.sh)
cat << EOF > $script
#!/bin/bash

#SBATCH --job-name hardfiltering_$(date +%Y%m%d)
#SBATCH --partition=epyc
#SBATCH --mem-per-cpu=16G
#SBATCH --cpus-per-task=8
#SBATCH --time 0-12:00:00
#SBATCH --output ${log_dir}/null_o.log
#SBATCH --error ${log_dir}/null_e.log

#ログファイルの書き換え
exec > "${log_dir}/$(basename ${marked_vcf} _marked.vcf.gz).log" 2>&1
rm ${log_dir}/null*

#######################################
#染色体リストの読み込み
#######################################
chrlist="${chrlist_dir}/$(basename ${reference_file} .fna).txt"
grep ">" ${reference_file} | sed 's/>//' | awk '{print $1}' > \${chrlist}

#######################################
#染色体ごとのVCFを結合
#######################################
cat \${chrlist} | while read chrom; do
  ls ${output_rawvcf}/${chrom}/${chrom}.vcf.gz
done \\
| xargs singularity exec /usr/local/biotools/b/bcftools:1.22--h3a4d415_1 \\
bcftools concat --threads \${SLURM_CPUS_PER_TASK} -O u \\
| singularity exec /usr/local/biotools/b/bcftools:1.22--h3a4d415_1 \\
bcftools sort --threads \${SLURM_CPUS_PER_TASK} -T ${tmp} -O z -o ${output_rawvcf}/raw_${sample_number}.vcf.gz

#エラーリスト作成
if [ \$? -ne 0 ]; then
    echo "error" > ${error}/concatenate_vcf
    exit 1
fi

#######################################
#ハードフィルタリング
#######################################

# インデックスがなければ作成
if [ ! -e ${output_rawvcf}/raw.vcf.gz.tbi ]; then
  singularity exec /usr/local/biotools/g/gatk4:4.6.2.0--py310hdfd78af_0 \\
  gatk IndexFeatureFile -I ${output_rawvcf}/raw.vcf.gz
fi

#エラーリスト作成
if [ \$? -ne 0 ]; then
    echo "error" > ${error}/make_tbi
    exit 1
fi

#フィルタリング対象をマーク
singularity exec /usr/local/biotools/g/gatk4:4.6.2.0--py310hdfd78af_0 \\
gatk --java-options "-Xmx100g" VariantFiltration \\
-V ${output_rawvcf}/raw.vcf.gz \\
-O ${output_hardfiltering}/${marked_vcf} \\
-filter "QD<2.0" --filter-name "QD2" \\
-filter "SOR>3.0" --filter-name "SOR3" \\
-filter "FS>60.0" --filter-name "FS60" \\
-filter "MQ<30.0" --filter-name "MQ30" \\
-filter "ExcessHet>30.0" --filter-name "ExcessHet30" \\
-filter "MQRankSum<-12.5" --filter-name "MQRankSum-12.5" \\
-filter "ReadPosRankSum<-8.0" --filter-name "ReadPosRankSum-8" \\
-G-filter "DP<5" --genotype-filter-name "DPlt5" \\
-G-filter "DP>500" --genotype-filter-name "DPgt500"

#エラーリスト作成
if [ \$? -ne 0 ]; then
    echo "error" > ${error}/mark_vcf
    exit 1
fi

#フィルタリング対象を除去
singularity exec /usr/local/biotools/g/gatk4:4.6.2.0--py310hdfd78af_0 \\
gatk --java-options "-Xmx100g" SelectVariants \\
-V ${output_hardfiltering}/${marked_vcf} \\
-O ${output_hardfiltering}/${filtered_vcf} \\
--exclude-filtered \\
--set-filtered-gt-to-nocall \\
--select-type-to-include SNP \\
--select-type-to-include NO_VARIATION

#エラーリスト作成
if [ \$? -ne 0 ]; then
    echo "error" > ${error}/hardfiltering
    exit 1
fi

EOF

sbatch $script
echo "Submitted job script: $script"