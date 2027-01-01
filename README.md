# 遺伝研スパコン用スクリプト 
遺伝研のスパコンを使って解析するとき用のスクリプト

## 基本構造
1. オプションの読み込みと出力ディレクトリの設定
2. 一度のみ必要な処理（インデックスやサンプルリストの作成など）
3. 同じスクリプトをsbatchで投入し、個体ごと、または染色体ごとに並列処理

## 種類
WGS用は`WGS/`、dpMIG用は`dpMIG/`にある

* `01_NIG_fastq2gvcf_*.sh`：Quality check、トリミング、マッピング、SNP call（fastq~gvcf、個体ごとに並列）
* `02_NIG_gvcf2vcf_*.sh`：jointgenotyping（染色体ごとに並列）、VCFの結合、閾値の計算、hardfiltering（gvcf~vcf）
* `python/`：`02`が使う、グラフの描画と閾値の計算用のスクリプト

## 使い方
ディレクトリやファイルは絶対パスで指定する。すべてのオプションは`-h`で確認できる

### fastq~gvcf
```
bash WGS/01_NIG_fastq2gvcf_WGS.sh -i <fastqのディレクトリ> -o <出力ディレクトリ> -r <リファレンス.fna>
bash dpMIG/01_NIG_fastq2gvcf_dpMIG.sh -i <fastqのディレクトリ> -o <出力ディレクトリ> -r <リファレンス.fna> -a dpMIG/dpMIG_primer_fastp.fa
```
* fastqのファイル名は、R1が`_1`、R2が`_2`で終わり、拡張子は`.fq.gz`、`.fastq.gz`、`.fq`、`.fastq`のいずれか
* `_DKDL`以降、または`_L001`などのレーン名以降を除いた部分を個体名とし、同じ個体のファイルはBAMの段階で結合する
* gvcfは`<出力ディレクトリ>/gvcf`に出力される

### gvcf~vcf
```
bash WGS/02_NIG_gvcf2vcf_WGS.sh -i <gvcfのディレクトリ> -o <出力ディレクトリ> -r <リファレンス.fna> -v <Python仮想環境> --py WGS/python
```
* dpMIGも同じオプションで、`dpMIG/`のスクリプトを使う
* `-i`は複数回指定できる
* `--include-non-variant-sites`を付けると、変異のないサイトも`rawvcf/raw_<個体数>.vcf.gz`に出力する（πやdxyの計算用）。フィルタリング後のVCFはSNPだけになる
* 同じ個体のgvcfが複数ある場合は、gvcfではなく`01`の最終BAM（`<01の出力ディレクトリ>/intermediate/bam/*_mkdup.bam`）を結合し、変異を検出し直す。BAMが見つからない場合は、ジョブを投入せずに終了する
* フィルタリングの閾値は、SNPだけで計算する
* Javaのメモリ上限は、ジョブに割り当てたメモリの8割に自動で設定される

### 一部の処理だけを実行する場合
`-s`（`--step`）で処理を指定する

| スクリプト | 指定できる処理 |
| --- | --- |
| WGSの`01` | `fastqc_raw` `fastp` `fastqc_trim` `bwa` `picard` `qualimap` `gatk` `multiqc` |
| dpMIGの`01` | `fastqc_raw` `fastp` `fastqc_trim` `bwa` `gatk` |
| `02` | `genomicsdbimport` `genotypegvcfs` `concatenate` `calculate_threshold` `gatk_filtering` |

### 失敗した場合
失敗した個体や染色体は`<出力ディレクトリ>/error`に、詳細は`<出力ディレクトリ>/log`に記録される

## 中間ファイルの削除（WGS/01_NIG_fastq2gvcf_WGS.sh）
標準では、中間ファイルを削除しない。次のオプションを指定した場合だけ、各処理の成功を確認した後に、個体ごとに削除する

| オプション | 削除するファイル | 削除のタイミング |
| --- | --- | --- |
| `--delete-intermediate` | unpaired fastq | fastpの成功後 |
| `--delete-intermediate` | トリミング後fastq | マッピングの成功後 |
| `--delete-intermediate` | レーン別の`*_sorted.bam`（複数レーンの場合） | BAMの結合の成功後 |
| `--delete-intermediate` | 重複除去前の`*_sorted.bam` / `*_merged_sorted.bam` | MarkDuplicatesの成功後 |
| `--delete-final-bam` | 最終BAM（`*_mkdup.bam`） | gvcfの作成後（同じ個体を後で追加シーケンスする場合は指定しない） |

* 2つのオプションは、片方だけでも両方でも指定できる
* 入力ディレクトリの元fastqは削除しない
* 途中の処理が失敗した個体は、その処理の入力を残して終了する（出力ディレクトリの`error/`に記録）
* `--step`で処理を個別に指定した場合は、オプションを付けても削除しない

## スクリプトの解説
後日追記予定
