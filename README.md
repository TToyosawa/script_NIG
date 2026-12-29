# 遺伝研スパコン用スクリプト 
遺伝研のスパコンを使って解析するとき用のスクリプト

## 基本構造
1. 出力ディレクトリやアダプター配列/リファレンス配列の設定
2. 一度のみ必要な処理（インデックス作成など）
3. ヒアドキュメントによる並列処理スクリプトの記述（基本的には個体ごと）
4. sbatchでのスクリプト投入

## 種類
* Quality check & trimming & mapping & SNP call（fastq~gvcf, 個体ごとに並列, Haplotypecallerでは染色体ごとでも並列）
* jointgenotyping（gvcf~vcf, 染色体毎に並列)
* hardfiltering

(追加予定...)

## 使い方
正しく引数を指定すれば自動でできるようになっている

* Quality check~SNP callは**fastqファイル**が入っているディレクトリの絶対パスを引数に指定
* jointgenotypingは**gvcfファイル**が入っているディレクトリの絶対パスを引数に指定
* hardfilteringは**染色体毎のvcfファイル**が入っているディレクトリの絶対パスを引数に指定

## 入力fastqのファイル名（WGSのfastq~gvcfのみ）
* R1は`_1`、R2は`_2`で終わり、拡張子は`.fq.gz`、`.fastq.gz`、`.fq`、`.fastq`のいずれか
* `_DKDL`以降、または末尾のレーン名（`_L001`など）を除いた部分を個体名とし、個体名が完全に一致するファイルだけをマージする
* R2がない、または以前のマージ済みファイルが元fastqと一致しない場合は、ジョブを投入せずに終了する

## 中間ファイルの削除（WGSのfastq~gvcfのみ）
各ステップの成功を確認した後、不要になった中間ファイルを個体ごとに削除する

| 削除するファイル | 削除のタイミング |
| --- | --- |
| unpaired fastq | fastpの成功後 |
| 複数ファイルをマージしたfastq | fastpの成功後 |
| トリミング後fastq | マッピングの成功後 |
| `*_sorted.bam` | FixMateInformationの成功後 |
| `*_sorted_fixmate.bam` | MarkDuplicatesの成功後 |
| `*_sorted_fixmate_mkdup.bam` | 標準では残す。`keep_final_bam="false"`にするとgvcfの作成後に削除 |

* 引数で指定したディレクトリの元fastqは削除しない
* 途中のステップが失敗した個体は、そのステップの入力を残して処理を終了する（`~/error/WGS/`に記録）

## スクリプトの解説
後日追記予定
