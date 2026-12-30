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

## 中間ファイルの削除（WGS/01_NIG_fastq2gvcf_WGS.sh）
`--step all`（標準）で実行した場合、各処理の成功を確認した後に、不要になった中間ファイルを個体ごとに削除する

| 削除するファイル | 削除のタイミング |
| --- | --- |
| unpaired fastq | fastpの成功後 |
| トリミング後fastq | マッピングの成功後 |
| レーン別の`*_sorted.bam`（複数レーンの場合） | BAMの結合の成功後 |
| 重複除去前の`*_sorted.bam` / `*_merged_sorted.bam` | MarkDuplicatesの成功後 |
| 最終BAM（`*_mkdup.bam`） | 標準では残す。`--delete-final-bam`を指定するとgvcfの作成後に削除 |

* 入力ディレクトリの元fastqは削除しない
* 途中の処理が失敗した個体は、その処理の入力を残して終了する（出力ディレクトリの`error/`に記録）
* `--step`で処理を個別に指定した場合は、中間ファイルを削除しない

## スクリプトの解説
後日追記予定
