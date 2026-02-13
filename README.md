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

## スクリプトの解説
後日追記予定
