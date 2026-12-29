#!/usr/bin/env python3
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import argparse

def main():
    parser = argparse.ArgumentParser(description='Plot memory-optimized genome-wide depth profile.')
    parser.add_argument('-i', '--input', required=True, help='Input TSV file from bcftools query')
    parser.add_argument('-o', '--output', required=True, help='Output image file (e.g., profile.png)')
    parser.add_argument('-c', '--chrom', help='Specific chromosome to plot (optional)')
    parser.add_argument('-w', '--window', type=int, default=100000, help='Window size in bp for averaging (default: 100000)')
    parser.add_argument('--ymax', type=int, help='Maximum Y-axis value')
    args = parser.parse_args()

    print(f"[INFO] Loading data in memory-optimized mode...")
    df = pd.read_csv(args.input, sep='\t')
    df.columns = [col.split(']')[-1].replace(':DP', '').replace(':GQ', '') for col in df.columns]
    
    if args.chrom:
        df = df[df['CHROM'] == args.chrom]

    print(f"[INFO] Calculating average over {args.window} bp windows...")
    # 1. POSを指定したウィンドウサイズの区画に丸める
    df['Window_POS'] = (df['POS'] // args.window) * args.window
    
    # ---------------------------------------------------------
    # ★追加修正: CHROM, POS, Window_POS 以外の列（個体のデータ）をすべて数値型に変換
    # errors='coerce' により、VCF特有の '.'（ドット）などは自動的に欠損値(NaN)に変換されます
    # ---------------------------------------------------------
    sample_cols = [col for col in df.columns if col not in ['CHROM', 'POS', 'Window_POS']]
    for col in sample_cols:
        df[col] = pd.to_numeric(df[col], errors='coerce')
    
    # 2. 染色体とウィンドウでグループ化し、平均値を計算（数値型になったので成功する）
    df_binned = df.drop(columns=['POS']).groupby(['CHROM', 'Window_POS']).mean().reset_index()

    print("[INFO] Melting dataframe for visualization...")
    df_melted = df_binned.melt(id_vars=['CHROM', 'Window_POS'], var_name='Sample', value_name='Depth')

    print("[INFO] Plotting...")
    plt.figure(figsize=(15, 6))
    
    sns.lineplot(data=df_melted, x='Window_POS', y='Depth', hue='Sample', alpha=0.8, linewidth=1.5)

    plt.title(f'Genome-wide Profile ({args.chrom if args.chrom else "All Chromosomes"}, {args.window//1000}kb Window Avg)')
    plt.xlabel('Genomic Position (bp)')
    plt.ylabel('Average Value')
    
    if args.ymax:
        plt.ylim(0, args.ymax)

    plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left')
    plt.tight_layout()

    plt.savefig(args.output, dpi=300)
    print(f"[INFO] Saved to {args.output}")

if __name__ == '__main__':
    main()