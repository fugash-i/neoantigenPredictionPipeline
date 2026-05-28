# RNA-seq Splice Neoantigen Prediction Pipeline

RNA-seqデータからスプライシング由来のネオ抗原（Splice-derived Neoantigens）を予測するバイオインフォマティクス・パイプラインです。データの取得からマッピング、新規スプライシングイベント（Exon Skipping, Retained Intron）の検出、そしてMHC結合親和性の予測までを自動化します。

## 特徴

*   **データ取得の自動化**: `fasterq-dump` を使用してSRAからFastqファイルを自動取得します。
*   **スプライスを考慮したマッピング**: **HISAT2** (`--dta` モード) を採用し、後続のトランスクリプトームアセンブリに最適化しています。
*   **新規イベントの検出**:
    *   **StringTie**: サンプル固有のGTFをアセンブリし、リファレンスにないアイソフォームを補足します。
    *   **rMATS**: カスタムGTFを用いて、未知のスプライシングイベント（SE, RI）を高精度に検出します。
*   **高精度なペプチド生成**:
    *   変異箇所（スプライスジャンクションやイントロン境界）に特化してペプチド配列を抽出します。
    *   **フレーム補正機能**: 参照プロテオームとアライメントを行うことで、正しい読み枠（Reading Frame）を自動推定して翻訳します。
*   **MHC結合予測**: **netMHCpan-4.1** および **MHCflurry 2.0** と連携し、結合親和性を予測します。

## インストール

本パイプラインはDockerによりコンテナ化されており、環境構築が容易です。

### 事前準備
*   Docker Desktop (または Docker Engine)
*   Git
*   **HISAT2 ゲノムインデックス (必須)**
    本パイプラインではマッピング時間を短縮するため、**事前構築済みのHISAT2インデックスの利用を前提**としています。お手元にインデックスがない場合（FASTA文字列のみの場合）は、パイプライン実行前にコンテナの `hisat2-build` コマンド等を用いて作成しておいてください。
    *作成コマンド例:*
    ```bash
    docker run --rm -v /path/to/data:/data neoantigen-pipeline \
      hisat2-build -p 8 /data/references/genome.fa /data/references/genome_index
    ```

### Dockerイメージのビルド

```bash
git clone https://github.com/yourusername/neoantigenPredictionPipeline.git
cd neoantigenPredictionPipeline
cd docker
docker build -t neoantigen-pipeline .
```

*注: ビルドプロセスでは Miniforge と Bioconda を使用して HISAT2 や rMATS などのツールを自動セットアップします。*

## 設定 (Configuration)

本パイプラインは、付属のGUIランチャー (`gui_launcher.py`) を使用して、画面上から直感的に設定（YAMLファイル）の作成・編集が行えます。**YAMLファイルを直接編集する手間は不要です。**

1.  **GUIランチャーの起動**:
    ```bash
    # (ローカル環境にPythonが入っている場合)
    python gui_launcher.py
    ```
2.  **設定の入力と保存**:
    画面のタブ（入力・参照・ツール設定等）に必要なパスや条件を入力し、「設定を保存」ボタンから任意の名前（例: `my_config.yaml`）で保存します。
    *   **一括入力**: `SRR1, SRR2` のように複数のSRA IDをカンマ区切りで指定可能です。
    *   **設定復元**: 次回以降は「ロード」ボタンから過去のYAML設定ファイルを読み込めます。

*(※もちろん、手動でテンプレートをコピーして直接編集することも可能です)*

    ```bash
    cp config/config.yaml my_config.yaml
    ```

    ```yaml
    # 入力データ
    samples:
      - sample_id: "SRR1234567"

    # リファレンス (GRCh38など、使用するゲノムに合わせてください)
    references:
      # ※重要: フォルダパスではなく、インデックスの「ベース名(プレフィックス)」まで指定します
      # 例: /path/to/hg38.1.ht2 の場合 -> /path/to/hg38
      genome_index: "/path/to/hisat2_index/genome"
      fasta: "/path/to/genome.fa"
      gtf: "/path/to/annotation.gtf"
      proteome: "/path/to/proteome.fa" # ※重要: フレーム補正のために必須です
    
    # 予測設定
    prediction:
      hla_alleles: ["HLA-A02:01", "HLA-B07:02"]
    ```

##  実行方法

Dockerコンテナを使用してパイプラインを実行します。カレントディレクトリとデータディレクトリをマウントする必要があります。

```bash
docker run --rm -v $(pwd):/app -v /path/to/references:/data \
    neoantigen-pipeline \
    python main.py --config config/config.yaml
```

## 出力ファイル

結果は `results/` ディレクトリ配下に、マッピング中間データと分析結果（グループごと）に分離して出力されます:

```text
results/
├── pipeline.log                    # パイプライン実行の全テキストログ（デバッグ・中断確認用）
├── alignments/                     # 全サンプル共通の中間データ（再利用可）
│   └── SRR1234567/
│       ├── step1_mapping/          # HISAT2 BAMファイル等
│       └── gtf_file/              # StringTie 個別GTF
│
└── comparisons/                    # 定義グループごとの分析結果
    └── Tumor_vs_Normal/
        ├── merged.gtf              # マージ済みアノテーション
        ├── rmats_out/              # rMATS 検出結果 (JC.txt 等)
        ├── step3_peptide/          # candidates.csv (生成スプライスペプチド配列)
        └── step4_prediction/       # MHC結合予測リスト (netmhcpan_neoantigens.csv, mhcflurry_neoantigens.csv)
```

## 必要要件 (Docker内で自動構成されます)

*   **HISAT2**
*   **StringTie**
*   **rMATS** (v4.1.2+)
*   **netMHCpan-4.1** (※必須ではありません。アカデミックライセンスが必要なためDocker内には同梱されていません。直接実行したい場合は別途インストールとパスの設定が必要です)
*   **MHCflurry**
*   Python 3.9+ (BioPython, Pandas, PySAM)

## ライセンス

[MIT License](LICENSE)
