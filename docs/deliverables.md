# 主要な解析オブジェクトと図の一覧（仕様書5項）

10 の解析（練習4件・本番6件）と、プラナリアの velocyto.py による論文結果の再現について、主要なファイルの置き場所・大きさ・チェックサムを並べる。

- **置き場所**：大きいファイル（h5ad・Solo.out など）は S3 のバケットに置いている。パスはバケットの中の相対パスで、バケット名は `<BUCKET>` と書く（実際の名前は `config/aws.env` の `S3_BUCKET`）。
- **run の出力**：HealthOmics の run の出力は `healthomics-runs/<run ID>/out/` にある。run ID は環境固有の実行記録なので、この一覧には書かず、
  `<RUN_ID:ワークフロー/データ名>` と書いた。実際の run ID は作業記録（リポジトリの外）にあり、渡すときに対応表を添える。
- **inputs/**：velocity の入力の h5ad（`fastq_annotated_input`・`fastq_velocity_input` の出力を写したもの）、公開ファイル（練習 A の h5ad・loom）、
  著者のラベルなど。run ID を含まないので、そのままのパスで書いた。
- **チェックサム**：大きさと CRC64NVME（S3 が計算した、ファイル全体の値）は、2026-12-09 に S3 の head-object で読んだ。sha256 は `config/datasets.yaml` に記録のあるものだけ書いた。
- **消したもの**：SRA・FASTQ・BAM（リード）は、判定の後に消した（作り直し方は各データの `summary.md` と `config/datasets.yaml` の `s3_deleted`）。この一覧には入れない。
- **作り直し方**：`scripts/list_deliverables.py local/deliverables_runs.tsv --out docs/deliverables.md`（`local/deliverables_runs.tsv` は run ID の対応表で、Git 管理外）。

## 図（リポジトリの中）

各データの図は、run の出力の図を写したもの。流線（stream）・矢印（arrow）・latent time（dynamical のみ）を、埋め込みごとに置いている。

| 解析 | フォルダ | 主な図 |
|---|---|---|
| 膵臓 GSE132188（練習 A） | `docs/reports/GSE132188/` | `GSE132188.dynamical.umap.stream.png`、`GSE132188.dynamical.umap.latent_time.png` |
| 膵臓 GSE132188（練習 B） | `docs/reports/GSE132188/practiceB/` | `GSE132188_B.dynamical.umap.stream.png`、`GSE132188_B.unspliced_fraction_by_clusters.png` |
| 歯状回 GSE95315（練習 A） | `docs/reports/GSE95315/` | `GSE95315.dynamical.umap.stream.png` |
| プラナリア GSE103633（scVelo での試行・velocyto.py の再現） | `docs/reports/GSE103633/` | `GSE103633.dynamical.tsne.stream.png`、`GSE103633.velocyto_repro.tsne.grid.png` |
| ① GSE98664 | `docs/reports/GSE98664/` | `GSE98664_TC.dynamical.umap.stream.png`、`GSE98664_TC.dynamical.umap.latent_time.png` |
| ② GSE229578 | `docs/reports/GSE229578/` | `GSE229578_SEM.stochastic.umap.stream.png`、`GSE229578_SEM.dynamical.umap.latent_time.png` |
| ② GSE122662 | `docs/reports/GSE122662/` | `GSE122662_serum_late.stochastic.umap.stream.png`、`GSE122662_serum_late.dynamical.fle.latent_time.png` |
| ③ GSE288441 | `docs/reports/GSE288441/` | `GSE288441_SoxC.dynamical.umap.stream.png`、`GSE288441_SoxC.dynamical.umap.latent_time.png` |
| ④ GSE146736 | `docs/reports/GSE146736/` | `GSE146736_Female3.stochastic.umap.stream.png`、`GSE146736_Female3.dynamical.umap.latent_time.png` |
| ④ GSE200198 | `docs/reports/GSE200198/` | `GSE200198_planula2d.stochastic.umap.stream.png`、`GSE200198_planula2d.dynamical.umap.latent_time.png` |
| 比べる図（6章） | `docs/report/figures/` | `fig_unspliced_vs_velocity.png`（値は `unspliced_vs_velocity.tsv`） |

## S3 のファイル

<!-- list_deliverables.py: begin -->

### 膵臓 GSE132188（練習 A）

| 中身 | S3 のパス（s3://<BUCKET>/ の下） | 大きさ | CRC64NVME | sha256（datasets.yaml に記録のあるもの） |
|---|---|---|---|---|
| velocity の h5ad（stochastic・dynamical） | `healthomics-runs/<RUN_ID:velocity_batch/GSE132188>/out/velocity_h5ad/0/GSE132188.stochastic.h5ad` | 97.6 MB（102,319,961 B） | `/xJC59qEOGQ=` | — |
| velocity の h5ad（stochastic・dynamical） | `healthomics-runs/<RUN_ID:velocity_batch/GSE132188>/out/velocity_h5ad/1/GSE132188.dynamical.h5ad` | 216.8 MB（227,323,368 B） | `ZpHRy8z8YQc=` | — |
| 指標（CBDir・ICVCoh など） | `healthomics-runs/<RUN_ID:velocity_batch/GSE132188>/out/metrics/0/GSE132188.metrics.json` | 8.7 KB（8,919 B） | `f6oDaAHQsm0=` | — |
| 版と条件の記録 | `healthomics-runs/<RUN_ID:velocity_batch/GSE132188>/out/run_info/0/GSE132188.run_info.json` | 4.9 KB（5,056 B） | `ZUYkIO68MfI=` | — |
| h5ad・loom（velocity の入力、または公開ファイル） | `inputs/GSE132188/endocrinogenesis_day15.h5ad` | 50.0 MB（52,477,898 B） | `Q/lk31uAtks=` | — |

### 歯状回 GSE95315（練習 A）

| 中身 | S3 のパス（s3://<BUCKET>/ の下） | 大きさ | CRC64NVME | sha256（datasets.yaml に記録のあるもの） |
|---|---|---|---|---|
| velocity の h5ad（stochastic・dynamical） | `healthomics-runs/<RUN_ID:velocity_batch/GSE95315>/out/velocity_h5ad/2/GSE95315.stochastic.h5ad` | 70.4 MB（73,803,370 B） | `+0ERxmgDxko=` | — |
| velocity の h5ad（stochastic・dynamical） | `healthomics-runs/<RUN_ID:velocity_batch/GSE95315>/out/velocity_h5ad/3/GSE95315.dynamical.h5ad` | 141.5 MB（148,394,075 B） | `z/IRmhpyi2g=` | — |
| 指標（CBDir・ICVCoh など） | `healthomics-runs/<RUN_ID:velocity_batch/GSE95315>/out/metrics/1/GSE95315.metrics.json` | 8.6 KB（8,838 B） | `2ncy4JQ9hAE=` | — |
| 版と条件の記録 | `healthomics-runs/<RUN_ID:velocity_batch/GSE95315>/out/run_info/1/GSE95315.run_info.json` | 5.3 KB（5,447 B） | `hnoSV+I5EQo=` | — |
| h5ad・loom（velocity の入力、または公開ファイル） | `inputs/GSE95315/10X43_1.h5ad` | 23.7 MB（24,878,752 B） | `mBQeQvTqVEo=` | — |

### プラナリア GSE103633（練習 A、scVelo での試行）

| 中身 | S3 のパス（s3://<BUCKET>/ の下） | 大きさ | CRC64NVME | sha256（datasets.yaml に記録のあるもの） |
|---|---|---|---|---|
| velocity の h5ad（stochastic・dynamical） | `healthomics-runs/<RUN_ID:velocity_batch/GSE103633>/out/velocity_h5ad/4/GSE103633.stochastic.h5ad` | 36.8 MB（38,543,610 B） | `VJ+XtQ3tat4=` | — |
| velocity の h5ad（stochastic・dynamical） | `healthomics-runs/<RUN_ID:velocity_batch/GSE103633>/out/velocity_h5ad/5/GSE103633.dynamical.h5ad` | 47.9 MB（50,261,301 B） | `3k1rvT4It1A=` | — |
| 指標（CBDir・ICVCoh など） | `healthomics-runs/<RUN_ID:velocity_batch/GSE103633>/out/metrics/2/GSE103633.metrics.json` | 11.7 KB（11,939 B） | `XQ7YSK9Ig2Q=` | — |
| 版と条件の記録 | `healthomics-runs/<RUN_ID:velocity_batch/GSE103633>/out/run_info/2/GSE103633.run_info.json` | 7.3 KB（7,478 B） | `aRAtGBm6oEY=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE103633/Planaria_Seurat_annot.csv` | 3.6 MB（3,775,327 B） | `Etx14+fKHr4=` | — |
| h5ad・loom（velocity の入力、または公開ファイル） | `inputs/GSE103633/all_sgete_4GU75.loom.gz` | 54.4 MB（57,009,018 B） | `ZOpezGDhTw8=` | — |

### プラナリア GSE103633（velocyto.py による論文結果の再現）

| 中身 | S3 のパス（s3://<BUCKET>/ の下） | 大きさ | CRC64NVME | sha256（datasets.yaml に記録のあるもの） |
|---|---|---|---|---|
| velocyto.py の推定の結果（npz） | `healthomics-runs/<RUN_ID:velocyto_repro/GSE103633>/out/fit_npz/GSE103633.velocyto.npz` | 31.0 MB（32,464,998 B） | `sUEmn485IJw=` | — |
| 指標 | `healthomics-runs/<RUN_ID:velocyto_repro/GSE103633>/out/metrics/GSE103633.velocyto.metrics.json` | 23.9 KB（24,481 B） | `yFi6NBGhLMA=` | — |
| 版と条件の記録 | `healthomics-runs/<RUN_ID:velocyto_repro/GSE103633>/out/run_info/GSE103633.velocyto.run_info.json` | 7.0 KB（7,130 B） | `J1cL9b9b8ac=` | — |
| velocyto.py の推定の結果（npz） | `healthomics-runs/<RUN_ID:velocyto_repro/GSE103633-psc1>/out/fit_npz/GSE103633.velocyto.npz` | 30.8 MB（32,304,551 B） | `C8L192C2Jmw=` | — |
| 指標 | `healthomics-runs/<RUN_ID:velocyto_repro/GSE103633-psc1>/out/metrics/GSE103633.velocyto.metrics.json` | 23.8 KB（24,407 B） | `JcXJYp528jM=` | — |
| 版と条件の記録 | `healthomics-runs/<RUN_ID:velocyto_repro/GSE103633-psc1>/out/run_info/GSE103633.velocyto.run_info.json` | 7.0 KB（7,155 B） | `NMzC9BpDdrQ=` | — |

### 膵臓 GSE132188（練習 B）

| 中身 | S3 のパス（s3://<BUCKET>/ の下） | 大きさ | CRC64NVME | sha256（datasets.yaml に記録のあるもの） |
|---|---|---|---|---|
| STARsolo の出力（Solo.out の tar.gz） | `healthomics-runs/<RUN_ID:fastq_counts/SRR9201794>/out/solo_out_tar/SRR9201794.Solo.out.tar.gz` | 1.4 GB（1,466,230,126 B） | `/3e6ygHqpKM=` | — |
| velocity の h5ad（stochastic・dynamical） | `healthomics-runs/<RUN_ID:velocity_batch/GSE132188_B>/out/velocity_h5ad/0/GSE132188_B.stochastic.h5ad` | 102.0 MB（106,906,987 B） | `QtKUrzk1qM8=` | — |
| velocity の h5ad（stochastic・dynamical） | `healthomics-runs/<RUN_ID:velocity_batch/GSE132188_B>/out/velocity_h5ad/1/GSE132188_B.dynamical.h5ad` | 219.3 MB（229,923,536 B） | `zvB1whh341s=` | — |
| 指標（CBDir・ICVCoh など） | `healthomics-runs/<RUN_ID:velocity_batch/GSE132188_B>/out/metrics/0/GSE132188_B.metrics.json` | 8.7 KB（8,922 B） | `QT2KWO71xrs=` | — |
| 版と条件の記録 | `healthomics-runs/<RUN_ID:velocity_batch/GSE132188_B>/out/run_info/0/GSE132188_B.run_info.json` | 5.0 KB（5,070 B） | `klDJnIZOAAI=` | — |
| h5ad・loom（velocity の入力、または公開ファイル） | `inputs/GSE132188_B/GSE132188_B.h5ad` | 133.9 MB（140,380,498 B） | `JFuowEZf3wA=` | `f850890929483c66f075511449bb613ba8b62c395174cab105e0cdd2b689a526` |

### ① GSE98664

| 中身 | S3 のパス（s3://<BUCKET>/ の下） | 大きさ | CRC64NVME | sha256（datasets.yaml に記録のあるもの） |
|---|---|---|---|---|
| STARsolo の出力（Solo.out の tar.gz） | `healthomics-runs/<RUN_ID:fastq_counts/GSE98664_TC_00h>/out/solo_out_tar/GSE98664_TC_00h.Solo.out.tar.gz` | 40.4 MB（42,355,088 B） | `IU17eGo2yf0=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE98664/GSE98664_TC.annotation.csv` | 26.7 KB（27,323 B） | `vz8wTYpIqf0=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE98664/GSE98664_TC.barcodes.tsv` | 7.0 KB（7,157 B） | `hAX7mpl8Nos=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE98664/GSE98664_TC.cell_id_map.tsv` | 21.4 KB（21,925 B） | `j43uVJimzeA=` | `681b4a022639aac09fd37b59f4017923910c0a8837a7f466012876dcd7d551bb` |
| 入力（ラベル・アノテーションなど） | `inputs/GSE98664/GSE98664_TC_00h.barcodes.tsv` | 1.5 KB（1,530 B） | `PwN/sbkzqR8=` | `e741befe1ae53e9b3f6b409b4ca09d9223cbc9e892d8e4cd042a16047c3e673f` |
| 入力（ラベル・アノテーションなど） | `inputs/GSE98664/GSE98664_TC_12h.barcodes.tsv` | 1.1 KB（1,156 B） | `QS5bfHDH0vU=` | `fa353d751eed3e73c31c4f19cfdebb82f569d99bc8e224840d6087acb4084517` |
| 入力（ラベル・アノテーションなど） | `inputs/GSE98664/GSE98664_TC_24h.barcodes.tsv` | 1.5 KB（1,530 B） | `J7TYwi7Xt4Q=` | `6aec4f55625b982defd2dbd03148cbd7d1132540ffd9eaadf953ad0870170f5e` |
| 入力（ラベル・アノテーションなど） | `inputs/GSE98664/GSE98664_TC_48h.barcodes.tsv` | 1.4 KB（1,394 B） | `7iD3TM6FUTs=` | `c8acbabea2aebeb10706c0d4b934e2608ab39cf582e3c16383e655f9cf581e41` |
| 入力（ラベル・アノテーションなど） | `inputs/GSE98664/GSE98664_TC_72h.barcodes.tsv` | 1.5 KB（1,547 B） | `gkRQO7aIJg4=` | `607ebfc32b68a6b5cd3ef74895b13b94f78dccf77b3b4cadfe22a62fb7052780` |
| STARsolo の出力（Solo.out の tar.gz） | `healthomics-runs/<RUN_ID:fastq_counts/GSE98664_TC_12h>/out/solo_out_tar/GSE98664_TC_12h.Solo.out.tar.gz` | 30.9 MB（32,397,919 B） | `7gCZyCvzQQQ=` | — |
| STARsolo の出力（Solo.out の tar.gz） | `healthomics-runs/<RUN_ID:fastq_counts/GSE98664_TC_24h>/out/solo_out_tar/GSE98664_TC_24h.Solo.out.tar.gz` | 40.8 MB（42,788,484 B） | `glXI88dXjWM=` | — |
| STARsolo の出力（Solo.out の tar.gz） | `healthomics-runs/<RUN_ID:fastq_counts/GSE98664_TC_48h>/out/solo_out_tar/GSE98664_TC_48h.Solo.out.tar.gz` | 35.6 MB（37,367,201 B） | `mk/6kSJ3by8=` | — |
| STARsolo の出力（Solo.out の tar.gz） | `healthomics-runs/<RUN_ID:fastq_counts/GSE98664_TC_72h>/out/solo_out_tar/GSE98664_TC_72h.Solo.out.tar.gz` | 38.2 MB（40,070,222 B） | `7RP3Vc9GWXg=` | — |
| STARsolo の行列の h5ad（著者の細胞セット） | `healthomics-runs/<RUN_ID:fastq_compare/GSE98664_TC_00h>/out/h5ad_refiltered/GSE98664_TC_00h.starsolo.author_cells.h5ad` | 14.1 MB（14,827,863 B） | `F9n+b3wMyrA=` | — |
| STARsolo の行列の h5ad（STARsolo の細胞の判定による細胞セット。参考） | `healthomics-runs/<RUN_ID:fastq_compare/GSE98664_TC_00h>/out/h5ad_filtered/GSE98664_TC_00h.starsolo.expected_3000.h5ad` | 14.1 MB（14,827,863 B） | `6wcyYHrwHVA=` | — |
| 集計の品質 | `healthomics-runs/<RUN_ID:fastq_compare/GSE98664_TC_00h>/out/qc_json/GSE98664_TC_00h.qc.json` | 6.8 KB（6,954 B） | `IWYdV6wV5VA=` | — |
| STARsolo の行列の h5ad（著者の細胞セット） | `healthomics-runs/<RUN_ID:fastq_compare/GSE98664_TC_12h>/out/h5ad_refiltered/GSE98664_TC_12h.starsolo.author_cells.h5ad` | 11.3 MB（11,802,969 B） | `6l3mqH6u2lQ=` | — |
| STARsolo の行列の h5ad（STARsolo の細胞の判定による細胞セット。参考） | `healthomics-runs/<RUN_ID:fastq_compare/GSE98664_TC_12h>/out/h5ad_filtered/GSE98664_TC_12h.starsolo.expected_3000.h5ad` | 11.3 MB（11,802,969 B） | `4eX2b2nwTOE=` | — |
| 集計の品質 | `healthomics-runs/<RUN_ID:fastq_compare/GSE98664_TC_12h>/out/qc_json/GSE98664_TC_12h.qc.json` | 6.8 KB（6,978 B） | `jxK/nrmezYo=` | — |
| STARsolo の行列の h5ad（著者の細胞セット） | `healthomics-runs/<RUN_ID:fastq_compare/GSE98664_TC_24h>/out/h5ad_refiltered/GSE98664_TC_24h.starsolo.author_cells.h5ad` | 14.3 MB（15,002,791 B） | `yLQrBhfDdEU=` | — |
| STARsolo の行列の h5ad（STARsolo の細胞の判定による細胞セット。参考） | `healthomics-runs/<RUN_ID:fastq_compare/GSE98664_TC_24h>/out/h5ad_filtered/GSE98664_TC_24h.starsolo.expected_3000.h5ad` | 14.3 MB（15,002,791 B） | `2C6cq0qvIAQ=` | — |
| 集計の品質 | `healthomics-runs/<RUN_ID:fastq_compare/GSE98664_TC_24h>/out/qc_json/GSE98664_TC_24h.qc.json` | 6.8 KB（6,979 B） | `f+srudk+/DA=` | — |
| STARsolo の行列の h5ad（著者の細胞セット） | `healthomics-runs/<RUN_ID:fastq_compare/GSE98664_TC_48h>/out/h5ad_refiltered/GSE98664_TC_48h.starsolo.author_cells.h5ad` | 12.7 MB（13,317,788 B） | `fXX0z+2+YT0=` | — |
| STARsolo の行列の h5ad（STARsolo の細胞の判定による細胞セット。参考） | `healthomics-runs/<RUN_ID:fastq_compare/GSE98664_TC_48h>/out/h5ad_filtered/GSE98664_TC_48h.starsolo.expected_3000.h5ad` | 12.7 MB（13,317,788 B） | `ijmge+68kos=` | — |
| 集計の品質 | `healthomics-runs/<RUN_ID:fastq_compare/GSE98664_TC_48h>/out/qc_json/GSE98664_TC_48h.qc.json` | 6.8 KB（6,971 B） | `KMYKoRCWYn0=` | — |
| STARsolo の行列の h5ad（著者の細胞セット） | `healthomics-runs/<RUN_ID:fastq_compare/GSE98664_TC_72h>/out/h5ad_refiltered/GSE98664_TC_72h.starsolo.author_cells.h5ad` | 13.4 MB（14,101,537 B） | `P21nfbdjxB4=` | — |
| STARsolo の行列の h5ad（STARsolo の細胞の判定による細胞セット。参考） | `healthomics-runs/<RUN_ID:fastq_compare/GSE98664_TC_72h>/out/h5ad_filtered/GSE98664_TC_72h.starsolo.expected_3000.h5ad` | 13.4 MB（14,101,537 B） | `wZ00QLGzduI=` | — |
| 集計の品質 | `healthomics-runs/<RUN_ID:fastq_compare/GSE98664_TC_72h>/out/qc_json/GSE98664_TC_72h.qc.json` | 6.8 KB（6,969 B） | `wbhibTRfX+I=` | — |
| velocity の h5ad（stochastic・dynamical） | `healthomics-runs/<RUN_ID:velocity_batch/GSE98664_TC>/out/velocity_h5ad/0/GSE98664_TC.stochastic.h5ad` | 17.0 MB（17,805,155 B） | `L4FJHNP+8Mo=` | — |
| velocity の h5ad（stochastic・dynamical） | `healthomics-runs/<RUN_ID:velocity_batch/GSE98664_TC>/out/velocity_h5ad/1/GSE98664_TC.dynamical.h5ad` | 35.6 MB（37,279,622 B） | `q6rDtcJ6LPs=` | — |
| 指標（CBDir・ICVCoh など） | `healthomics-runs/<RUN_ID:velocity_batch/GSE98664_TC>/out/metrics/0/GSE98664_TC.metrics.json` | 5.3 KB（5,410 B） | `m0Om/+UY5IM=` | — |
| 版と条件の記録 | `healthomics-runs/<RUN_ID:velocity_batch/GSE98664_TC>/out/run_info/0/GSE98664_TC.run_info.json` | 4.7 KB（4,840 B） | `krJv76QaQz4=` | — |
| h5ad・loom（velocity の入力、または公開ファイル） | `inputs/GSE98664_TC/GSE98664_TC.h5ad` | 73.0 MB（76,568,398 B） | `OIM96Nvkb18=` | `db5176a6e8d80efe5fa89a773c45132e803a447ab5e2aca07e766898f6669ffa` |

### ② GSE229578

| 中身 | S3 のパス（s3://<BUCKET>/ の下） | 大きさ | CRC64NVME | sha256（datasets.yaml に記録のあるもの） |
|---|---|---|---|---|
| STARsolo の出力（Solo.out の tar.gz） | `healthomics-runs/<RUN_ID:fastq_counts/SEM_Day4>/out/solo_out_tar/SEM_Day4.Solo.out.tar.gz` | 561.2 MB（588,481,045 B） | `ZRQfsfJOCBc=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE229578/GSE229578_SEM.annotation.csv` | 962.5 KB（985,556 B） | `a7bBFBh45bw=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE229578/GSE229578_SEM.cell_id_map.tsv` | 535.7 KB（548,581 B） | `yFPvF5KI41U=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE229578/GSE229578_SEM_Day4.author_cells.barcodes.tsv` | 49.1 KB（50,269 B） | `fh1xahAuZGQ=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE229578/GSE229578_SEM_Day6.author_cells.barcodes.tsv` | 99.5 KB（101,847 B） | `rfOndOmxDtA=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE229578/GSE229578_SEM_Day8.author_cells.barcodes.tsv` | 53.8 KB（55,114 B） | `9JhZNNOSyEo=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE229578/GSE229578_norm_meta_annotations.csv.gz` | 243.7 KB（249,553 B） | `8WE09lFRGnQ=` | — |
| STARsolo の出力（Solo.out の tar.gz） | `healthomics-runs/<RUN_ID:fastq_counts/SEM_Day6>/out/solo_out_tar/SEM_Day6.Solo.out.tar.gz` | 682.9 MB（716,093,558 B） | `FpLOCAnEwXU=` | — |
| STARsolo の出力（Solo.out の tar.gz） | `healthomics-runs/<RUN_ID:fastq_counts/SEM_Day8>/out/solo_out_tar/SEM_Day8.Solo.out.tar.gz` | 535.7 MB（561,731,389 B） | `MwygcgLHoGQ=` | — |
| STARsolo の行列の h5ad（著者の細胞セット） | `healthomics-runs/<RUN_ID:fastq_compare/SEM_Day4>/out/h5ad_refiltered/SEM_Day4.starsolo.author_cells.h5ad` | 98.5 MB（103,283,908 B） | `sKpN+h8i2+I=` | — |
| STARsolo の行列の h5ad（STARsolo の細胞の判定による細胞セット。参考） | `healthomics-runs/<RUN_ID:fastq_compare/SEM_Day4>/out/h5ad_filtered/SEM_Day4.starsolo.expected_3000.h5ad` | 92.9 MB（97,427,176 B） | `opary0ITu7M=` | — |
| 集計の品質 | `healthomics-runs/<RUN_ID:fastq_compare/SEM_Day4>/out/qc_json/SEM_Day4.qc.json` | 6.8 KB（6,995 B） | `pQfOPHcKNdY=` | — |
| STARsolo の行列の h5ad（著者の細胞セット） | `healthomics-runs/<RUN_ID:fastq_compare/SEM_Day6>/out/h5ad_refiltered/SEM_Day6.starsolo.author_cells.h5ad` | 156.7 MB（164,280,055 B） | `1NJZEh0ukF8=` | — |
| STARsolo の行列の h5ad（STARsolo の細胞の判定による細胞セット。参考） | `healthomics-runs/<RUN_ID:fastq_compare/SEM_Day6>/out/h5ad_filtered/SEM_Day6.starsolo.expected_3000.h5ad` | 155.4 MB（162,918,170 B） | `k5mDyfHXP7Q=` | — |
| 集計の品質 | `healthomics-runs/<RUN_ID:fastq_compare/SEM_Day6>/out/qc_json/SEM_Day6.qc.json` | 6.8 KB（6,992 B） | `7YXT/V7avTY=` | — |
| STARsolo の行列の h5ad（著者の細胞セット） | `healthomics-runs/<RUN_ID:fastq_compare/SEM_Day8>/out/h5ad_refiltered/SEM_Day8.starsolo.author_cells.h5ad` | 121.7 MB（127,608,974 B） | `YeI0xtxvGFw=` | — |
| STARsolo の行列の h5ad（STARsolo の細胞の判定による細胞セット。参考） | `healthomics-runs/<RUN_ID:fastq_compare/SEM_Day8>/out/h5ad_filtered/SEM_Day8.starsolo.expected_3000.h5ad` | 116.9 MB（122,562,054 B） | `9NQzMINVGDY=` | — |
| 集計の品質 | `healthomics-runs/<RUN_ID:fastq_compare/SEM_Day8>/out/qc_json/SEM_Day8.qc.json` | 6.8 KB（6,992 B） | `2Txw30xFxds=` | — |
| velocity の h5ad（stochastic・dynamical） | `healthomics-runs/<RUN_ID:velocity_batch/GSE229578_SEM>/out/velocity_h5ad/0/GSE229578_SEM.stochastic.h5ad` | 314.3 MB（329,548,879 B） | `kST6DkFkqwE=` | — |
| velocity の h5ad（stochastic・dynamical） | `healthomics-runs/<RUN_ID:velocity_batch/GSE229578_SEM>/out/velocity_h5ad/1/GSE229578_SEM.dynamical.h5ad` | 576.6 MB（604,598,762 B） | `VosEBSpqOxc=` | — |
| 指標（CBDir・ICVCoh など） | `healthomics-runs/<RUN_ID:velocity_batch/GSE229578_SEM>/out/metrics/0/GSE229578_SEM.metrics.json` | 13.1 KB（13,365 B） | `17ZB4aLTJWg=` | — |
| 版と条件の記録 | `healthomics-runs/<RUN_ID:velocity_batch/GSE229578_SEM>/out/run_info/0/GSE229578_SEM.run_info.json` | 7.3 KB（7,431 B） | `0Sf+sqPQIdQ=` | — |
| h5ad・loom（velocity の入力、または公開ファイル） | `inputs/GSE229578_SEM/GSE229578_SEM.h5ad` | 479.6 MB（502,852,392 B） | `cTJe5K06588=` | `1250f0c7d960fbea7d5024251ff77f449171c4026214f7d8ff0a02fe74684583` |

### ② GSE122662

| 中身 | S3 のパス（s3://<BUCKET>/ の下） | 大きさ | CRC64NVME | sha256（datasets.yaml に記録のあるもの） |
|---|---|---|---|---|
| STARsolo の出力（Solo.out の tar.gz） | `healthomics-runs/<RUN_ID:fastq_counts/D14_serum_C1>/out/solo_out_tar/D14_serum_C1.Solo.out.tar.gz` | 251.3 MB（263,494,713 B） | `R9A/xhXNd74=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE122662/GSE122662_D14_serum_C1.author_cells.barcodes.tsv` | 33.7 KB（34,544 B） | `NPg7sn2CVZk=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE122662/GSE122662_D14_serum_C2.author_cells.barcodes.tsv` | 28.7 KB（29,342 B） | `a+Hl7EFSr94=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE122662/GSE122662_D16.5_serum_C1.author_cells.barcodes.tsv` | 39.0 KB（39,950 B） | `KOq8xA4dlNE=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE122662/GSE122662_D16.5_serum_C2.author_cells.barcodes.tsv` | 38.1 KB（39,015 B） | `ksmb/DcH96s=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE122662/GSE122662_D18_serum_C1.author_cells.barcodes.tsv` | 31.5 KB（32,249 B） | `vUx7KKYFvmQ=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE122662/GSE122662_D18_serum_C2.author_cells.barcodes.tsv` | 31.6 KB（32,334 B） | `Ly5cnfNqXB0=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE122662/GSE122662_serum_late.annotation.csv` | 1.1 MB（1,119,754 B） | `I3XxmpsAZH0=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE122662/GSE122662_serum_late.barcode_to_cell.tsv` | 757.0 KB（775,135 B） | `yeKp6L2EIdw=` | — |
| STARsolo の出力（Solo.out の tar.gz） | `healthomics-runs/<RUN_ID:fastq_counts/D14_serum_C2>/out/solo_out_tar/D14_serum_C2.Solo.out.tar.gz` | 259.9 MB（272,497,149 B） | `1GVLSlZtFhg=` | — |
| STARsolo の出力（Solo.out の tar.gz） | `healthomics-runs/<RUN_ID:fastq_counts/D16.5_serum_C1>/out/solo_out_tar/D16.5_serum_C1.Solo.out.tar.gz` | 417.7 MB（437,979,198 B） | `/pktUE8z5ic=` | — |
| STARsolo の出力（Solo.out の tar.gz） | `healthomics-runs/<RUN_ID:fastq_counts/D16.5_serum_C2>/out/solo_out_tar/D16.5_serum_C2.Solo.out.tar.gz` | 297.9 MB（312,347,278 B） | `t/8lRosEfMI=` | — |
| STARsolo の出力（Solo.out の tar.gz） | `healthomics-runs/<RUN_ID:fastq_counts/D18_serum_C1>/out/solo_out_tar/D18_serum_C1.Solo.out.tar.gz` | 259.7 MB（272,297,475 B） | `eLlBMssGK28=` | — |
| STARsolo の出力（Solo.out の tar.gz） | `healthomics-runs/<RUN_ID:fastq_counts/D18_serum_C2>/out/solo_out_tar/D18_serum_C2.Solo.out.tar.gz` | 247.4 MB（259,446,810 B） | `braZeIAbTuw=` | — |
| STARsolo の行列の h5ad（著者の細胞セット） | `healthomics-runs/<RUN_ID:fastq_compare/D14_serum_C1>/out/h5ad_refiltered/D14_serum_C1.starsolo.author_cells.h5ad` | 58.4 MB（61,255,039 B） | `3TC4X5/ayVo=` | — |
| STARsolo の行列の h5ad（STARsolo の細胞の判定による細胞セット。参考） | `healthomics-runs/<RUN_ID:fastq_compare/D14_serum_C1>/out/h5ad_filtered/D14_serum_C1.starsolo.expected_3000.h5ad` | 57.6 MB（60,367,702 B） | `9b5H+7egqAc=` | — |
| 集計の品質 | `healthomics-runs/<RUN_ID:fastq_compare/D14_serum_C1>/out/qc_json/D14_serum_C1.qc.json` | 6.8 KB（7,003 B） | `xiWGZIZ9s7M=` | — |
| STARsolo の行列の h5ad（著者の細胞セット） | `healthomics-runs/<RUN_ID:fastq_compare/D14_serum_C2>/out/h5ad_refiltered/D14_serum_C2.starsolo.author_cells.h5ad` | 57.0 MB（59,720,595 B） | `JRQ4Bh2nVoc=` | — |
| STARsolo の行列の h5ad（STARsolo の細胞の判定による細胞セット。参考） | `healthomics-runs/<RUN_ID:fastq_compare/D14_serum_C2>/out/h5ad_filtered/D14_serum_C2.starsolo.expected_3000.h5ad` | 56.7 MB（59,436,090 B） | `CRgsbQNknBY=` | — |
| 集計の品質 | `healthomics-runs/<RUN_ID:fastq_compare/D14_serum_C2>/out/qc_json/D14_serum_C2.qc.json` | 6.8 KB（6,985 B） | `FOqSS+e3S3w=` | — |
| STARsolo の行列の h5ad（著者の細胞セット） | `healthomics-runs/<RUN_ID:fastq_compare/D16.5_serum_C1>/out/h5ad_refiltered/D16.5_serum_C1.starsolo.author_cells.h5ad` | 76.6 MB（80,360,781 B） | `u5vbxlxbpF0=` | — |
| STARsolo の行列の h5ad（STARsolo の細胞の判定による細胞セット。参考） | `healthomics-runs/<RUN_ID:fastq_compare/D16.5_serum_C1>/out/h5ad_filtered/D16.5_serum_C1.starsolo.expected_3000.h5ad` | 76.3 MB（79,962,121 B） | `GUMDA72BQKg=` | — |
| 集計の品質 | `healthomics-runs/<RUN_ID:fastq_compare/D16.5_serum_C1>/out/qc_json/D16.5_serum_C1.qc.json` | 6.9 KB（7,017 B） | `Ag5XtfJRBLs=` | — |
| STARsolo の行列の h5ad（著者の細胞セット） | `healthomics-runs/<RUN_ID:fastq_compare/D16.5_serum_C2>/out/h5ad_refiltered/D16.5_serum_C2.starsolo.author_cells.h5ad` | 51.4 MB（53,847,712 B） | `j0AgMLP/YJw=` | — |
| STARsolo の行列の h5ad（STARsolo の細胞の判定による細胞セット。参考） | `healthomics-runs/<RUN_ID:fastq_compare/D16.5_serum_C2>/out/h5ad_filtered/D16.5_serum_C2.starsolo.expected_3000.h5ad` | 51.0 MB（53,438,530 B） | `qVpGFV2olog=` | — |
| 集計の品質 | `healthomics-runs/<RUN_ID:fastq_compare/D16.5_serum_C2>/out/qc_json/D16.5_serum_C2.qc.json` | 6.8 KB（6,995 B） | `2LAzn4HCuh8=` | — |
| STARsolo の行列の h5ad（著者の細胞セット） | `healthomics-runs/<RUN_ID:fastq_compare/D18_serum_C1>/out/h5ad_refiltered/D18_serum_C1.starsolo.author_cells.h5ad` | 50.5 MB（52,991,366 B） | `fYgBxK40yW0=` | — |
| STARsolo の行列の h5ad（STARsolo の細胞の判定による細胞セット。参考） | `healthomics-runs/<RUN_ID:fastq_compare/D18_serum_C1>/out/h5ad_filtered/D18_serum_C1.starsolo.expected_3000.h5ad` | 49.7 MB（52,064,875 B） | `IdduonNUg+I=` | — |
| 集計の品質 | `healthomics-runs/<RUN_ID:fastq_compare/D18_serum_C1>/out/qc_json/D18_serum_C1.qc.json` | 6.8 KB（7,003 B） | `lkb/duOy0Ck=` | — |
| STARsolo の行列の h5ad（著者の細胞セット） | `healthomics-runs/<RUN_ID:fastq_compare/D18_serum_C2>/out/h5ad_refiltered/D18_serum_C2.starsolo.author_cells.h5ad` | 47.3 MB（49,571,052 B） | `Sfv0cQn7fPI=` | — |
| STARsolo の行列の h5ad（STARsolo の細胞の判定による細胞セット。参考） | `healthomics-runs/<RUN_ID:fastq_compare/D18_serum_C2>/out/h5ad_filtered/D18_serum_C2.starsolo.expected_3000.h5ad` | 46.6 MB（48,905,034 B） | `OiyQE3aHylk=` | — |
| 集計の品質 | `healthomics-runs/<RUN_ID:fastq_compare/D18_serum_C2>/out/qc_json/D18_serum_C2.qc.json` | 6.8 KB（7,007 B） | `085YmziDXZg=` | — |
| velocity の h5ad（stochastic・dynamical） | `healthomics-runs/<RUN_ID:velocity_batch/GSE122662_serum_late>/out/velocity_h5ad/0/GSE122662_serum_late.stochastic.h5ad` | 280.6 MB（294,277,091 B） | `gUmR/e0uGCY=` | — |
| velocity の h5ad（stochastic・dynamical） | `healthomics-runs/<RUN_ID:velocity_batch/GSE122662_serum_late>/out/velocity_h5ad/1/GSE122662_serum_late.dynamical.h5ad` | 707.9 MB（742,263,715 B） | `mk5O3gtosmo=` | — |
| 指標（CBDir・ICVCoh など） | `healthomics-runs/<RUN_ID:velocity_batch/GSE122662_serum_late>/out/metrics/0/GSE122662_serum_late.metrics.json` | 20.8 KB（21,340 B） | `rNCHg4qcts8=` | — |
| 版と条件の記録 | `healthomics-runs/<RUN_ID:velocity_batch/GSE122662_serum_late>/out/run_info/0/GSE122662_serum_late.run_info.json` | 8.3 KB（8,536 B） | `QqOCdHD1nGA=` | — |
| h5ad・loom（velocity の入力、または公開ファイル） | `inputs/GSE122662_serum_late/GSE122662_serum_late.h5ad` | 427.5 MB（448,225,359 B） | `+16B+nOn2kM=` | `5f30571cb78b7d3b057ac1b7c58ee77c31ec6346bb61514eccf2e794d6ab0f23` |

### ③ GSE288441

| 中身 | S3 のパス（s3://<BUCKET>/ の下） | 大きさ | CRC64NVME | sha256（datasets.yaml に記録のあるもの） |
|---|---|---|---|---|
| STARsolo の出力（Solo.out の tar.gz） | `healthomics-runs/<RUN_ID:fastq_counts/SoxC_SB34>/out/solo_out_tar/SoxC_SB34.Solo.out.tar.gz` | 33.3 MB（34,947,215 B） | `hcWnkRhs22w=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE288441/GSE288441_SoxC.annotation.csv` | 508.1 KB（520,262 B） | `pUcCsY1Kn34=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE288441/GSE288441_SoxC.barcode_to_well.tsv` | 320.9 KB（328,616 B） | `GCc3gnomlo0=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE288441/GSE288441_SoxC_SB34.author_cells.barcodes.tsv` | 13.2 KB（13,536 B） | `UepjJqmS6Uo=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE288441/GSE288441_SoxC_SB34.whitelist.txt` | 18.0 KB（18,432 B） | `sQdDgdNAgfs=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE288441/GSE288441_SoxC_SB40.author_cells.barcodes.tsv` | 16.5 KB（16,872 B） | `OXTG/f7RVgA=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE288441/GSE288441_SoxC_SB40.whitelist.txt` | 22.5 KB（23,040 B） | `FWUmLwcKIf8=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE288441/GSE288441_SoxC_SB41.author_cells.barcodes.tsv` | 10.7 KB（11,004 B） | `D9ryqg2LtT8=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE288441/GSE288441_SoxC_SB41.whitelist.txt` | 13.5 KB（13,824 B） | `H2QI7tlxwHs=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE288441/GSE288441_SoxC_Seurat.labels.csv` | 851.9 KB（872,375 B） | `I5OegeA3P1g=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE288441/GSE288441_Zenodo_02_SeuratObj_Subclustering_SoxCKikGRcellsonly_annot_Frozen.RDS.gz` | 847.4 MB（888,575,769 B） | `Kyug7vJMo9Q=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE288441/GSE288441_cellBarcodeToCellIdentifier_DemultiplexingPoolSB34withResequencedLibraries_forSOLODemultiplexing.txt.gz` | 14.8 KB（15,154 B） | `0t6aaI+NMdM=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE288441/GSE288441_cellBarcodeToCellIdentifier_DemultiplexingPoolSB40_forSOLODemultiplexing.txt.gz` | 30.2 KB（30,884 B） | `qYVoxp6g+jA=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE288441/GSE288441_cellBarcodeToCellIdentifier_DemultiplexingPoolSB41_forSOLODemultiplexing.txt.gz` | 11.4 KB（11,627 B） | `CqcH0QdXnKk=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE288441/GSE288441_cell_metadata_GlobalKikGRclustering.txt.gz` | 81.3 KB（83,300 B） | `rAuO5IySUUs=` | — |
| STARsolo の出力（Solo.out の tar.gz） | `healthomics-runs/<RUN_ID:fastq_counts/SoxC_SB40>/out/solo_out_tar/SoxC_SB40.Solo.out.tar.gz` | 28.1 MB（29,412,849 B） | `p5FUl5ZZB/E=` | — |
| STARsolo の出力（Solo.out の tar.gz） | `healthomics-runs/<RUN_ID:fastq_counts/SoxC_SB41>/out/solo_out_tar/SoxC_SB41.Solo.out.tar.gz` | 22.6 MB（23,699,720 B） | `RzEZmJu5BTQ=` | — |
| STARsolo の行列の h5ad（著者の細胞セット） | `healthomics-runs/<RUN_ID:fastq_compare/SoxC_SB34>/out/h5ad_refiltered/SoxC_SB34.starsolo.author_cells.h5ad` | 9.6 MB（10,110,593 B） | `l8y/qOp1uQo=` | — |
| STARsolo の行列の h5ad（STARsolo の細胞の判定による細胞セット。参考） | `healthomics-runs/<RUN_ID:fastq_compare/SoxC_SB34>/out/h5ad_filtered/SoxC_SB34.starsolo.expected_3000.h5ad` | 11.1 MB（11,596,778 B） | `A9ZYPaLimQo=` | — |
| 集計の品質 | `healthomics-runs/<RUN_ID:fastq_compare/SoxC_SB34>/out/qc_json/SoxC_SB34.qc.json` | 6.8 KB（6,968 B） | `jJOvsW2VCio=` | — |
| STARsolo の行列の h5ad（著者の細胞セット） | `healthomics-runs/<RUN_ID:fastq_compare/SoxC_SB40>/out/h5ad_refiltered/SoxC_SB40.starsolo.author_cells.h5ad` | 9.8 MB（10,288,183 B） | `YXwUxMM0jqc=` | — |
| STARsolo の行列の h5ad（STARsolo の細胞の判定による細胞セット。参考） | `healthomics-runs/<RUN_ID:fastq_compare/SoxC_SB40>/out/h5ad_filtered/SoxC_SB40.starsolo.expected_3000.h5ad` | 9.0 MB（9,442,747 B） | `SdWTYqyjj8s=` | — |
| 集計の品質 | `healthomics-runs/<RUN_ID:fastq_compare/SoxC_SB40>/out/qc_json/SoxC_SB40.qc.json` | 6.8 KB（6,969 B） | `mwKPTQnk0Bo=` | — |
| STARsolo の行列の h5ad（著者の細胞セット） | `healthomics-runs/<RUN_ID:fastq_compare/SoxC_SB41>/out/h5ad_refiltered/SoxC_SB41.starsolo.author_cells.h5ad` | 7.9 MB（8,241,761 B） | `pq4VGT+erJ4=` | — |
| STARsolo の行列の h5ad（STARsolo の細胞の判定による細胞セット。参考） | `healthomics-runs/<RUN_ID:fastq_compare/SoxC_SB41>/out/h5ad_filtered/SoxC_SB41.starsolo.expected_3000.h5ad` | 8.0 MB（8,417,502 B） | `HWwfegq/eyg=` | — |
| 集計の品質 | `healthomics-runs/<RUN_ID:fastq_compare/SoxC_SB41>/out/qc_json/SoxC_SB41.qc.json` | 6.8 KB（6,944 B） | `sX9z7XokTkM=` | — |
| velocity の h5ad（stochastic・dynamical） | `healthomics-runs/<RUN_ID:velocity_batch/GSE288441_SoxC>/out/velocity_h5ad/0/GSE288441_SoxC.stochastic.h5ad` | 42.8 MB（44,894,847 B） | `D88bk1y6Q5Y=` | — |
| velocity の h5ad（stochastic・dynamical） | `healthomics-runs/<RUN_ID:velocity_batch/GSE288441_SoxC>/out/velocity_h5ad/1/GSE288441_SoxC.dynamical.h5ad` | 73.3 MB（76,842,425 B） | `9E54rs0rFQg=` | — |
| 指標（CBDir・ICVCoh など） | `healthomics-runs/<RUN_ID:velocity_batch/GSE288441_SoxC>/out/metrics/0/GSE288441_SoxC.metrics.json` | 16.8 KB（17,237 B） | `uIb6Mp+QoLA=` | — |
| 版と条件の記録 | `healthomics-runs/<RUN_ID:velocity_batch/GSE288441_SoxC>/out/run_info/0/GSE288441_SoxC.run_info.json` | 6.9 KB（7,020 B） | `6HcPwqKGd0M=` | — |
| h5ad・loom（velocity の入力、または公開ファイル） | `inputs/GSE288441_SoxC/GSE288441_SoxC.h5ad` | 27.6 MB（28,929,909 B） | `G4bsYrQB91Y=` | `f3e0e9294fb4a55f7377cca37e6e3069d1a2f92338724624c435a1915af58b30` |

### ④ GSE146736

| 中身 | S3 のパス（s3://<BUCKET>/ の下） | 大きさ | CRC64NVME | sha256（datasets.yaml に記録のあるもの） |
|---|---|---|---|---|
| STARsolo の出力（Solo.out の tar.gz） | `healthomics-runs/<RUN_ID:fastq_counts/GSE146736>/out/solo_out_tar/GSM4405006.Solo.out.tar.gz` | 876.2 MB（918,768,451 B） | `F9w0iLQcDlU=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE146736/GSE146736_Female3.author_cells.barcodes.tsv` | 116.8 KB（119,629 B） | `a20MeankcII=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE146736/GSE146736_adult.labels.csv` | 7.1 MB（7,485,145 B） | `yv45R6kvMJU=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE146736/GSE146736_adult_scseq_seurat.rds.gz` | 3.5 GB（3,755,975,058 B） | `3YyJM8veRNo=` | — |
| STARsolo の行列の h5ad（著者の細胞セット） | `healthomics-runs/<RUN_ID:fastq_compare/GSE146736>/out/h5ad_refiltered/GSM4405006.starsolo.author_cells.h5ad` | 112.6 MB（118,111,949 B） | `8cF+uaPAyog=` | — |
| STARsolo の行列の h5ad（STARsolo の細胞の判定による細胞セット。参考） | `healthomics-runs/<RUN_ID:fastq_compare/GSE146736>/out/h5ad_filtered/GSM4405006.starsolo.expected_3000.h5ad` | 58.0 MB（60,836,598 B） | `Xxatm6/UmdY=` | — |
| 集計の品質 | `healthomics-runs/<RUN_ID:fastq_compare/GSE146736>/out/qc_json/GSM4405006.qc.json` | 6.9 KB（7,025 B） | `kn+8fJnJkQU=` | — |
| velocity の h5ad（stochastic・dynamical） | `healthomics-runs/<RUN_ID:velocity_batch/GSE146736_Female3>/out/velocity_h5ad/0/GSE146736_Female3.stochastic.h5ad` | 169.1 MB（177,331,552 B） | `lS9OiaUzN4M=` | — |
| velocity の h5ad（stochastic・dynamical） | `healthomics-runs/<RUN_ID:velocity_batch/GSE146736_Female3>/out/velocity_h5ad/1/GSE146736_Female3.dynamical.h5ad` | 439.5 MB（460,819,200 B） | `Wz0JT5iLiLs=` | — |
| 指標（CBDir・ICVCoh など） | `healthomics-runs/<RUN_ID:velocity_batch/GSE146736_Female3>/out/metrics/0/GSE146736_Female3.metrics.json` | 27.4 KB（28,015 B） | `UhD6mbEeMWM=` | — |
| 版と条件の記録 | `healthomics-runs/<RUN_ID:velocity_batch/GSE146736_Female3>/out/run_info/0/GSE146736_Female3.run_info.json` | 9.5 KB（9,767 B） | `7IWS+nYkh5g=` | — |
| h5ad・loom（velocity の入力、または公開ファイル） | `inputs/GSE146736_Female3/GSE146736_Female3.h5ad` | 145.9 MB（152,962,190 B） | `y7I+yF9Zbic=` | `c45edaa7bda3839f9205fb52659f67aa9043ffcea0d24d9df56ad48191122d8b` |

### ④ GSE200198

| 中身 | S3 のパス（s3://<BUCKET>/ の下） | 大きさ | CRC64NVME | sha256（datasets.yaml に記録のあるもの） |
|---|---|---|---|---|
| STARsolo の出力（Solo.out の tar.gz） | `healthomics-runs/<RUN_ID:fastq_counts/GSE200198>/out/solo_out_tar/GSM6021902.Solo.out.tar.gz` | 278.2 MB（291,750,709 B） | `fAVAf96rotU=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE200198/GSE200198_planula2d.annotation.csv` | 198.0 KB（202,766 B） | `nzJUZiLCE5Y=` | — |
| 入力（ラベル・アノテーションなど） | `inputs/GSE200198/GSE200198_planula2d.author_cells.barcodes.tsv` | 38.6 KB（39,491 B） | `CMtsrjQfOtE=` | — |
| STARsolo の行列の h5ad（著者の細胞セット） | `healthomics-runs/<RUN_ID:fastq_compare/GSE200198>/out/h5ad_refiltered/GSM6021902.starsolo.author_cells.h5ad` | 35.5 MB（37,236,868 B） | `XC7wYs0Gx2w=` | — |
| STARsolo の行列の h5ad（STARsolo の細胞の判定による細胞セット。参考） | `healthomics-runs/<RUN_ID:fastq_compare/GSE200198>/out/h5ad_filtered/GSM6021902.starsolo.expected_3000.h5ad` | 36.5 MB（38,242,921 B） | `X27YViNNM7U=` | — |
| 集計の品質 | `healthomics-runs/<RUN_ID:fastq_compare/GSE200198>/out/qc_json/GSM6021902.qc.json` | 6.8 KB（6,968 B） | `07ZJdr9n7pY=` | — |
| velocity の h5ad（stochastic・dynamical） | `healthomics-runs/<RUN_ID:velocity_batch/GSE200198_planula2d>/out/velocity_h5ad/0/GSE200198_planula2d.stochastic.h5ad` | 46.3 MB（48,558,467 B） | `qaWWMicyWtg=` | — |
| velocity の h5ad（stochastic・dynamical） | `healthomics-runs/<RUN_ID:velocity_batch/GSE200198_planula2d>/out/velocity_h5ad/1/GSE200198_planula2d.dynamical.h5ad` | 95.6 MB（100,281,104 B） | `8b4siZL6/pk=` | — |
| 指標（CBDir・ICVCoh など） | `healthomics-runs/<RUN_ID:velocity_batch/GSE200198_planula2d>/out/metrics/0/GSE200198_planula2d.metrics.json` | 12.2 KB（12,442 B） | `j/CHF2R2Fxc=` | — |
| 版と条件の記録 | `healthomics-runs/<RUN_ID:velocity_batch/GSE200198_planula2d>/out/run_info/0/GSE200198_planula2d.run_info.json` | 7.0 KB（7,202 B） | `WW0i4Xx8tN0=` | — |
| h5ad・loom（velocity の入力、または公開ファイル） | `inputs/GSE200198_planula2d/GSE200198_planula2d.h5ad` | 45.1 MB（47,336,612 B） | `NGLatkVW2wM=` | `f915266931ec913d804c9ab73f1eaed815bb9194e8b92f803f8c44ae9db31336` |

<!-- list_deliverables.py: end -->

## 渡し方の案（決めるのは依頼者）

| 案 | 中身 | 良い点 | 気になる点 |
|---|---|---|---|
| A：S3 に置いたまま、この一覧と run ID の対応表を渡す | 今のバケットのまま。DSC の AWS の中なので、依頼者は同じアカウントで読める | 写しの手間と費用が無い。一覧のチェックサムで照合できる | パスに run ID が入り、`healthomics-runs/` の下に中間の出力も混ざる。バケットを片付けるときに消さないよう、残すものを決めておく必要がある |
| B：同じバケットの中の `deliverables/<GEO>/` に、run の出力の主要なファイルだけ写す（推奨。下の「案B の写す先」） | 一覧のうち run の出力にある 123 ファイル（計 12.6 GB）を、run ID を含まない決まったパスに写す。`inputs/` のファイルはもともと run ID を含まないので写さない。一覧のパスもそれに直す | パスが読みやすく、run ID の対応表が要らない。残すものが1か所にまとまり、ほかの出力（中間ファイル）を片付けやすい | 元を残す間は保存料が二重になる（約 0.29 USD/月）。元を消せば増えない |
| C：依頼者の指定する場所（別のバケット・別のアカウント・外付けの媒体など）に写す | 指定の場所へ写し、チェックサムを照合して記録する | 案件の後も依頼者の手元に残る。AWS の利用を 2027 年 3 月より前に終えやすい | 別のアカウント・媒体だと、権限の設定や転送の費用（アカウントの外へ出すときの転送料）がかかる。場所の指定が必要 |

- どの案でも、ファイルの照合は CRC64NVME（S3 の値）で行える。sha256 が要る場合は、写すときに計算して一覧に足す。
- 案件の終わり（2027-01-31）に、残すもの以外（`healthomics-runs/` の中間の出力、`run-cache/`、参照の STAR のインデックスなど）を消すかを、依頼者と決める。

### 案B の写す先（案。写すのは依頼者の了承の後）

- **パスの決まり**：`deliverables/<GEO>/<ワークフロー>/<ファイル名>`（バケットの中の相対パス）。ファイル名は run の出力のまま変えない。
  - 練習 B の膵臓は `deliverables/GSE132188/practiceB/<ワークフロー>/`（リポジトリの `docs/reports/GSE132188/practiceB/` と同じ分け方）。
  - プラナリアの velocyto.py の再現は、条件を変えた2つめの run を `velocyto_repro-psc1/` に分ける（ファイル名が同じため）。
  - run の出力の中の番号のフォルダ（`velocity_h5ad/0/` など）と、出力の種類のフォルダ（`metrics/`・`run_info/` など）は省く。123 ファイルで写す先のパスが重ならないことを確かめた（2026-12-10）。
- **例**：
  - `deliverables/GSE200198/velocity_batch/GSE200198_planula2d.dynamical.h5ad`
  - `deliverables/GSE200198/fastq_counts/GSM6021902.Solo.out.tar.gz`
  - `deliverables/GSE122662/fastq_compare/D14_serum_C1.starsolo.author_cells.h5ad`
  - `deliverables/GSE103633/velocyto_repro-psc1/GSE103633.velocyto.npz`
- **増える保存料の見込み**：写すのは 12.6 GB（velocity_batch 3.9 GB、fastq_counts 6.6 GB、fastq_compare 1.9 GB、velocyto_repro 0.06 GB）。
  S3 標準（東京）の約 0.025 USD/GB 月で、元を残す間は **約 0.29 USD/月** 増える（2027-01-31 まで残すと約 0.5 USD、2027-02 の終わりまでなら約 0.8 USD）。
  写した後に元（`healthomics-runs/` の該当ファイル）を消せば、増えない。同じリージョンの中の写しなので転送料はかからず、写しの要求（123 回）の料金は 0.01 USD 未満。
- **写し方**：`aws s3 cp --checksum-algorithm CRC64NVME`（S3→S3。データは手元を通らない）。写した後に大きさと CRC64NVME が一覧の値と同じことを確かめ、
  `list_deliverables.py` でこの一覧を作り直す。写す元と写す先の対応表は run ID を含むので、手元（`local/`、Git 管理外）に置く。
