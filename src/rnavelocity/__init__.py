"""RNAVelocity-experiments の解析コード（HealthOmics のタスクから使う）。

metrics : 分化方向の評価指標（CBDir、ICVCoh）。docs/methods.md
pipeline : A（下流の再現。scVelo）の各段階。scvelo イメージ。docs/methods.md 2節
starsolo : B の STARsolo の出力の h5ad 化・品質の集計・公開 h5ad との突き合わせ（workflows/fastq_compare）、velocity の入力（workflows/fastq_velocity_input）。scvelo イメージ
velocyto_repro : プラナリアの論文結果の再現（velocyto.py）。velocyto イメージ。docs/methods.md 3節
"""

__version__ = "0.1.0"
