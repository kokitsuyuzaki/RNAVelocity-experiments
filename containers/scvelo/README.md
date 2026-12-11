# scvelo イメージ

A（解析済みファイルからの下流解析）の全タスクと、B の `to_anndata`・`compare_published` で使う解析環境。
`scripts/validate_datasets.py` などの補助スクリプトも、Mac からこのイメージを `docker run` して動かす（docs/architecture.md 8節の6）。

## 中身

| 項目 | 内容 |
|---|---|
| ベースイメージ | `mambaorg/micromamba:2.10.0-debian13-slim@sha256:e1476182cd40eb1f7c0cfae4adec9bfd78f3d7f05c61368306abfdc8939c1198`（Docker Hub） |
| プラットフォーム | linux/amd64（HealthOmics は x86_64 のみ） |
| 環境定義 | `env.yaml`（全パッケージを `=` で固定。チャネル conda-forge、bioconda）。イメージには、これを解いた `env.lock` から入れる（0.3.4-4 から） |
| 展開済みの一覧 | `env.lock`（`micromamba env export --explicit --md5`。195 パッケージ）。Dockerfile はこの一覧から入れる（0.3.4-4 から。env.yaml から入れると固定していない依存パッケージの版が変わるため）。タグに依存しない中身で、ビルドのたびに `scripts/build_push.sh` が照合する（ビルドでは書き換えない） |
| OS のパッケージ | ビルドのときに `apt-get upgrade` で、ベースイメージの取得先（trixie・trixie-updates・trixie-security）の最新版にする（0.3.4-4 から。docs/architecture.md 12節の7）。版は固定されないので、入った版は下の「OS のパッケージの版」に記録する |
| conda のキャッシュ | `micromamba clean --all` の後も `/opt/conda/pkgs` に展開済みのパッケージ（約1.8 GB）が残っていたので、同じ RUN の中で消す（0.3.4-4 から。12節の8） |
| ENTRYPOINT | 書かない（ベースイメージのものを継承）。`PATH` に `/opt/conda/bin` を入れてあるので、環境を有効化しなくても `python` が動く |
| タグ | `scvelo0.3.4-8`（`config/containers.yaml`。0.3.4-5 は 0.3.4-4 に B の解析コード `starsolo.py` を足したもの。0.3.4-6 は starsolo.py に velocity_input を足したもの。0.3.4-7 は velocity_input の X を spliced にしたもの。0.3.4-8 は本番の annotated_input を足し、qc の公開 h5ad を省けるようにしたもの） |
| 解析コード | `src/rnavelocity/` を `/opt/rnavelocity/src` に入れ、`PYTHONPATH` を通す（0.3.4-2 から）。ビルド時の Git のコミットは LABEL `org.opencontainers.image.revision` と環境変数 `RNAVELOCITY_REVISION` |
| ビルドのコンテキスト | リポジトリ直下（`.dockerignore` で `containers/scvelo` と `src` 以外を除く）。作業ツリーに未コミットの変更が無いときだけ `scripts/build_push.sh` でビルドできる |

固定した主な版（`env.yaml`）

| パッケージ | 版 |
|---|---|
| python | 3.12.16 |
| scvelo | 0.3.4 |
| scanpy | 1.11.5 |
| anndata | 0.12.10 |
| loompy | 3.0.8 |
| matplotlib | 3.10.8 |
| pandas | 2.3.3 |
| h5py | 3.15.1 |
| pyyaml | 6.0.3 |
| numpy | 2.3.5 |
| scipy | 1.16.3 |
| numba | 0.63.1 |
| scikit-learn | 1.7.2 |
| umap-learn | 0.5.11 |

版の選び方（2026-11-06）：scVelo 0.3.4（2026-02-25 公開）を軸に、その時点で出ていた版から選んだ。
最新の scanpy 1.12 系・anndata 0.13 系・pandas 3 系は scVelo より新しく、scVelo が内部で使う API と合わない恐れがあるため避けた。

環境変数：`MPLBACKEND=Agg`、`MPLCONFIGDIR=/tmp/matplotlib`、`NUMBA_CACHE_DIR=/tmp/numba_cache`（書き込める場所に置く）。
HealthOmics では `/tmp` がマウントで上書きされるため、環境定義は `/opt/scvelo/` に置いている。

## OS のパッケージの版（apt-get upgrade で入ったもの）

scvelo0.3.4-4（2026-11-17 にビルド）。`dpkg-query -W` で確かめた。

| パッケージ | 0.3.4-3（ベースイメージのまま） | 0.3.4-4 |
|---|---|---|
| zlib1g | 1:1.3.dfsg+really1.3.1-1+b1 | 1:1.3.dfsg+really1.3.1-1+deb13u1 |
| apt、libapt-pkg7.0 | 3.0.3 | 3.0.4 |
| tzdata | − | 2026f-0+deb13u1 |
| libc6（glibc） | 2.41-12+deb13u4 | 2.41-12+deb13u4（修正版が出ていない） |
| dpkg | 1.22.22 | 1.22.22（修正版が出ていない） |

ECR のスキャン（拡張スキャン、2026-11-17）：0.3.4-3 は HIGH 4・MEDIUM 11・LOW 4・UNTRIAGED 4、0.3.4-4 は HIGH 2・MEDIUM 11・LOW 4。
- 消えたもの：zlib の CVE-2026-76844・85091（HIGH）・27171（MEDIUM）、apt の CVE-2026-109518。
- 残っている HIGH：glibc 2.41 の CVE-2026-19499・CVE-2026-5435（修正版なし）。MEDIUM は glibc・gcc-14・dpkg（修正版なし）。
- LOW の tornado 6.6（CVE-2026-126347、修正版 6.6.1）は conda のパッケージ。env.lock で固定しているので残る。直すなら env.yaml に tornado を足して `--update-lock` する。

## ビルドと push

```sh
scripts/build_push.sh scvelo --build-only   # ビルドと env.lock の照合だけ（push しない）
scripts/build_push.sh scvelo                # ビルド → env.lock の照合 → ECR リポジトリの用意 → push → アーキテクチャと revision の確認
scripts/build_push.sh scvelo --update-lock  # env.yaml を変えたとき：ベースイメージの中で env.yaml を解いて env.lock を書き直す（ビルド・push しない。コミットしてから上を実行）
scripts/build_push.sh scvelo --check-lock   # ビルドせず、ローカルのイメージで env.lock を照合する
```

- 作業ツリーに未コミットの変更が無いときだけビルドする（`--check-lock` を除く）。
- ビルドで展開した一覧は `local/containers/scvelo/<タグ>/env.lock`（Git 管理外）に書き出し、コミット済みの `env.lock` とパッケージの行を比べる。違えば差分を表示して止める。

- AWS の値（プロファイル、リージョン、アカウントID、レジストリ、タグ）は `config/aws.env` から読む。
- ECR リポジトリ `rnavelocity/scvelo` が無ければ作る：タグ `Project=rnavelocity`、scanOnPush 有効、タグ IMMUTABLE、
  リポジトリポリシーで `omics.amazonaws.com` に pull（`ecr:BatchGetImage`、`ecr:GetDownloadUrlForLayer`、`ecr:BatchCheckLayerAvailability`）を許可し、`aws:SourceAccount` で自アカウントに限定。
- タグは IMMUTABLE。中身を変えたら `config/containers.yaml` の `tag` の連番を上げる（例：`scvelo0.3.4-2`）。

`env.lock` から同じ環境を作り直す場合（linux-64）：

```sh
micromamba create --name scvelo --file containers/scvelo/env.lock
```

## 起動確認

```sh
docker run --rm --platform linux/amd64 rnavelocity/scvelo:scvelo0.3.4-8 \
  python -c 'import scvelo, scanpy, anndata, loompy; print(scvelo.__version__, scanpy.__version__, anndata.__version__, loompy.__version__)'
```
