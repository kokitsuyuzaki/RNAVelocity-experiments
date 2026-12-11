#!/usr/bin/env bash
# 解析用コンテナをビルドして ECR に push し、アーキテクチャを確かめる（docs/architecture.md 5節）。
#
# 使い方
#   scripts/build_push.sh <イメージ名>                ビルド → env.lock の照合 → ECR リポジトリの用意 → push → 確認
#   scripts/build_push.sh <イメージ名> --build-only   ビルドと env.lock の照合だけ（push しない）
#   scripts/build_push.sh <イメージ名> --update-lock  env.yaml を解いて env.lock を書き直して止まる（ビルド・push はしない）。
#                                                    env.yaml を変えたときに使う。Dockerfile の FROM のベースイメージを一時的に
#                                                    起動し、その中で env.yaml を入れて展開した一覧を書き出す（コンテナは --rm）。
#                                                    書き直した env.lock を env.yaml と一緒にコミットしてから、
#                                                    もう一度（オプションなしで）実行する
#   scripts/build_push.sh <イメージ名> --check-lock   ビルドせず、ローカルにある <リポジトリ>:<タグ> のイメージで env.lock を照合する
#
# イメージ名・タグ・Dockerfile の場所は config/containers.yaml、AWS の値は config/aws.env から読む。
# ECR リポジトリが無ければ作る（タグ、scanOnPush、IMMUTABLE、HealthOmics 用のリポジトリポリシー）。
# ECR のタグは IMMUTABLE なので、同じタグが既にあれば push せずに止める（連番を上げて作り直す）。
# 作業ツリーに未コミットの変更（追跡していないファイルを含む）が無いときだけビルドする。
#   LABEL org.opencontainers.image.revision（と環境変数 RNAVELOCITY_REVISION）に HEAD のコミットを入れ、
#   イメージの中身とコミットを一致させるため。
# env.lock（Dockerfile と同じディレクトリ。コミットする）は、タグに依存しない中身（パッケージの一覧だけ）にする。
#   ビルドはコミット済みのファイルを書き換えない。展開した結果は local/containers/<イメージ名>/<タグ>/env.lock
#   （Git 管理外）に書き出し、コミット済みの env.lock とパッケージの行（URL と md5）を比べる。違えば差分を出して止める。
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
CONTAINERS_YAML="$REPO_ROOT/config/containers.yaml"
AWS_ENV="$REPO_ROOT/config/aws.env"

die() { echo "エラー: $*" >&2; exit 1; }

[[ $# -ge 1 ]] || die "イメージ名を指定してください（例：scripts/build_push.sh scvelo）"
NAME="$1"
MODE=push
case "${2:-}" in
  "") ;;
  --build-only) MODE=build-only ;;
  --update-lock) MODE=update-lock ;;
  --check-lock) MODE=check-lock ;;
  *) die "不明なオプションです: $2（--build-only / --update-lock / --check-lock）" ;;
esac

# config/containers.yaml から、images: の下の <NAME>: ブロックのキーを読む（PyYAML を Mac に入れないため簡易に読む）
yaml_get() {
  awk -v name="$NAME" -v key="$1" '
    /^images:/ { in_images = 1; next }
    in_images && /^[^ #]/ { in_images = 0 }
    in_images && $0 ~ "^  " name ":[[:space:]]*$" { in_block = 1; next }
    in_block && /^  [^ ]/ { in_block = 0 }
    in_block && $1 == key ":" { sub(/^[^:]*:[[:space:]]*/, ""); sub(/[[:space:]]+#.*$/, ""); print; exit }
  ' "$CONTAINERS_YAML"
}

REPOSITORY="$(yaml_get repository)"
TAG="$(yaml_get tag)"
CONTEXT="$(yaml_get context)"
DOCKERFILE="$(yaml_get dockerfile)"
[[ -n "$REPOSITORY" && -n "$TAG" && -n "$CONTEXT" && -n "$DOCKERFILE" ]] \
  || die "config/containers.yaml に $NAME の repository / tag / context / dockerfile がありません"

LOCAL_IMAGE="$REPOSITORY:$TAG"
# env.lock は Dockerfile と同じディレクトリに置く（コンテキストがリポジトリ直下のときも）
LOCK_FILE="$REPO_ROOT/$(dirname "$DOCKERFILE")/env.lock"
# ビルドで展開した結果の書き出し先（Git 管理外）
BUILT_LOCK="$REPO_ROOT/local/containers/$NAME/$TAG/env.lock"

# env.lock の中身を作る（タグに依存しない見出し + micromamba の出力）
write_lock() {
  {
    echo "# $NAME イメージの conda 環境（micromamba env export --explicit --md5、linux-64）"
    echo "# タグに依存しない中身（パッケージの一覧だけ）。scripts/build_push.sh がビルドのたびに展開した結果と照合する。"
    echo "# 手で編集しない。env.yaml を変えたときは scripts/build_push.sh $NAME --update-lock で書き直す。"
    docker run --rm --platform linux/amd64 "$LOCAL_IMAGE" micromamba env export --name base --explicit --md5
  } > "$1"
}

# パッケージの行（URL#md5）だけを並べ替えて出す
lock_packages() { command grep '^https://' "$1" | LC_ALL=C sort; }

# 展開した結果を書き出し、コミット済みの env.lock と照合する
check_lock() {
  mkdir -p "$(dirname "$BUILT_LOCK")"
  write_lock "$BUILT_LOCK"
  echo "== env.lock の照合: ${BUILT_LOCK#"$REPO_ROOT/"}（$(command grep -c '^https://' "$BUILT_LOCK") パッケージ）と ${LOCK_FILE#"$REPO_ROOT/"}"
  [[ -f "$LOCK_FILE" ]] || die "${LOCK_FILE#"$REPO_ROOT/"} がありません（初めて作るときは --update-lock）"
  local diff_out
  if ! diff_out="$(diff <(lock_packages "$LOCK_FILE") <(lock_packages "$BUILT_LOCK"))"; then
    echo "パッケージの差分（< コミット済み、> 今回のビルド）:" >&2
    echo "$diff_out" >&2
    die "env.lock とビルドしたイメージのパッケージが違います。env.yaml を変えたなら --update-lock で書き直してコミットしてください"
  fi
  echo "一致しました（$(lock_packages "$LOCK_FILE" | wc -l | tr -d ' ') パッケージ）"
}

# env.yaml を解いて env.lock を作る（--update-lock）。Dockerfile の最初の FROM のベースイメージで解く。
#   scvelo のように Dockerfile が env.lock から入れるイメージでも、ビルドの前に env.lock を作れるようにするため。
solve_lock() {
  local env_yaml base
  env_yaml="$REPO_ROOT/$(dirname "$DOCKERFILE")/env.yaml"
  [[ -f "$env_yaml" ]] || die "${env_yaml#"$REPO_ROOT/"} がありません"
  base="$(awk 'toupper($1) == "FROM" { print $2; exit }' "$REPO_ROOT/$DOCKERFILE")"
  [[ -n "$base" ]] || die "${DOCKERFILE} に FROM がありません"
  echo "== env.yaml を解く: ${env_yaml#"$REPO_ROOT/"}（ベースイメージ ${base}、linux/amd64）"
  {
    echo "# $NAME イメージの conda 環境（micromamba env export --explicit --md5、linux-64）"
    echo "# タグに依存しない中身（パッケージの一覧だけ）。scripts/build_push.sh がビルドのたびに展開した結果と照合する。"
    echo "# 手で編集しない。env.yaml を変えたときは scripts/build_push.sh $NAME --update-lock で書き直す。"
    docker run --rm --platform linux/amd64 -v "$env_yaml":/opt/lock/env.yaml:ro "$base" \
      sh -c 'micromamba install --yes --quiet --name base --file /opt/lock/env.yaml >/dev/null \
        && micromamba env export --name base --explicit --md5'
  } > "$1"
}

if [[ $MODE == update-lock ]]; then
  solve_lock "$LOCK_FILE"
  echo "== env.lock を書き直しました: ${LOCK_FILE#"$REPO_ROOT/"}（$(command grep -c '^https://' "$LOCK_FILE") パッケージ）"
  echo "差分を確かめて env.yaml と一緒にコミットし、もう一度 scripts/build_push.sh ${NAME} を実行してください（ビルド・push はしていません）"
  exit 0
fi

if [[ $MODE == check-lock ]]; then
  docker image inspect "$LOCAL_IMAGE" >/dev/null 2>&1 || die "ローカルに ${LOCAL_IMAGE} がありません"
  check_lock
  exit 0
fi

# 0. 作業ツリーに未コミットの変更が無いことを確かめ、HEAD のコミットを取る
DIRTY="$(git -C "$REPO_ROOT" status --porcelain --untracked-files=all)"
if [[ -n "$DIRTY" ]]; then
  echo "$DIRTY" >&2
  die "作業ツリーに未コミットの変更があります。コミットしてからビルドしてください（イメージの revision とコミットを一致させるため）"
fi
REVISION="$(git -C "$REPO_ROOT" rev-parse HEAD)"
echo "== コミット: ${REVISION}"

# 1. ビルド（linux/amd64。provenance・SBOM の添付を止めて、単一のイメージマニフェストにする）
echo "== ビルド: ${LOCAL_IMAGE}（linux/amd64）"
docker buildx build \
  --platform linux/amd64 \
  --provenance=false \
  --sbom=false \
  --file "$REPO_ROOT/$DOCKERFILE" \
  --build-arg "REVISION=$REVISION" \
  --tag "$LOCAL_IMAGE" \
  --load \
  "$REPO_ROOT/$CONTEXT"

ARCH="$(docker image inspect --format '{{.Os}}/{{.Architecture}}' "$LOCAL_IMAGE")"
[[ "$ARCH" == "linux/amd64" ]] || die "ローカルのイメージが linux/amd64 ではありません（${ARCH}）"
echo "ローカルのイメージ: $ARCH"
LABEL_REV="$(docker image inspect --format '{{index .Config.Labels "org.opencontainers.image.revision"}}' "$LOCAL_IMAGE")"
[[ "$LABEL_REV" == "$REVISION" ]] || die "イメージの revision（${LABEL_REV}）が HEAD（${REVISION}）と違います"
echo "イメージの revision: $LABEL_REV"

# 2. 展開済みの一覧（env.lock）をコミット済みのものと照合する
check_lock

if [[ $MODE == build-only ]]; then
  echo "--build-only のため push しません"
  exit 0
fi

# 3. AWS の値を読む
[[ -f "$AWS_ENV" ]] || die "config/aws.env がありません（config/aws.env.example をコピーして値を入れてください）"
set -a
# shellcheck disable=SC1090
source "$AWS_ENV"
set +a
for v in AWS_PROFILE AWS_REGION AWS_ACCOUNT_ID ECR_REGISTRY RESOURCE_TAG_KEY RESOURCE_TAG_VALUE; do
  [[ -n "${!v:-}" && "${!v}" != \<* ]] || die "config/aws.env の $v が未設定です"
done
AWS=(aws --profile "$AWS_PROFILE" --region "$AWS_REGION")
REMOTE_IMAGE="$ECR_REGISTRY/$REPOSITORY:$TAG"

# 4. ECR リポジトリを用意する
if "${AWS[@]}" ecr describe-repositories --repository-names "$REPOSITORY" >/dev/null 2>&1; then
  echo "== ECR リポジトリは作成済み: $REPOSITORY"
else
  echo "== ECR リポジトリを作成: $REPOSITORY"
  "${AWS[@]}" ecr create-repository \
    --repository-name "$REPOSITORY" \
    --image-tag-mutability IMMUTABLE \
    --image-scanning-configuration scanOnPush=true \
    --tags "Key=$RESOURCE_TAG_KEY,Value=$RESOURCE_TAG_VALUE" >/dev/null
fi

# リポジトリポリシー：HealthOmics（omics.amazonaws.com）に pull を許可し、自アカウントに限定する
POLICY="$(cat <<EOF
{
  "Version": "2012-10-17",
  "Statement": [
    {
      "Sid": "HealthOmicsPull",
      "Effect": "Allow",
      "Principal": { "Service": "omics.amazonaws.com" },
      "Action": [
        "ecr:BatchGetImage",
        "ecr:GetDownloadUrlForLayer",
        "ecr:BatchCheckLayerAvailability"
      ],
      "Condition": { "StringEquals": { "aws:SourceAccount": "$AWS_ACCOUNT_ID" } }
    }
  ]
}
EOF
)"
"${AWS[@]}" ecr set-repository-policy --repository-name "$REPOSITORY" --policy-text "$POLICY" >/dev/null
echo "リポジトリポリシーを設定しました（omics.amazonaws.com、aws:SourceAccount で限定）"

# 5. 同じタグが既にあれば止める（IMMUTABLE）
if "${AWS[@]}" ecr describe-images --repository-name "$REPOSITORY" --image-ids "imageTag=$TAG" >/dev/null 2>&1; then
  die "ECR に $REPOSITORY:$TAG が既にあります。config/containers.yaml の連番を上げてください"
fi

# 6. push（ECR のログイン。パスワードは標準入力で渡し、表示・保存しない）
echo "== push: $REPOSITORY:$TAG"
"${AWS[@]}" ecr get-login-password | docker login --username AWS --password-stdin "$ECR_REGISTRY" >/dev/null
docker tag "$LOCAL_IMAGE" "$REMOTE_IMAGE"
docker push "$REMOTE_IMAGE" >/dev/null

# 7. ECR 上で確かめる（ダイジェスト、サイズ、アーキテクチャ）
echo "== ECR 上の確認"
"${AWS[@]}" ecr describe-images --repository-name "$REPOSITORY" --image-ids "imageTag=$TAG" \
  --query 'imageDetails[0].{digest:imageDigest,sizeBytes:imageSizeInBytes,mediaType:imageManifestMediaType,pushedAt:imagePushedAt}' \
  --output table
REMOTE_ARCH="$(docker buildx imagetools inspect "$REMOTE_IMAGE" --format '{{.Image.OS}}/{{.Image.Architecture}}')"
echo "ECR 上のイメージ: $REMOTE_ARCH"
[[ "$REMOTE_ARCH" == "linux/amd64" ]] || die "ECR 上のイメージが linux/amd64 ではありません（${REMOTE_ARCH}）"
REMOTE_REV="$(docker buildx imagetools inspect "$REMOTE_IMAGE" --format '{{index .Image.Config.Labels "org.opencontainers.image.revision"}}')"
echo "ECR 上の revision: $REMOTE_REV"
[[ "$REMOTE_REV" == "$REVISION" ]] || die "ECR 上のイメージの revision（${REMOTE_REV}）が HEAD（${REVISION}）と違います"
echo "完了: ${REPOSITORY}:${TAG}（revision ${REVISION}）"
